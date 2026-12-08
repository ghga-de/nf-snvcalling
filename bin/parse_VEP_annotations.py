#!/usr/bin/env python2.7
"""
parse_VEP_annotations.py

This script parses VCF data from standard input, extracts and reformats VEP
(Variant Effect Predictor) annotations, and writes the modified VCF to standard
output.

The primary function is to process the VEP 'CSQ' field from the INFO column.
It filters for significant transcript consequences (e.g., high/moderate impact,
synonymous, or canonical transcripts) and consolidates them into a new column
named 'VEP_TRANSCRIPTS'.

The new column contains a structured summary for each variant, including gene,
consequence, HGVSc/p notations, SpliceAI scores, and CADD scores. This provides
a concise, human-readable summary of the most relevant VEP annotations.

The format of the new 'VEP_TRANSCRIPTS' column is:
`GENE@consequence(details1~details2);GENE2@consequence(details3)`

Where `details` are colon-separated values:
`transcript:gene_part:hgvsc:hgvsp:canonical:biotype:impact:spliceAI:cadd_phred`

Taken from the Roddy SNVCallingWorkflow and IndelCallingWorkflow (parse_VEP_annotations.py). Changed for
nf-platypusindelcalling: the SpliceAI and CADD plugins are optional, so their CSQ
fields may be missing; the spliceAI and cadd_phred parts are then empty.

Usage:
    cat VEP_annotated.vcf | python parse_VEP_annotations.py > VEP_annotated_parsed.vcf

"""
import sys
import re

SPLICEAI_FIELDS = ['SpliceAI_pred_DP_AG', 'SpliceAI_pred_DP_AL', 'SpliceAI_pred_DP_DG', 'SpliceAI_pred_DP_DL',
                   'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL']

def parse_vep_info_to_column(input_stream, output_stream):
    """
    Parses VEP CSQ annotations from a VCF stream and adds them as a new column.

    For header lines:
    - It finds the VEP 'CSQ' INFO header to build a map of annotation fields.
    - It adds a 'VEP_TRANSCRIPTS' column to the main VCF header line ('#CHROM...').

    For variant data lines:
    - It parses the 'CSQ' field from the INFO column.
    - It filters and formats the most significant transcript consequences.
    - It adds the formatted annotation string into the new 'VEP_TRANSCRIPTS' column.

    Raises:
        ValueError: If the VCF header does not contain a VEP 'CSQ' format line.
    """
    vep_field_map = {}
    vep_transcripts_index = None

    for line in input_stream:
        line = line.rstrip("\n")
        gene_consequence_hgvsc_ds = {}
        # Parse the header and extract VEP format information
        if line.startswith("#"):
            # Extract VEP format information
            if line.startswith("##INFO=<ID=CSQ"):
                vep_field_map = create_vep_field_map(line)
            if line.startswith("#CHROM"):
                if "VEP_TRANSCRIPTS" not in line.split("\t"):
                    line = line + "\tVEP_TRANSCRIPTS"

                # Find the index of the existing VEP_TRANSCRIPTS column
                # This is used to insert the new VEP transcript information column and
                # overwrite the existing VEP_TRANSCRIPTS column if it exists.
                vep_transcripts_index = line.split("\t").index("VEP_TRANSCRIPTS")

        else:
            # check that vep_field_map is not empty
            if not vep_field_map:
                raise ValueError("No VEP annotation format found in the VCF header.")

            variant_infos = line.split("\t")
            info = variant_infos[7]
            info = info.split(";")
            gene_consequence_hgvsc_ds = create_gene_consequence_hgvsc_ds(info, vep_field_map)
            line = add_vep_annotation_as_column(line, gene_consequence_hgvsc_ds, vep_transcripts_index)

        # write to the output stream
        output_stream.write("{0}\n".format(line))


def create_vep_field_map(vep_header_line):
    """
    Parses a VEP CSQ header line to create a field-to-index mapping,
    e.g. {'Allele': 0, 'Consequence': 1, ...}.
    """
    vep_field_map = {}
    vep_header_line = vep_header_line.replace('"', "").replace(">","")
    vep_header_line = vep_header_line.split("Format: ")[1]
    vep_header_line = vep_header_line.split("|")
    for i, field in enumerate(vep_header_line):
        vep_field_map[field] = i
    return vep_field_map


def csq_field(csq, vep_field_map, name):
    """Value of a CSQ field, or "" if VEP did not write that field (e.g. plugin not used)."""
    index = vep_field_map.get(name)
    if index is None or index >= len(csq):
        return ""
    return csq[index]


def spliceAI_analysis(ds_scores, threshold=0.9):
  """
  Analyzes SpliceAI scores and returns a formatted string for significant predictions.

  Args:
      ds_scores (list of str): A list containing 8 SpliceAI values. The first 4
          are the delta positions (DP) for AG, AL, DG, DL, and the next 4 are
          the corresponding delta scores (DS).
      threshold (float): The minimum delta score to be considered significant.

  Returns:
      str: A comma-separated string of significant SpliceAI predictions, formatted
          as "CATEGORY[DS|DP]". Returns an empty string if no score is above the threshold.
  """

  dl_info = ds_scores[0:4]
  ds_scores = ds_scores[4:]

  spliceAI_category = ['AG', 'AL', 'DG', 'DL']
  category_gt = []

  for i, ds_score in enumerate(ds_scores):
    try:
      if float(ds_score) > threshold:
        score_info = "{0}[{1}|{2}]".format(spliceAI_category[i], ds_score, dl_info[i])
        category_gt.append(score_info)
    except ValueError:
      pass
  category_gt = ",".join(category_gt)

  return(category_gt)


# Pre-compile the regular expression for performance
PROTEIN_CODING_REGEX = re.compile(r'protein_coding|IG_.*_gene|TR_.*_gene|nonsense_mediated_decay')

def create_gene_consequence_hgvsc_ds(info, vep_field_map):
    """
    Parses VEP CSQ annotations to extract and format significant transcript consequences.

    Keeps transcripts that are protein-coding and have a 'HIGH' or 'MODERATE' impact,
    are 'synonymous_variant', or are marked as the canonical transcript.

    Returns:
        dict: {'GENE_SYMBOL': {'consequence': ['formatted_string1', ...]}}
            The formatted string is:
            'transcript:gene_part:hgvsc:hgvsp:canonical:biotype:impact:spliceAI:cadd_phred'
    """
    consequence_ds = {}
    for i in info:
        if i.startswith("CSQ="):
            i = i.replace("CSQ=", "")
            i = i.split(",")
            for j in i:
                j = j.split("|")
                gene_name = csq_field(j, vep_field_map, "SYMBOL")
                consequence = csq_field(j, vep_field_map, "Consequence")

                # Safely parse HGVSc
                hgvsc_val = csq_field(j, vep_field_map, "HGVSc")
                if hgvsc_val: # Check for non-empty string
                    parts = hgvsc_val.split(":", 1) # Split only once
                    transcript = parts[0]
                    hgvsc = parts[1] if len(parts) > 1 else "" # Get second part only if it exists
                else:
                    transcript = ""
                    hgvsc = ""

                # Safely parse HGVSp
                hgvsp_val = csq_field(j, vep_field_map, "HGVSp")
                if hgvsp_val:
                    parts = hgvsp_val.split(":", 1) # Split only once
                    hgvsp = parts[1] if len(parts) > 1 else "" # Get second part only if it exists
                else:
                    hgvsp = ""

                if transcript == "":
                    transcript = csq_field(j, vep_field_map, "Feature")

                exon_val = csq_field(j, vep_field_map, "EXON")
                intron_val = csq_field(j, vep_field_map, "INTRON")
                exon = exon_val.split("/")[0] if exon_val != "" else ""
                intron = intron_val.split("/")[0] if intron_val != "" and "/" in intron_val else ""

                if exon != "" and intron == "":
                    gene_part = "exon" + exon
                elif intron != "" and exon == "":
                    gene_part = "intron" + intron
                else:
                    gene_part = ""

                biotype = csq_field(j, vep_field_map, "BIOTYPE")
                impact = csq_field(j, vep_field_map, "IMPACT")
                canonical = "CNL" if csq_field(j, vep_field_map, "CANONICAL") == "YES" else ""

                # Format transcript information with exon number, HGVSc, and HGVSp
                if transcript == "":
                    tran_exon_hgvsc_p = ""
                else:
                    tran_exon_hgvsc_p = ":".join([transcript, gene_part, hgvsc, hgvsp, canonical, biotype])

                # Only consider variants with HIGH or MODERATE impact, or synonymous variants,
                # as these are the most likely to affect protein function or be of clinical significance.
                if ((impact in ["HIGH", "MODERATE"] or consequence == 'synonymous_variant') and PROTEIN_CODING_REGEX.search(biotype)) or canonical == "CNL":
                    if gene_name not in consequence_ds:
                        consequence_ds[gene_name] = {}
                    if consequence not in consequence_ds[gene_name]:
                        consequence_ds[gene_name][consequence] = []
                    # "HM_IMP" marks a functional transcript with HIGH or MODERATE impact, indicating that the variant has a significant effect on the protein function.
                    if impact in ["HIGH", "MODERATE"]:
                        tran_exon_hgvsc_p = tran_exon_hgvsc_p + ":HM_IMP"
                    else:
                        tran_exon_hgvsc_p = tran_exon_hgvsc_p + ":"

                    # Get SpliceAI (empty if the SpliceAI plugin was not used)
                    spliceAI_score = spliceAI_analysis([csq_field(j, vep_field_map, f) for f in SPLICEAI_FIELDS], 0.0)

                    if spliceAI_score != "":
                        tran_exon_hgvsc_p = tran_exon_hgvsc_p + ":" + spliceAI_score
                    else:
                        tran_exon_hgvsc_p = tran_exon_hgvsc_p + ":"

                    # Get the CADD score (empty if the CADD plugin was not used)
                    cadd_phred = csq_field(j, vep_field_map, 'CADD_PHRED')
                    if cadd_phred != "":
                        tran_exon_hgvsc_p = tran_exon_hgvsc_p + ":" + cadd_phred
                    else:
                        tran_exon_hgvsc_p = tran_exon_hgvsc_p + ":"

                    consequence_ds[gene_name][consequence].append(tran_exon_hgvsc_p)

    return consequence_ds

def add_vep_annotation_as_column(line, consequence_ds, vep_transcripts_index):
    """
    Adds formatted VEP transcript annotations as a new column to a VCF line:
    'GENE@consequence(details1~details2);GENE2@consequence(details3)', or '.' if empty.
    If the index exists in the line, it is overwritten, otherwise the column is appended.
    """
    if vep_transcripts_index is None:
        raise ValueError("VEP_TRANSCRIPTS column index not found in the header.")

    transcript_info = ""
    if len(consequence_ds) > 0:
        for gene in consequence_ds:
            for consequence in consequence_ds[gene]:
                transcript_info += "{0}@{1}({2});".format(gene, consequence, '~'.join(consequence_ds[gene][consequence]))
        transcript_info = transcript_info.rstrip(";")
    else:
        transcript_info = "."

    line = line.split("\t")
    if vep_transcripts_index < len(line):
        line[vep_transcripts_index] = transcript_info
    else:
        line.append(transcript_info)
    line = "\t".join(line)

    return line

# Entry point of the script: processes VCF input from stdin and writes the output to stdout.
if __name__ == "__main__":

    parse_vep_info_to_column(sys.stdin, sys.stdout)
