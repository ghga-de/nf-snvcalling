# nf/snvcalling: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

## Data requirements and Paremeters

Main Swiches:

- --runCompareGermline: Compare germline variants to somatic variants.
- --runSNVAnnotation: Run the annotation step or stop the workflow before it.
- --runSNVDeepAnnotation: Run the deep annotation step or stop the workflow before it. Works only of the basic annotation is applied.
- --runSNVVCFFilter: Run the filter step or stop the workflow before it. Works only if the basic annotation is applied.
- --runArtifactFilter: Run artifact filter as a quality control step and generate error plots.
- --generateExtendedQcPlots: Generate base score bias plots.
- --runplots: Generate extra rainfall and MAF plots.
- --runpurest: Run purityReloaded script.
- --skip_multiqc: Skip MultiQC.
- --annotation_tool: "annovar", "vep" or both "annovar,vep"

Reference Files:

- --genome: To use igenome or refgenie. Either hg19 or hg38 to use refgenie or GRCh37 or GRCh38 for igenomes can be defined as reference type.
- --fasta: path/to/ref.fa
- --fasta_fai: path/to/ref.fa.fai
- --chr_prefix: 'chr' or ''
- --chrlenght: path/chrlength.tsv, tab seperated chromosome positions
- --contig_file: path/contig_file.tsv, tab seperated contigpositions

**Annotation Step:**

If --runSNVAnnotation is true, the following files must be defined (with corresponding indexes):

**1. annotate.vcf Options:**

- --k_genome : 1000k genome SNV calls (vcf.gz). Column Name added: 1K_GENOMES
- --dbsnp_snv : dbSNP SNV calls (vcf.gz). Column Name added: DBSNP
- --local_control_wgs : Extra Local Control WGS file (vcf.gz). Column Name added: LocalControlAF_WGS
- --local_control_wes : Extra Local Control WES file (vcf.gz). Column Name added: LocalControlAF_WES
- --gnomad_genomes : Gnomed Genome sites (vcf.gz). Column Name added: GNOMAD_GENOMES
- --gnomad_exomes : Gnomed Exome sites (vcf.gz). Column Name added: GNOMAD_EXOMES

**2. Annovar Options:**

Annovar must be downloaded locally and necessary build version must be generated through:

annotate_variation.pl -downdb wgEncodeGencodeBasicV19 humandb/ -build hg19

- --annovar_path :'/path/to/annovar'
- --buildver : hg19, hg38 or hg18
- --dbtype : wgEncodeGencodeCompV19,wgEncodeGencodeCompV18, wgEncodeGencodeCompV38, wgEncodeGencodeBasicV19, wgEncodeGencodeBasicV18, wgEncodeGencodeBasicV38, refGene, ensGene, knownGene or wgEncodeGencodeBasicV19
- --segdupcol : "SEGDUP_COL"
- --cytobandcol : "CYTOBAND_COL"
- --geneannocols : '"ANNOVAR_FUNCTION,GENE,EXONIC_CLASSIFICATION,ANNOVAR_TRANSCRIPTS"'

**3. VEP Options:**

ENSEMBL VEP tools requires a cache directory to work offline. Cache file can be either downloaded manually or be downloaded through workflow using --download_cache true flag.

Example:

Download [cache](https://ftp.ensembl.org/pub/release-110/variation/indexed_vep_cache/)

````console
cd $HOME/.vep
curl -O https://ftp.ensembl.org/pub/release-110/variation/indexed_vep_cache/homo_sapiens_vep_110_GRCh38.tar.gz
tar xzf homo_sapiens_vep_110_GRCh38.tar.gz
``
- outdir_cache: if --download_cache = true, downloaded cache file can be saved into this directory for further usage.
- vep_cache: cache input directory, the one that contains `homo_sapiens/110_GRCh38`
- download_cache: If true, downloads cache as directory (only used when vep_cache is not given)
- vep_cache_version: VEP cache version to use (example: 110)
- vep_genome : VEP genome to use (example: 'GRCh38')

As in the Roddy SNVCallingWorkflow, VEP (110.1, official Ensembl image `ensemblorg/ensembl-vep:release_110.1`) annotates the raw SNV calls first (`CSQ` in the INFO column); the other annotations are added to that VCF and ANNOVAR runs afterwards if it is selected. After the last confidence annotation the VEP annotation is summarised in the `VEP_TRANSCRIPTS` column:

`GENE@consequence(transcript:gene_part:hgvsc:hgvsp:canonical:biotype:impact:spliceAI:cadd_phred~...)`

`HIGH`/`MODERATE` impact is written as `HM_IMP`. A somatic or germline SNV counts as functional if ANNOVAR calls it nonsynonymous/stopgain/stoploss/splicing or VEP_TRANSCRIPTS has `HM_IMP`, so with VEP only, the functional SNVs come from VEP.

The SpliceAI and CADD plugins are optional; the spliceAI and cadd_phred parts of VEP_TRANSCRIPTS stay empty without them. The plugin modules are in the VEP container (`/plugins`); only the score files are needed:

- vep_spliceai_snv, vep_spliceai_indel : SpliceAI score files (`vcf.gz`, `.tbi` next to them), both or none
- vep_cadd_snv : CADD SNV score file (`tsv.gz`, `.tbi` next to it)

**4. SNV Reability Options:**

- --repeat_masker : UCSC Repeat Masker file (bed.gz). Column Name added: REPEAT_MASKER
- --dac_blacklist : UCSC DAC Black List (bed.gz) (Optional). Column Name added: DAC_BLACKLIST
- --duke_excluded : UCSC DUKE Excluded List (bed.gz) (Optional). Column Name added: DUKE_EXCLUDED
- --hiseq_depth : UCSC Hiseq Deep sequencing regions (bed.gz) (Optional). Column Name added: HISEQDEPTH
- --self_chain : UCSC SeLf Chain regions (bed.gz) (Optional). Column Name added: SELFCHAIN
- --mapability_file : UCSC Mappability regions (bed.gz). Column Name added: MAPABILITY
- --simple_tandemrepeats: UCSC Simple tandem repeats (bed.gz). Column Name added: SIMPLE_TANDEMREPEATS

**5. Deep Annotation Options:**

If --runSNVDeepAnnotation is true, at least one of the following files must be defined (with corresponding indexes):

- --enchancer_file : UCSC Enhangers (bed.gz) (Optional). Column Name added: Enhancers
- --cpgislands_file : UCSC CpG islands (bed.gz) (Optional). Column Name added: CpGislands
- --tfbscons_file : UCSC TFBS noncoding sites (bed.gz) (Optional). Column Name added: TFBScons
- --encode_dnase_file : UCSC Encode DNAse cluster (bed.gz) (Optional). Column Name added: ENCODE_DNASE
- --mirnas_snornas_file : snoRNAs miRBase (bed.gz) (Optional). Column Name added: miRNAs_snoRNAs
- --mirna_sncrnas_file : sncRNAs miRBase (bed.gz) (Optional). Column Name added: miRNAs_sncRNAs
- --mirbase_file : miRBase (bed.gz) (Optional). Column Name added: miRBase18
- --cosmic_file : Cosmic coding SNVs (bed.gz) (Optional). Column Name added: COSMIC
- --mir_targets_file : miRNA target sites (bed.gz) (Optional). Column Name added: miRNAtargets
- --cgi_mountains_file : Cgi Mountains (bed.gz) (Optional). Column Name added: CgiMountains
- --phastconselem_file : UCSC Phast Cons Elements (bed.gz) (Optional). Column Name added: phastConsElem20bp
- --encode_tfbs_file : UCSC Encode TFBS (bed.gz) (Optional). Column Name added: ENCODE_TFBS

**6. Confidence Annotation Options:**

- --confidenceoptions : confidence options should be listed here (string)

**Filtration Step:**

If --runVCFFilter is true, the following parameters can be applied:

**1. Filtering Options:**

Filtering is only applied into the samples without control!

**BE CAREFULL** In order to apply below filtartions, annotations to the applied columns must be performed.

- --crit_1kgenomes_maxmaf : Max MAF for 1KGENOMES
- --crit_localcontrol_maxmaf : Max MAF for LOCAL CONTROL
- --crit_gnomad_exomes_maxmaf: Max MAF for gnomad GENOMES
- --crit_gnomad_exomes_maxmaf: Max MAF for gnomad EXOMES

**2. SNV Extraction Options:**

- --min_confidence_score: integer

**3. Filter_PEoverlap Options:**

- --basequal: integer value matching base qual score in mpileup
- --mapqual: integer value matching mapping qual score in mpileup
- --qualityscore: quality score type - 'phred'
- --mismatch_threshold: integer for mimatch treashold for overlaps

**3. Visualize Options:**

- --biasPValThreshold: p-value threshold, float
- --biasRatioMinimum: minimum bias ratio, float
- --biasRatioThreshold: bias ratio threshold, float
- --nReads: number of reads, integer
- --nMuts: number of mutations, integer
- --tha_score_threshold: THA score treshold, float
- --median_filter_threshold: median filter threshold, float
- --rVcf: ratio vcf, float
- --maxNumOppositeReadsSequencingWeakBias: maximum number of opposite reads sequencing weak bias, integer
- --maxNumOppositeReadsSequenceWeakBias: maximum number of opposite reads sequence weak bias, integer
- --maxNumOppositeReadsSequencingStrongBias: maximum number of opposite reads sequencing strong bias, integer
- --maxNumOppositeReadsSequenceStrongBias: maximum number of opposite reads sequence strong bias, integer
- --plot_type: Difference or Ratios
- --allele_freq: allele frequence for plots, float
- --min_cov: minimum coverage for plots, integer

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row as shown in the examples below.

```console
--input '[path to samplesheet file]'
````

### Full samplesheet

The pipeline will auto-detect whether a sample is single- or paired-end using the information provided in the samplesheet. The samplesheet can have as many columns as you desire, however, there is a strict requirement for the first 3 columns to match those defined in the table below.

```console
sample,tumor,control
sample1,sample1_tumor.bam,sample1_tumor.bai,sample1_control.bam,sample1_control.bai
sample2,sample2_tumor.bam,sample2_tumor.bai,sample2_control.bam,sample2_control.bai
sample3,sample3_tumor.bam,sample3_tumor.bai,sample3_control.bam,sample3_control.bai
sample4,sample4_tumor.bam,sample4_tumor.bai,,
sample5,sample5_tumor.bam,sample5_tumor.bai,,
sample6,sample6_tumor.bam,sample6_tumor.bai,,
sample7,sample7_tumor.bam,sample7_tumor.bai,,
```

| Column          | Description                                                                                 |
| --------------- | ------------------------------------------------------------------------------------------- |
| `sample`        | Custom sample name. This entry will be used to name the output files and output directories |
| `tumor`         | Full path to BAM file for tumor samples.                                                    |
| `tumor_index`   | Full path to BAI file for tumor samples.                                                    |
| `control`       | Full path to BAM file for control (optional).                                               |
| `control_index` | Full path to BAI file for control (optional).                                               |

An [example samplesheet](../assets/samplesheet_test.csv) has been provided with the pipeline.

## Running the pipeline

The typical command for running the pipeline is as follows:

```console
nextflow run main.nf --input samplesheet.csv --outdir <OUTDIR> -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

In order to launch the workflow in **DKFZ HPC**, **singularity** must be used with proper config file (text, dkfz_config or dkfz_config_38) which can be found in /conf directory.

```console
module load  nextflow/22.07.1-edge
nextflow run main.nf --input samplesheet_test.csv --outdir results -profile test,singularity
```

Note that the pipeline will create the following files in your working directory:

```console
work                # Directory containing the nextflow working files
<OUTIDR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

### Installation of the pipeline

The pipeline can be pulled from thus github directory and be used!

```console
git clone https://github.com/kubranarci/nf-snvcallinggit
```

Make the bin directory readable:

```console
chmod +x bin/*
```

[Annovar](https://annovar.openbioinformatics.org/en/latest/user-guide/download/) should be downloaded locally if annotation module will be used and should be linked to the appropriare directory in --annovar_path parameter.

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker or Singularity).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended.

- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
  - Test only works in dkfz-cluster now

- `dkfz_cluster_hg38`
  - A profile with a complete configuration for DKFZ cluster with hg38 reference
  - Includes links to test data so needs no other parameters

- `dkfz_cluster_hg37`
  - A profile with a complete configuration for DKFZ cluster with hg37 reference
  - Includes links to test data so needs no other parameters

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time.

The computational requirements for the modules can be found and be changed in conf/base.config file

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```console
NXF_OPTS='-Xms1g -Xmx4g'
```

## Pipeline test (nf-test)

`tests/main.nf.test` runs the pipeline on the test BAMs in `testdata/`. It checks the main outputs (the somatic SNVs and their `SEQUENCE_CONTEXT`, the standardised VCF and the merged diagnostics plots) and compares the stable outputs with a snapshot (`tests/main.nf.test.snap`):

- the names of all published files of the sample
- the md5 of the variant lines of every published VCF (headers are left out, they contain dates and paths)

The annotation sources differ between GitHub Actions (VEP, small test annotation files) and the DKFZ cluster (ANNOVAR, full DKFZ annotation files), so there is one test, and one snapshot, per environment:

```bash
nf-test test --tag ci --profile test,docker                       # GitHub Actions
nf-test test --tag dkfz --profile dkfz_cluster_hg38,singularity   # DKFZ cluster
```

The first run creates the snapshot; commit `tests/main.nf.test.snap`. Later runs fail if a stable output changes. After an intended change, update the snapshot with `--update-snapshot` and commit it with the change. The CI snapshot is uploaded as the `nf-test-snapshot` artifact of each GitHub Actions run.
