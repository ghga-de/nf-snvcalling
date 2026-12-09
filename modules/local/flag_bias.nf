process FLAG_BIAS {
    tag "$meta.id"
    label 'process_medium'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/odcf_mpileupsnvcalling:v0':'kubran/odcf_mpileupsnvcalling:v0' }"
    
    input:
    tuple val(meta), path(vcf), path(sequence_error_matrix), path(sequencing_error_matrix)
    tuple path(fasta), path(fai)
    val(round)

    output:
    tuple val(meta), path("*.${round}.flagbias.vcf"),      emit: vcf
    tuple val(meta), path("*.${round}.somaticsnv.vcf"),    emit: somatic_snvs
    tuple val(meta), path('*.txt'),                        emit: bias_matrixs
    path  "versions.yml" ,                                 emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args       = task.ext.args ?: ''
    def prefix     = task.ext.prefix ?: "${meta.id}"
    def controlflag = meta.iscontrol == 1 ? "" : "--nocontrol"
    // VEP annotations (CSQ) are summarised into the VEP_TRANSCRIPTS column after the last
    // confidence annotation (round 2), as in the Roddy workflow
    def parse_vep   = (params.annotation_tool.contains("vep") && round.toString() == "2") ? "| parse_VEP_annotations.py" : ""
    def confoptions = ( params.genome ? (params.genome == 'hg38' || params.genome == 'GRCh38') : params.fasta.contains('38')) ? "${params.confidenceoptions} --refgenome GRCh38 ftp://ftp.sanger.ac.uk/pub/cancer/dockstore/human/GRCh38_hla_decoy_ebv/core_ref_GRCh38_hla_decoy_ebv.tar.gz" : "${params.confidenceoptions}"

    """
    filterVcfForBias.py \\
        --vcfFile=$vcf \\
        --referenceFile=$fasta \\
        --sequence_specificFile=$sequence_error_matrix \\
        --sequencing_specificFile=$sequencing_error_matrix \\
        --numReads=$params.nReads \\
        --numMuts=$params.nMuts \\
        --biasPValThreshold=$params.biasPValThreshold \\
        --biasRatioThreshold=$params.biasRatioThreshold \\
        --biasRatioMinimum=$params.biasRatioMinimum \\
        --maxNumOppositeReadsSequencingWeakBias=$params.maxNumOppositeReadsSequencingWeakBias \\
        --maxNumOppositeReadsSequenceWeakBias=$params.maxNumOppositeReadsSequenceWeakBias \\
        --maxNumOppositeReadsSequencingStrongBias=$params.maxNumOppositeReadsSequencingStrongBias \\
        --maxNumOppositeReadsSequenceStrongBias=$params.maxNumOppositeReadsSequenceStrongBias \\
        --ratioVcf=$params.rVcf \\
        --bias_matrixSeqFile=snvs_${prefix}_sequence_specific_bias_matrix_${round}.txt \\
        --bias_matrixSeqingFile=snvs_${prefix}_sequencing_specific_bias_matrix_${round}.txt \\
        --vcfFileFlagged=${prefix}.${round}.flagged.vcf

        cat < ${prefix}.${round}.flagged.vcf | confidenceAnnotation_SNVs.py \\
            $controlflag \\
            -i - \\
            $confoptions \\
            -a $round \\
            --gnomAD_WGS_maxMAF=$params.crit_gnomad_genomes_maxmaf \\
            --gnomAD_WES_maxMAF=$params.crit_gnomad_exomes_maxmaf \\
            --localControl_WGS_maxMAF=$params.crit_localcontrol_maxmaf \\
            --localControl_WES_maxMAF=$params.crit_localcontrol_maxmaf \\
            --1000genome_maxMAF=$params.crit_1kgenomes_maxmaf \\
            -f ${prefix}.${round}.somaticsnv.vcf $parse_vep > ${prefix}.${round}.flagbias.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python2 --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
}