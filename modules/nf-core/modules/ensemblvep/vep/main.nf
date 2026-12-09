// VEP annotation of the raw SNV calls, run the same way as in the Roddy SNVCallingWorkflow
// (annotate_with_VEP.sh): --everything --vcf, offline cache, --no_stats, --no_escape and the
// SpliceAI (SNV + indel) and CADD (SNV) plugins. The plugins are optional here: each one is only
// added when its file is given (params.vep_spliceai_snv/_indel, params.vep_cadd_snv).
// Official Ensembl image: VEP 110.1 with all VEP_plugins (release/110) in /plugins (the biocontainer
// has no plugins).
process ENSEMBLVEP_VEP {
    tag "$meta.id"
    label 'process_medium'

    //conda "${moduleDir}/environment.yml"
    params.enable_conda ? "${moduleDir}/environment.yml" : null
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://ensemblorg/ensembl-vep:release_110.1' :
        'ensemblorg/ensembl-vep:release_110.1' }"

    input:
    tuple val(meta), path(vcf), path(vcf_tbi)
    path(cache)
    tuple path(fasta), path(index)
    tuple path(spliceai_snv), path(spliceai_snv_tbi)               // [[],[]] if not used
    tuple path(spliceai_indel), path(spliceai_indel_tbi)           // [[],[]] if not used
    tuple path(cadd_snv), path(cadd_snv_tbi)                       // [[],[]] if not used

    output:
    tuple val(meta), path("*.vep.vcf.gz"), path("*.vep.vcf.gz.tbi") , emit: vcf
    path "versions.yml"                                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def reference = fasta ? "--fasta $fasta" : ""
    def dir_cache = args.contains("--offline") ? "--dir_cache ${cache} --cache" : "--database"
    def dir_plugins = (spliceai_snv || cadd_snv) ? "--dir_plugins /plugins" : ""
    def spliceai  = (spliceai_snv && spliceai_indel) ? "--plugin SpliceAI,snv=${spliceai_snv},indel=${spliceai_indel}" : ""
    def cadd      = cadd_snv ? "--plugin CADD,snv=${cadd_snv}" : ""
    """
    vep \\
        --input_file $vcf \\
        --output_file STDOUT \\
        --format vcf \\
        --vcf \\
        --fork $task.cpus \\
        $args \\
        $reference \\
        --assembly $params.vep_genome \\
        --species "homo_sapiens" \\
        --cache_version $params.vep_cache_version \\
        $dir_cache \\
        $dir_plugins \\
        $spliceai \\
        $cadd \\
        | bgzip -c > ${prefix}.vep.vcf.gz

    tabix -p vcf ${prefix}.vep.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ensemblvep: \$( echo \$(vep --help 2>&1) | sed 's/^.*Versions:.*ensembl-vep : //;s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | bgzip -c > ${prefix}.vep.vcf.gz
    touch ${prefix}.vep.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ensemblvep: \$( echo \$(vep --help 2>&1) | sed 's/^.*Versions:.*ensembl-vep : //;s/ .*\$//')
    END_VERSIONS
    """
}
