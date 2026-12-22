#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

process EMAPPER_SEARCH {
    tag "${sample}"
    publishDir "${params.outdir}/${sample}/eggnog_mapper/", mode: 'copy'

    time { (150 + 0.2 * [proteins].flatten().sum { it.size() } / 1e6).min * task.attempt }

    input:
    tuple val(sample), path(proteins, stageAs: 'proteins/*')
    path eggnog_data

    output:
    tuple val(sample), path("${sample}.emapper.seed_orthologs.gz"), emit: seeds
    path "${sample}.emapper.hits.gz", optional: true

    script:
    """
    zcat -f proteins/* > proteins.faa
    emapper.py \\
        -i proteins.faa \\
        --itype proteins \\
        -m diamond \\
        --no_annot \\
        --dmnd_block_size 8.0 \\
        --dmnd_index_chunks 1 \\
        --data_dir ${eggnog_data} \\
        --cpu ${task.cpus} \\
        -o ${sample} \\
        --output_dir . \\
        --temp_dir . \\
        --override
    rm -f proteins.faa
    gzip ${sample}.emapper.seed_orthologs
    if [ -f ${sample}.emapper.hits ]; then gzip ${sample}.emapper.hits; fi
    """
}

process EMAPPER_ANNOTATE {
    tag "${sample}"
    publishDir "${params.outdir}/${sample}/eggnog_mapper/", mode: 'copy'

    input:
    tuple val(sample), path(seeds)
    path precompute

    output:
    path "${sample}.emapper.annotations.gz"

    script:
    """
    emapper_annotations_from_seeds.py ${seeds} \\
        --precompute-dir ${precompute} \\
        -o ${sample}.emapper.annotations.gz
    """
}

workflow {
    ch_eggnog_data = Channel.value(file(params.eggnog_data_dir, checkIfExists: true))
    ch_precompute  = Channel.value(file(params.eggnog_precompute_dir, checkIfExists: true))

    Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, file(row.proteins, checkIfExists: true)) }
        .groupTuple(by: 0)
        .set { ch_samples }

    EMAPPER_SEARCH(ch_samples, ch_eggnog_data)
    EMAPPER_ANNOTATE(EMAPPER_SEARCH.out.seeds, ch_precompute)
}
