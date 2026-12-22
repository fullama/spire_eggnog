#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

process EMAPPER_SEARCH {
    tag "${batch}"

    memory { (96.GB + 8.GB * Math.ceil([proteins].flatten().sum { it.size() } / 1e9)) * task.attempt }
    time   { (180 + 0.15 * [proteins].flatten().sum { it.size() } / 1e6).min * task.attempt }

    input:
    tuple val(batch), val(samples), path(proteins, stageAs: 'proteins/?/*')
    path eggnog_data

    output:
    tuple val(batch), val(samples), path('batch.emapper.hits.gz'), path('batch.emapper.seed_orthologs.gz')

    script:
    def pairs = [samples, [proteins].flatten()].transpose().collect { s, p -> "'${s}=${p}'" }.join(' ')
    """
    merge_proteins.py ${pairs} -o proteins.faa
    emapper.py \\
        -i proteins.faa \\
        --itype proteins \\
        -m diamond \\
        --no_annot \\
        --dmnd_block_size 8.0 \\
        --dmnd_index_chunks 1 \\
        --data_dir ${eggnog_data} \\
        --cpu ${task.cpus} \\
        -o batch \\
        --output_dir . \\
        --temp_dir . \\
        --override
    rm -f proteins.faa
    gzip batch.emapper.hits batch.emapper.seed_orthologs
    """
}

process SPLIT_SEARCH {
    tag "${batch}"
    publishDir params.outdir, mode: 'copy', saveAs: { it - 'split/' }

    input:
    tuple val(batch), val(samples), path(hits), path(seeds)

    output:
    path 'split/*/eggnog_mapper/*.emapper.hits.gz'
    tuple val(batch), path('split/*/eggnog_mapper/*.emapper.seed_orthologs.gz'), emit: seeds

    script:
    """
    split_search.py --hits ${hits} --seeds ${seeds} --samples ${samples.join(' ')} --outdir split
    """
}

process ANNOTATE {
    tag "${batch}"
    publishDir params.outdir, mode: 'copy', saveAs: { it - 'annotated/' }

    input:
    tuple val(batch), path(seeds)
    path precompute

    output:
    path 'annotated/*/eggnog_mapper/*.emapper.annotations.gz'

    script:
    """
    emapper_annotations_from_seeds.py ${seeds} --precompute-dir ${precompute} --outdir annotated
    """
}

workflow {
    if (!params.input || !params.outdir || !params.eggnog_data_dir) {
        error "--input, --outdir and --eggnog_data_dir are required"
    }
    if (params.annotate && !params.eggnog_precompute_dir) {
        error "--annotate needs --eggnog_precompute_dir"
    }

    ch_eggnog_data = Channel.value(file(params.eggnog_data_dir, checkIfExists: true))

    ch_batches = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.batch ?: row.sample, row.sample, file(row.proteins)) }
        .groupTuple(by: 0)

    EMAPPER_SEARCH(ch_batches, ch_eggnog_data)
    SPLIT_SEARCH(EMAPPER_SEARCH.out)

    if (params.annotate) {
        ch_precompute = Channel.value(file(params.eggnog_precompute_dir, checkIfExists: true))
        ANNOTATE(SPLIT_SEARCH.out.seeds, ch_precompute)
    }
}
