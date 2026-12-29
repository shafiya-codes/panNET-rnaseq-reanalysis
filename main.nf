#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Bulk RNA-seq differential expression from a processed count matrix.
 * Steps: QC/filter -> PyDESeq2 -> gene annotation -> pathway enrichment.
 */

process QC_FILTER {
    conda "${projectDir}/environment.yml"
    publishDir "${params.outdir}/qc", mode: 'copy', pattern: '*.png'

    input:
    path counts
    path samplesheet

    output:
    path "counts_filtered.csv", emit: counts
    path "library_sizes.png"
    path "pca.png"

    script:
    """
    qc_filter.py --counts ${counts} --samplesheet ${samplesheet}
    """
}

process DIFFERENTIAL_EXPRESSION {
    conda "${projectDir}/environment.yml"
    publishDir "${params.outdir}/figures", mode: 'copy', pattern: '*.png'

    input:
    path counts
    path samplesheet

    output:
    path "differential_expression_raw.csv", emit: table
    path "volcano.png"

    script:
    """
    run_deseq.py --counts ${counts} --samplesheet ${samplesheet} \\
        --padj ${params.padj} --lfc ${params.lfc}
    """
}

process ANNOTATE_GENES {
    conda "${projectDir}/environment.yml"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: '*.csv'
    publishDir "${params.outdir}/figures", mode: 'copy', pattern: '*.png'

    input:
    path de
    path counts
    path samplesheet

    output:
    path "significant_genes.csv", emit: sig
    path "differential_expression_all_genes.csv"
    path "significant_noncoding_genes.csv"
    path "gene_type_summary.csv"
    path "heatmap_top30.png", optional: true

    script:
    def offline = params.offline ? '--offline' : ''
    """
    annotate_genes.py --de ${de} --counts ${counts} --samplesheet ${samplesheet} ${offline}
    """
}

process ENRICHMENT {
    conda "${projectDir}/environment.yml"
    publishDir "${params.outdir}/results", mode: 'copy', pattern: '*.csv'
    publishDir "${params.outdir}/figures", mode: 'copy', pattern: '*.png'

    input:
    path sig

    output:
    path "enrichment_*.csv", optional: true
    path "enrichment_*.png", optional: true

    script:
    """
    enrichment.py --sig ${sig}
    """
}

workflow {
    if (!params.counts) {
        error "Please provide a count matrix: --counts path/to/counts.csv"
    }
    counts      = file(params.counts, checkIfExists: true)
    samplesheet = file(params.samplesheet, checkIfExists: true)

    QC_FILTER(counts, samplesheet)
    DIFFERENTIAL_EXPRESSION(QC_FILTER.out.counts, samplesheet)
    ANNOTATE_GENES(DIFFERENTIAL_EXPRESSION.out.table, QC_FILTER.out.counts, samplesheet)
    if (!params.offline) {
        ENRICHMENT(ANNOTATE_GENES.out.sig)
    }
}
