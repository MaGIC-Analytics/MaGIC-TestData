// Regenerates the golden DESEQ2 bundle magic-testdata/rnaseq/de/golden/SRP254919.deseq2/
// (task 03; see ../README.md). Includes DESEQ2 from the sibling magic-modules checkout, so it
// assumes the workspace layout <workspace>/magic-testdata and <workspace>/magic-modules.

include { DESEQ2 } from '../../../../../magic-modules/modules/magic/deseq2/main.nf'

params.outdir     = null
params.counts_url = 'https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv'

workflow {
    main:
    if (!params.outdir) {
        error("Set --outdir (the golden directory, magic-testdata/rnaseq/de/golden)")
    }
    ch_input = channel.of([
        [ id: 'SRP254919' ],
        file(params.counts_url, checkIfExists: true),
        [],
        file("${projectDir}/../../inputs/two_factor.metadata.csv", checkIfExists: true),
        file("${projectDir}/../inputs/golden.contrasts.csv", checkIfExists: true)
    ])
    DESEQ2(ch_input)
}
