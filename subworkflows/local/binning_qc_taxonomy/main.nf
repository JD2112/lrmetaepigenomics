include { METABAT2_JGISUMMARIZEBAMCONTIGDEPTHS } from '../../../modules/nf-core/metabat2/jgisummarizebamcontigdepths/main'
include { METABAT2_METABAT2                    } from '../../../modules/nf-core/metabat2/metabat2/main'
include { CHECKM2_PREDICT                      } from '../../../modules/nf-core/checkm2/predict/main'
include { GTDBTK_CLASSIFYWF                    } from '../../../modules/nf-core/gtdbtk/classifywf/main'

workflow BINNING_QC_TAXONOMY {
    take:
    ch_bam_bai    // channel: [ val(meta), path(bam), path(bai) ]
    ch_contigs    // channel: [ val(meta), path(contigs) ]
    ch_checkm2_db // channel: [ val(dbmeta), path(db) ] or null
    ch_gtdb_db    // channel: [ val(dbmeta), path(db) ] or null

    main:
    def ch_versions = channel.empty()
    def ch_checkm2  = channel.empty()
    def ch_gtdb     = channel.empty()

    // 1. Compute contig coverage depth from aligned modBAM
    METABAT2_JGISUMMARIZEBAMCONTIGDEPTHS(
        ch_bam_bai
    )

    // 2. Run MetaBAT2 binning
    def ch_metabat_in = ch_contigs.join(METABAT2_JGISUMMARIZEBAMCONTIGDEPTHS.out.depth)
    METABAT2_METABAT2(
        ch_metabat_in
    )

    // Fallback: if MetaBAT2 produces 0 bins, evaluate the assembly contigs directly
    def ch_bins_or_contigs = ch_contigs
        .join(METABAT2_METABAT2.out.fasta, remainder: true)
        .map { meta, contigs, bins ->
            [ meta, bins ?: [contigs] ]
        }

    // 3. CheckM2 completeness & contamination prediction (when DB provided)
    if (ch_checkm2_db) {
        CHECKM2_PREDICT(
            ch_bins_or_contigs,
            ch_checkm2_db
        )
        ch_checkm2 = CHECKM2_PREDICT.out.checkm2_tsv
    }

    // 4. GTDB-Tk taxonomic classification (when DB provided)
    if (ch_gtdb_db) {
        GTDBTK_CLASSIFYWF(
            ch_bins_or_contigs,
            ch_gtdb_db,
            false
        )
        ch_gtdb = GTDBTK_CLASSIFYWF.out.summary
    }

    emit:
    bins        = METABAT2_METABAT2.out.fasta
    depth       = METABAT2_JGISUMMARIZEBAMCONTIGDEPTHS.out.depth
    checkm2_tsv = ch_checkm2
    gtdb_tsv    = ch_gtdb
    versions    = ch_versions
}

