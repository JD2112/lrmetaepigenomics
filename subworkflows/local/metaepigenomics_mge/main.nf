include { MODKIT_PILEUP         } from '../../../modules/nf-core/modkit/pileup/main'
include { NANOMOTIF_FIND_MOTIFS } from '../../../modules/local/nanomotif/find_motifs/main'
include { GENOMAD_ENDTOEND      } from '../../../modules/nf-core/genomad/endtoend/main'

workflow METAEPIGENOMICS_MGE {
    take:
    ch_bam_bai    // channel: [ val(meta), path(bam), path(bai) ]
    ch_contigs    // channel: [ val(meta), path(contigs) ]
    ch_bins       // channel: [ val(meta), path(bins) ]
    ch_genomad_db // channel: [ val(dbmeta), path(db) ] or null

    main:
    def ch_versions        = channel.empty()
    def ch_genomad_summary = channel.empty()

    // 1. Extract site-specific modification pileups (bedMethyl) from modBAM
    def ch_modkit_inputs = ch_bam_bai
        .join(ch_contigs)
        .multiMap { meta, bam, bai, contigs ->
            bam_bai: [ meta, bam, bai ]
            fasta:   [ meta, contigs, [] ]
        }

    MODKIT_PILEUP(
        ch_modkit_inputs.bam_bai,
        ch_modkit_inputs.fasta,
        [ [id: 'empty'], [] ]
    )

    // 2. De novo methylated motif discovery & bin/contig linkage
    def ch_nanomotif_in = ch_contigs
        .join(MODKIT_PILEUP.out.bedgz)
        .join(ch_bins, remainder: true)
        .map { meta, contigs, bedgz, bins ->
            [ meta, contigs, bedgz, bins ?: [] ]
        }

    NANOMOTIF_FIND_MOTIFS(
        ch_nanomotif_in
    )

    // 3. Mobile genetic element (plasmid/virus) identification (when DB provided)
    if (ch_genomad_db) {
        GENOMAD_ENDTOEND(
            ch_contigs,
            ch_genomad_db
        )
        ch_genomad_summary = GENOMAD_ENDTOEND.out.plasmid_summary.mix(GENOMAD_ENDTOEND.out.virus_summary)
    }

    emit:
    bedgz           = MODKIT_PILEUP.out.bedgz
    motifs          = NANOMOTIF_FIND_MOTIFS.out.motifs
    bin_motifs      = NANOMOTIF_FIND_MOTIFS.out.bin_motifs
    nanomotif_dir   = NANOMOTIF_FIND_MOTIFS.out.nanomotif_dir
    genomad_summary = ch_genomad_summary
    versions        = ch_versions
}

