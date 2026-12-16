/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { SAMTOOLS_INDEX         } from '../modules/nf-core/samtools/index/main'
include { SAMTOOLS_STATS         } from '../modules/nf-core/samtools/stats/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { BINNING_QC_TAXONOMY    } from '../subworkflows/local/binning_qc_taxonomy/main'
include { METAEPIGENOMICS_MGE    } from '../subworkflows/local/metaepigenomics_mge/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_lrmetaepigenomics_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow LRMETAEPIGENOMICS {

    take:
    ch_samplesheet // channel: [ val(meta), path(bam), path(bai), path(assembly) ]
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir
    checkm2_db
    gtdb_db
    genomad_db
    skip_binning
    skip_genomad

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    def ch_contigs = ch_samplesheet.map { meta, _bam, _bai, assembly -> [ meta, assembly ] }

    //
    // MODULE: Index BAMs when .bai is not supplied in the samplesheet
    //
    def ch_bam_branched = ch_samplesheet
        .map { meta, bam, bai, _assembly -> [ meta, bam, bai ] }
        .branch { _meta, _bam, bai ->
            indexed: bai ? true : false
            unindexed: true
        }

    SAMTOOLS_INDEX(
        ch_bam_branched.unindexed.map { meta, bam, _bai -> [ meta, bam ] }
    )

    def ch_bam_bai = ch_bam_branched.indexed
        .mix(
            ch_bam_branched.unindexed
                .map { meta, bam, _bai -> [ meta, bam ] }
                .join(SAMTOOLS_INDEX.out.index)
        )

    //
    // MODULE: BAM alignment statistics for MultiQC
    //
    def ch_stats_inputs = ch_bam_bai
        .join(ch_contigs)
        .multiMap { meta, bam, bai, contigs ->
            bam_bai: [ meta, bam, bai ]
            fasta:   [ meta, contigs, [] ]
        }

    SAMTOOLS_STATS(
        ch_stats_inputs.bam_bai,
        ch_stats_inputs.fasta
    )
    ch_multiqc_files = ch_multiqc_files.mix(SAMTOOLS_STATS.out.stats.map { _meta, stats -> stats })

    //
    // Optional database value channels
    //
    def ch_checkm2_db = checkm2_db ? channel.value([ [id: 'checkm2_db'], file(checkm2_db, checkIfExists: true) ]) : null
    def ch_gtdb_db    = gtdb_db    ? channel.value([ [id: 'gtdb_db'],    file(gtdb_db, checkIfExists: true) ])    : null
    def ch_genomad_db = (!skip_genomad && genomad_db) ? channel.value([ [id: 'genomad_db'], file(genomad_db, checkIfExists: true) ]) : null

    //
    // SUBWORKFLOW: Metagenomic binning, MAG QC, and taxonomic classification
    //
    def ch_bins = channel.empty()
    if (!skip_binning) {
        BINNING_QC_TAXONOMY(
            ch_bam_bai,
            ch_contigs,
            ch_checkm2_db,
            ch_gtdb_db
        )
        ch_bins     = BINNING_QC_TAXONOMY.out.bins
        ch_versions = ch_versions.mix(BINNING_QC_TAXONOMY.out.versions)
    }

    //
    // SUBWORKFLOW: Methylation pileup, motif discovery, and MGE identification
    //
    METAEPIGENOMICS_MGE(
        ch_bam_bai,
        ch_contigs,
        ch_bins,
        ch_genomad_db
    )
    ch_versions = ch_versions.mix(METAEPIGENOMICS_MGE.out.versions)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'lrmetaepigenomics_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'lrmetaepigenomics'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
