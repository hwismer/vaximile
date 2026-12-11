// vaximile: tumour neoantigen discovery from paired tumour/normal DNA and tumour RNA sequencing.

include { VAXIMILE } from './workflows/vaximile'
include { PIPELINE_INITIALISATION } from './subworkflows/pipeline_init.nf'


// MAIN WORKFLOW
workflow {

    main:

    if (params.help || params.containsKey('helpFull')) {
        System.exit(0)
    }

    PIPELINE_INITIALISATION(
        params.samplesheet,
        params.capture_kits
    )

    VAXIMILE(
        PIPELINE_INITIALISATION.out.samplesheet,
        PIPELINE_INITIALISATION.out.capture_kits
    )

    publish:
    multiqc_reports = VAXIMILE.out.multiqc_reports
    somalier_relatedness = VAXIMILE.out.somalier_relatedness
    markdup_bams = VAXIMILE.out.markdup_bams
    preproc_bams = VAXIMILE.out.preproc_bams
    star_bam = VAXIMILE.out.star_bam
    germline_vcf_table = VAXIMILE.out.germline_vcf_table
    ascat_results = VAXIMILE.out.ascat_results
    hla_loh = VAXIMILE.out.hla_loh
    hla_loh_plots = VAXIMILE.out.hla_loh_plots
    somatic_vcf = VAXIMILE.out.somatic_vcf
    somatic_vcf_table = VAXIMILE.out.somatic_vcf_table
    germline_vcf = VAXIMILE.out.germline_vcf
    optitype_calls = VAXIMILE.out.optitype_calls
    hlahd_calls = VAXIMILE.out.hlahd_calls
    hla_pvac_input = VAXIMILE.out.hla_pvac_input
    pvacseq = VAXIMILE.out.pvacseq
    pvacseq_mhc_i_combined = VAXIMILE.out.pvacseq_mhc_i_combined
    pvacseq_mhc_ii_combined = VAXIMILE.out.pvacseq_mhc_ii_combined
    pvacfuse = VAXIMILE.out.pvacfuse
    salmon_gene = VAXIMILE.out.salmon_gene
}

// Somatic metamaps will have the somatic_name tag in then while single samples wont. 
// Create publish scope based on somatic_name presence.
def publish_scope(meta) {
    return meta.somatic_name ? "somatic_samples/${meta.somatic_name}" : "samples/${meta.sample_name}"
}

// OUTPUTS
output {
    multiqc_reports {
        path { patient, report -> "${params.outdir}/${patient}/" }
    }
    somalier_relatedness {
        path { patient, table -> "${params.outdir}/${patient}/somalier/" }
    }
    somatic_vcf {
        path { meta, vcf, vcf_index -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/somatic" }
    }
    somatic_vcf_table {
        path { meta, table -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/somatic" }
    }
    optitype_calls {
        path { meta, tsv, pdf -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/hla_typing/optitype/" }
    }
    hlahd_calls {
        path { meta, calls -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/hla_typing/hlahd/" }
    }
    hla_pvac_input {
        path { meta, calls -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/hla_typing/" }
    }
    pvacseq {
        path { meta, pvacseq_dir -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/neoantigen_prediction/" }
    }
    pvacseq_mhc_i_combined {
        path { patient, report -> "${params.outdir}/${patient}/pvac_aggregated/pvacseq/" }
    }
    pvacseq_mhc_ii_combined {
        path { patient, report -> "${params.outdir}/${patient}/pvac_aggregated/pvacseq/" }
    }
    pvacfuse {
        path { meta, pvacfuse_dir -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/neoantigen_prediction" }
    }
    germline_vcf {
        path { meta, vcf, tbi -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/germline/" }
    }
    germline_vcf_table {
        path { meta, tsv -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/germline/" }
    }
    markdup_bams {
        path { meta, bam, bai -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/alignment/" }
    }
    preproc_bams {
        path { meta, bam, bai -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/alignment/" }
    }
    star_bam {
        path { meta, bam, bai -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/alignment/" }
    }
    ascat_results {
        path { meta, result -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/CNV/ascat/" }
    }
    salmon_gene {
        path { meta, gene_abundance -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/salmon" }
    }
    hla_loh {
        path { _somatic_name, meta, res -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/hla_loh/" }
    }
    hla_loh_plots {
        path { _somatic_name, meta, plots -> "${params.outdir}/${meta.patient}/${publish_scope(meta)}/hla_loh/" }
    }

}
