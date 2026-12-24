include { OPTITYPE } from "./modules/optitype.nf"
include { MERGE_FASTQ } from "./modules/merge_fastq.nf"
include { PURECN_COMPLETE } from "./subworkflows/purecn_complete.nf"
include { SAREK_MANIFEST } from "./modules/sarek_manifest.nf"
include { CONCAT_VCF } from "./modules/concat_vcf.nf"
include { SIGPROFILERASSIGNMENT } from "./modules/sigprofilerassignment.nf"
include { EXTRACT_FORMAT_FIELDS } from "./modules/extract_format_fields.nf"
include { UPDATE_GENE_CACHE } from "./modules/update_gene_cache.nf"
include { MERGE_CLASSIFY_CNV } from "./modules/merge_classify_cnv.nf"
include { REPORT } from "./modules/report.nf"
include { FORMAT_VEP_VCF } from "./modules/format_vep_vcf.nf"
include { MSISENSORPRO ; MSISENSORPRO_SCAN } from "./modules/msisensorpro.nf"
include { GET_CLINGEN_DOSAGE_SENSITIVITY ; GET_CLINGEN_GENE_DISEASE_VALIDITY ; GET_CLINVAR ; GET_DBVAR_SOMATIC_SV ; GET_CNV_REFERENCE ; GET_MSI_REFERENCE ; GET_GNOMAD_CNV ; GET_COSMIC_SIGNATURES } from "./modules/resources.nf"

nextflow.enable.types = true
params {
    sarek_config: Path
    defaults: Map = [purity: 1, ploidy: 2]
    update_cache: Boolean = true
    somatic_annotations_from: String = "consensus,mutect2"
    germline_annotations_from: String = "consensus,haplotypecaller"
    genome: String?
    patient_metadata: Path
    // CSV file with seven fields: patient, name, gender, date_of_birth,
    // physician, diagnosis, hospital
    // `patient` must match the patient name in the original sarek manifest
    tools: String = "purecn,optitype,sigprofiler,msisensorpro"
    gene_data_cache: String = ""
    sigprofiler_volume: String?
    sigprofiler_exclude: Path?
    cosmic_signatures: String?
    mavedb: String?
    open_targets: String?
    panel_of_normals: Path?
    baits: Path?
    save_references: Boolean = true

    msisensorpro_scan: String?
    purecn_bait_intervals: Path?
    purecn_mapping_bias: Path?
    purecn_mappability: String?
    significant_hgvs: String?
    // The GEM mappability file used by Control-FREEC
    // cannot be read by PureCN. Use the files listed in
    // the vignette
    purecn_path: String?
    purecn_normaldb: Path?
    snp_blacklist: Path?
    clingen_dosage: String?
    clingen_gene: String?
    clinvar: String?
    dbvar_somatic_sv: String?
    gnomad_cnv: String?
    // Report parameters
    show_therapies: Boolean = true
    report_title: String = "TITLE PLACEHOLDER"
    report_disclaimer: String = "DISCLAIMER PLACEHOLDER"
    report_front_page_note: String = "FRONT PAGE NOTE PLACEHOLDER"
    report_details: String = "DETAILS PLACEHOLDER"
    filters: Map = [:]
}
// NOTE: https://github.com/nf-core/sarek/blob/master/conf/igenomes.config for the igenomes references

def checkValidFile(f: String?, message: String) {
    if (!f || !file(f).exists()) {
        throw new Exception(message)
    }
}

process WRITE_LINES {
    input:
    lines: Bag<String>
    filename: String

    output:
    file(filename)

    script:
    joined = lines.join("\n")
    """
    echo -e "${joined}" > ${filename} 
    """
}

workflow {

    main:
    tools = params.tools.tokenize(",")

    sarek_out = SAREK_MANIFEST(params.sarek_config, params.somatic_annotations_from, params.germline_annotations_from)

    preprocessed = sarek_out
        .flatMap { v ->
            v.preprocessed.splitCsv(header: true)
        }
        .map { row ->
            record(
                id: row.id,
                status: row.status as Integer,
                recal: row.recal,
                recal_index: row.recal_index,
                fastq_1: row.fastq_1,
                fastq_2: row.fastq_2,
                split_fastq: row.split_fastq,
            )
        }

    tool_outs = sarek_out.flatMap { v ->
        v.tool_outs.splitCsv(header: true)
    }

    id_ch = tool_outs.map { v -> v.id }.unique().map { v -> record(id: v) }
    tumor_samples = tool_outs
        .filter { v -> v.tumor_sample && !v.tumor_sample.isEmpty() }
        .map { v -> record(id: v.id, tumor_sample: v.tumor_sample) }
        .unique()
    normal_samples = tool_outs
        .filter { v -> v.normal_sample && !v.normal_sample.isEmpty() }
        .map { v -> record(id: v.id, normal_sample: v.normal_sample) }
        .unique()

    sv_tumor_to_concat = tool_outs
        .filter { v -> v.vep_manta_somatic || v.vep_tiddit || v.vep_manta_diploid }
        .map { v ->
            if (v.output_type == "germline") {
                record(
                    id: v.id,
                    category: "sv_germline",
                    vcfs: ([v?.vep_manta_somatic, v?.vep_tiddit, v?.vep_manta_diploid].findAll { el -> el }.toList()),
                )
            }
            else {
                record(
                    id: v.id,
                    category: "sv_somatic",
                    vcfs: ([v?.vep_manta_somatic, v?.vep_tiddit].findAll { el -> el }.toList()),
                )
            }
        }

    sv_tumor_concat = CONCAT_VCF(sv_tumor_to_concat)


    to_extract_format = tool_outs.map { v ->
        def res = [:]
        ["deepvariant", "freebayes", "strelka", "tiddit", "deepsomatic", "manta_somatic", "muse", "mutect2", "strelka_indels", "haplotypecaller", "deepvariant"].each { el ->
            if (v[el] && file(v[el]).exists()) {
                res[el] = file(v[el])
            }
        }
        record(
            id: v.id,
            caller2vcfs: res,
            category: v.output_type == "germline" ? "germline" : "somatic",
            normal_sample: v.normal_sample,
            tumor_sample: v.tumor_sample,
        )
    }
    format_fields = EXTRACT_FORMAT_FIELDS(to_extract_format)

    cnv_to_merge = tool_outs
        .map { v ->
            def res = [:]
            ["purecn_cns", "controlfreec_cns", "ascat_cns", "cnvkit_cns"].each { el ->
                if (v[el] && file(v[el]).exists()) {
                    res[el.replace("_cns", "")] = file(v[el])
                }
            }
            record(id: v.id, caller2cnv_file: res)
        }
        .filter { v -> v.caller2cnv_file.size() > 1 }

    merged_cnvs = MERGE_CLASSIFY_CNV(cnv_to_merge, "hg38")

    clingen_dosage = params.clingen_dosage ? channel.value(file(params.clingen_dosage)) : GET_CLINGEN_DOSAGE_SENSITIVITY()
    clingen_gene = params.clingen_gene ? channel.value(file(params.clingen_gene)) : GET_CLINGEN_GENE_DISEASE_VALIDITY()

    to_vep_tsv = tool_outs
        .filter { v -> v.vcf_to_extract }
        .map { v ->
            record(
                id: v.id,
                vcf: file(v.vcf_to_extract),
                category: v.output_type == "germline"
                    ? "small_germline"
                    : "small_somatic",
            )
        }
        .mix(
            sv_tumor_concat.map { el ->
                record(
                    id: el.id,
                    vcf: el.concat,
                    category: el.category,
                )
            }
        )
    vep_tsvs = FORMAT_VEP_VCF(
        to_vep_tsv,
        ["CALLERS", "NCALLERS", "SVTYPE"],
        "CSQ",
    )

    if (params.update_cache) {
        cache_proc = UPDATE_GENE_CACHE(
            vep_tsvs.map { v -> v.tsv }.collect(),
            params.gene_data_cache,
            params.open_targets,
            "SYMBOL",
            true,
        )
        report_cache = cache_proc.map { v -> v.cache }
    }
    else {
        report_cache = channel.value(params.gene_data_cache)
    }




    // * Custom tools
    if ("purecn" in tools) {
        // ** PureCN
        checkValidFile(params.genome, "Genome FASTA required by purecn")
        checkValidFile(params.purecn_mappability, "Mappability file required by purecn")
        checkValidFile(params.purecn_path, "Path to PureCN scripts must be provided")

        genome = file(params.genome)
        purecn_mappability = file(params.purecn_mappability)

        to_purecn = tool_outs
            .filter { v -> v.output_type == "paired" }
            .map { row ->
                record(id: row.id, mutect2_vcf: file(row.mutect2_unfiltered))
            }
            .join(
                preprocessed.filter { v -> v.status == 0 }.map { v ->
                    record(
                        id: v.id,
                        normal_bam: file(v.recal),
                        normal_bam_index: file(v.recal_index),
                    )
                },
                by: "id"
            )
            .join(
                preprocessed.filter { v -> v.status == 1 }.map { v ->
                    record(
                        id: v.id,
                        tumor_bam: file(v.recal),
                        tumor_bam_index: file(v.recal_index),
                    )
                },
                by: "id"
            )

        purecn_complete = PURECN_COMPLETE(
            to_purecn,
            params.panel_of_normals?.toUriString(),
            genome,
            params.baits,
            purecn_mappability,
            params.purecn_bait_intervals,
            params.purecn_mapping_bias,
            params.purecn_normaldb,
            params.snp_blacklist,
            params.defaults.purity as String,
            params.defaults.ploidy as String,
            "hg38",
            params.purecn_path,
        )
        purecn_call = purecn_complete.call
        purecn_bait_intervals = purecn_complete.bait_intervals
        purecn_normaldb = purecn_complete.normaldb
        purecn_coverage = purecn_complete.coverage
        purecn_mapping_bias = purecn_complete.mapping_bias
    }
    else {
        purecn_call = channel.empty()
        purecn_mapping_bias = channel.value(null)
        purecn_normaldb = channel.value(null)
        purecn_bait_intervals = channel.value(null)
        purecn_coverage = channel.empty()
    }
    if ("optitype" in tools) {
        // ** Optitype
        merged = MERGE_FASTQ(
            preprocessed.filter { v -> v.split_fastq }.map { v ->
                record(
                    id: v.id,
                    fastq_dir: v.fastq_1,
                    status: v.status,
                )
            }
        )
        fastq = preprocessed
            .filter { v -> !v.split_fastq }
            .map { v ->
                record(
                    id: v.id,
                    fastq_1: file(v.fastq_1),
                    fastq_2: file(v.fastq_2),
                    status: v.status,
                )
            }
            .mix(merged)
        optitype = OPTITYPE(fastq.filter { v -> v.status == 0 }, "dna")
        to_report_optitype = optitype.map { v -> record(id: v.id, optitype: v.tsv) }
    }
    else {
        optitype = channel.empty()
        to_report_optitype = channel.empty()
    }
    if ("sigprofiler" in tools) {
        // ** Sigprofiler
        checkValidFile(params.sigprofiler_volume, "Sigprofiler volume required by sigprofiler")
        sigprofiler = SIGPROFILERASSIGNMENT(
            tool_outs.filter { v -> v.output_type != "germline" }.map { v ->
                record(
                    id: v.id,
                    vcfs: [file(v.vcf_to_extract)],
                )
            },
            true,
            params.sigprofiler_exclude,
            params.sigprofiler_volume,
        )
        to_report_sigprofiler = sigprofiler.map { v -> record(id: v.id, sigprofiler: v.activities) }
        cosmic_signatures = params.cosmic_signatures ? channel.value(file(params.cosmic_signatures)) : GET_COSMIC_SIGNATURES()
    }
    else {
        to_report_sigprofiler = channel.empty()
        sigprofiler = channel.empty()
        cosmic_signatures = null
    }

    if ("msisensorpro" in tools) {
        // ** MSIsensorpro
        // [2026-11-26 Thu] Added because sarek was having
        // trouble running with msisensorpro enabled
        if (!params.msisensorpro_scan) {
            checkValidFile(params.genome, "Genome FASTA is required if no scan file for msisensorpro is provided")
        }

        msisensorpro_scan = params.msisensorpro_scan ? channel.value(file(params.msisensorpro_scan)) : MSISENSORPRO_SCAN(params.genome)
        to_msisensorpro = preprocessed
            .filter { v -> v.status == 1 }
            .map { v ->
                record(
                    id: v.id,
                    tumor_bam: file(v.recal),
                    tumor_bam_index: file(v.recal_index),
                )
            }
            .join(
                preprocessed.filter { v -> v.status == 0 }.map { v ->
                    record(
                        id: v.id,
                        normal_bam: file(v.recal),
                        normal_bam_index: file(v.recal_index),
                    )
                },
                by: "id",
                remainder: true,
            )
        msisensorpro = MSISENSORPRO(to_msisensorpro, msisensorpro_scan, "exome")
        to_report_msisensorpro = msisensorpro.map { v -> record(id: v.id, msisensorpro: v.unstable) }
    }
    else {
        msisensorpro = channel.empty()
        msisensorpro_scan = channel.value(null)
        to_report_msisensorpro = channel.empty()
    }

    patient_metadata = channel.of(params.patient_metadata)
        .flatMap { v -> v.splitCsv(header: true) }
        .filter { v -> v.patient }
        .map { v -> record(id: v.patient, name: v?.name, gender: v?.gender, date_of_birth: v?.date_of_birth, physician: v?.physician, diagnosis: v?.diagnosis, hospital: v?.hospital, sample_type: v?.sample_type, collection_date: v?.collection_date) }

    purity_ch = tool_outs
        .filter { v -> v?.ascat_purity_ploidy || v?.controlfreec_purity_ploidy || v?.purecn_purity_ploidy }
        .map { v -> record(id: v.id, controlfreec_purity_ploidy: v?.controlfreec_purity_ploidy, ascat_purity_ploidy: v?.ascat_purity_ploidy, purecn_purity_ploidy: v?.purecn_purity_ploidy) }

    // * CNV & MSI Reference data
    clinvar = params.clinvar ? channel.value(file(params.clinvar)) : GET_CLINVAR()
    dbvar_somatic_sv = params.dbvar_somatic_sv ? channel.value(file(params.dbvar_somatic_sv)) : GET_DBVAR_SOMATIC_SV()
    gnomad_cnv = params.gnomad_cnv ? channel.value(file(params.gnomad_cnv)) : GET_GNOMAD_CNV()

    msi_ref = GET_MSI_REFERENCE(clinvar, dbvar_somatic_sv)
    cnv_ref = GET_CNV_REFERENCE(gnomad_cnv, dbvar_somatic_sv)


    // * Final report
    to_report = id_ch
        .join(
            format_fields.filter { v -> v.category == "germline" }.map { v -> record(id: v.id, vcf_format_germline: v.tsv) },
            by: "id",
            remainder: true,
        )
        .join(
            format_fields.filter { v -> v.category == "somatic" }.map { v -> record(id: v.id, vcf_format_somatic: v.tsv) },
            by: "id",
            remainder: true,
        )
        .join(
            vep_tsvs.filter { v -> v.category == "small_germline" }.map { v -> record(id: v.id, vep_small_germline: v.tsv) },
            by: "id",
            remainder: true,
        )
        .join(
            vep_tsvs.filter { v -> v.category == "small_somatic" }.map { v -> record(id: v.id, vep_small_somatic: v.tsv) },
            by: "id",
            remainder: true,
        )
        .join(
            vep_tsvs.filter { v -> v.category == "sv_germline" }.map { v -> record(id: v.id, vep_sv_germline: v.tsv) },
            by: "id",
            remainder: true,
        )
        .join(
            vep_tsvs.filter { v -> v.category == "sv_somatic" }.map { v -> record(id: v.id, vep_sv_somatic: v.tsv) },
            by: "id",
            remainder: true,
        )
        .join(
            merged_cnvs.map { v -> record(id: v.id, classify_cnv: v.classified, cnv_data: v.concordant) },
            by: "id",
            remainder: true,
        )
        .join(purity_ch, by: "id", remainder: true)
        .join(tumor_samples, by: "id", remainder: true)
        .join(normal_samples, by: "id", remainder: true)
        .join(patient_metadata, by: "id", remainder: true)
        .join(to_report_sigprofiler, by: "id", remainder: true)
        .join(to_report_optitype, by: "id", remainder: true)
        .join(to_report_msisensorpro, by: "id", remainder: true)

    report = REPORT(
        to_report,
        report_cache,
        cosmic_signatures,
        params.mavedb,
        params.significant_hgvs,
        clingen_dosage,
        clingen_gene,
        cnv_ref,
        msi_ref,
        params.show_therapies,
        // Decorations
        params.report_title,
        params.report_disclaimer,
        params.report_front_page_note,
        params.report_details,
        params.filters,
    )

    logs = channel.topic("logs")
    versions = WRITE_LINES(
        channel.topic("versions").unique().map { v ->
            "${v[0]} ${v[1]}"
        }.collect(),
        "versions.txt",
    )

    publish:
    // * Publish
    logs = logs
    versions = versions
    optitype = optitype
    to_index = to_report
    purecn_call = purecn_call
    report = report
    clinvar = clinvar
    dbvar_somatic_sv = dbvar_somatic_sv
    gnomad_cnv = gnomad_cnv
    msi_ref = msi_ref
    cnv_ref = cnv_ref
    sarek_out = sarek_out
    purecn_normaldb = purecn_normaldb
    purecn_mapping_bias = purecn_mapping_bias
    purecn_bait_intervals = purecn_bait_intervals
    purecn_coverage = purecn_coverage
    mutational_signatures = sigprofiler
    msisensorpro = msisensorpro
    merged_cnvs = merged_cnvs
    clingen_gene = clingen_gene
    clingen_dosage = clingen_dosage
    // cosmic_signatures = cosmic_signatures
}

output {
    to_index {
        path { v ->
            v.vcf_format_somatic >> "format_fields/${v.id}/${v.vcf_format_somatic?.name}"
            v.vcf_format_germline >> "format_fields/${v.id}/${v.vcf_format_germline?.name}"
            v.vep_small_somatic >> "annotation/${v.id}/${v.vep_small_somatic?.name}"
            v.vep_small_germline >> "annotation/${v.id}/${v.vep_small_germline?.name}"
            v.vep_sv_somatic >> "annotation/${v.id}/${v.vep_sv_somatic?.name}"
            v.vep_sv_germline >> "annotation/${v.id}/${v.vep_sv_germline?.name}"
            v.sigprofiler >> "sigprofilerassignment/${v.id}/${v.sigprofiler?.name}"
            v.msisensorpro >> "msisensorpro/${v.id}/${v.msisensorpro?.name}"
            v.classify_cnv >> "merged_cnvs/${v.id}/${v.classify_cnv?.name}"
            v.optitype >> "optitype/${v.id}/${v.optitype?.name}"
        }
        index {
            path "index.csv"
            header true
        }
    }
    versions {
        path "versions.txt"
    }
    logs {
        path { v -> "logs/${v.id}" }
    }

    msisensorpro {
        path { v -> "msisensorpro/${v.id}" }
    }
    report {
        path { v ->
            v.report >> "report/${v.id}/${v.report.name}"
            v.mavedb >> "report/${v.id}/${v.mavedb?.name}"
        }
    }
    mutational_signatures {
        path { v -> "sigprofilerassignment/${v.id}" }
    }
    merged_cnvs {
        path { v -> "merged_cnvs/${v.id}" }
    }
    sarek_out {
        path { v ->
            v.tool_outs >> v.tool_outs.name
            v.preprocessed >> v.preprocessed.name
        }
    }
    optitype {
        path { v -> "optitype/${v.id}" }
    }
    purecn_call {
        path { v ->
            "purecn/${v.id}"
        }
    }
    purecn_coverage {
        path { v -> "purecn/${v.id}" }
    }
    // * Optionally save references
    clinvar {
        path {
            (params.save_references ? "reference" : null)
        }
    }
    clingen_dosage {
        path { (params.save_references && params.clingen_dosage == null ? "reference" : null) }
    }
    clingen_gene {
        path { (params.save_references && params.clingen_gene == null ? "reference" : null) }
    }
    // cosmic_signatures {
    //     path { (params.save_references && params.cosmic_signatures == null ? "reference" : null) }
    // }
    dbvar_somatic_sv {
        path { (params.save_references ? "reference" : null) }
    }
    gnomad_cnv {
        path { (params.save_references ? "reference/purecn" : null) }
    }
    purecn_bait_intervals {
        path { (params.save_references ? "reference/purecn" : null) }
    }
    purecn_normaldb {
        path { (params.save_references ? "reference/purecn" : null) }
    }
    purecn_mapping_bias {
        path { (params.save_references ? "reference/purecn" : null) }
    }
    msi_ref {
        path {
            (params.save_references ? "reference" : null)
        }
    }
    cnv_ref {
        path {
            (params.save_references ? "reference" : null)
        }
    }
}
