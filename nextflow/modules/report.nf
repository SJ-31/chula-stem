nextflow.enable.types = true


def pathsIntoString(map: Map) {
    def result = [:]
    map.each { k, v ->
        if (v instanceof String) {
            result[k] = v
        }
        else {
            result[k] = v?.toUriString()
        }
    }
    result
}

process REPORT {
    cache false

    input:
    // WARNING: it's possible for a leftover running process
    // of "UPDATE_GENE_CACHE" to interfere with report generation
    record(
        id: String,
        name: String?,
        gender: String?,
        date_of_birth: String?,
        physician: String?,
        diagnosis: String?,
        hospital: String?,
        sample_type: String?,
        collection_date: String?,
        tumor_sample: String,
        normal_sample: String,
        vcf_format_somatic: Path?,
        vcf_format_germline: Path?,
        vep_small_somatic: Path?,
        vep_small_germline: Path?,
        optitype: Path?,
        ascat_purity_ploidy: String?,
        controlfreec_purity_ploidy: String?,
        msisensorpro: Path?,
        purecn_purity_ploidy: Path?,
        vep_sv_somatic: Path?,
        vep_sv_germline: Path?,
        classify_cnv: Path?,
        cnv_data: Path?,
        sigprofiler: Path?
    )
    cache_path: String
    cosmic_signatures: Path
    mavedb: String?
    significant_hgvs: String?
    clingen_dosage_sensitivity: Path
    clingen_gene: Path
    cnv_reference: Path
    msi_reference: Path
    show_therapies: Boolean
    title: String?
    disclaimer: String?
    front_page_note: String?
    details: String?
    filters: Map

    output:
    record(
        id: id,
        report: file(filename),
        tmpdir: file("report_tmp"),
        mavedb: file("mavedb_nonrelevant", optional: true),
    )

    topic:
    record(id: id, process: "report", file: file("report.log")) >> "logs"

    script:

    filename = "${id}-report.pdf"
    patient_metadata = ["Name": name, "Gender": gender, "Date of Birth": date_of_birth, "Physician": physician, "Diagnosis": diagnosis, "Hospital": hospital, "sample_type": sample_type, "collection_date": collection_date]
    paths = [
        "optitype": optitype,
        "therapy_data_cache": cache_path,
        "freec_purity_ploidy": controlfreec_purity_ploidy,
        "ascat_purity_ploidy": ascat_purity_ploidy,
        "purecn_purity_ploidy": purecn_purity_ploidy,
        "classify_cnv": classify_cnv,
        "vep_small_somatic": vep_small_somatic,
        "vep_small_germline": vep_small_germline,
        "vep_sv_germline": vep_sv_germline,
        "vep_sv_somatic": vep_sv_somatic,
        "vcf_format_germline": vcf_format_germline,
        "vcf_format_somatic": vcf_format_somatic,
        "cosmic_signatures": cosmic_signatures,
        "sigprofiler": sigprofiler,
        "cnv_data": cnv_data,
        "msisensorpro": msisensorpro,
        "clingen_gene": clingen_gene,
        "cnv_reference": cnv_reference,
        "clingen_dosage_sensitivity": clingen_dosage_sensitivity,
        "msi_reference": msi_reference,
        "significant_hgvs": significant_hgvs,
    ]
    other_text = ["title": title, "disclaimer": disclaimer, "front_page_note": front_page_note, "front_page_details": details]
    config = ["paths": pathsIntoString(paths), "metadata": pathsIntoString(patient_metadata), "other_text": pathsIntoString(other_text), "download_therapy_data": false, "show_therapies": show_therapies, "tumor_sample": tumor_sample, "normal_sample": normal_sample]

    to_move = [vcf_format_somatic, vcf_format_germline, vep_small_somatic, vep_small_germline, optitype, purecn_purity_ploidy, vep_sv_germline, vep_sv_somatic, classify_cnv, cosmic_signatures, cnv_data, sigprofiler, clingen_dosage_sensitivity, cnv_reference, msi_reference, msisensorpro, clingen_gene].findAll { v -> v != null }.join(" ")

    json = groovy.json.JsonOutput.toJson(config)
    json_text = groovy.json.JsonOutput.prettyPrint(json)
    mavedb_str = mavedb ? "-m ${mavedb}" : ""
    """
    mkdir report_tmp
    mkdir mavedb_nonrelevant
    mv ${to_move} report_tmp
    
    echo '${json_text}' > config.json
    
    pipeline_report -c config.json \\
        -o ${filename} \\
        ${mavedb_str} \\
        -u ./mavedb_nonrelevant \\
        -d ./report_tmp

    cp config.json report_tmp

    if [[ -z \$(ls mavedb_nonrelevant) ]]; then
        rmdir mavedb_nonrelevant
    fi

    get_nextflow_log.bash report.log
    """
    //
}
