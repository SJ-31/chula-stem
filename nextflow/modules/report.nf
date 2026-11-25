nextflow.enable.types = true


process REPORT {
    input:
    record(
        id: String,
        // Patient metadata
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
        // Tool outputs
        vcf_format_somatic: Path?,
        vcf_format_germline: Path?,
        vep_small_somatic: Path?,
        vep_small_germline: Path?,
        optitype: Path?,
        ascat_purity_ploidy: String?,
        controlfreec_purity_ploidy: String?,
        purecn_purity_ploidy: Path?,
        vep_sv_somatic: Path?,
        vep_sv_germline: Path?,
        classify_cnv: Path?,
        cnv_data: Path?,
        sigprofiler: Path?
    )
    cache_path: String
    cosmic_signatures: String?
    clingen_dosage_sensitivity: Path
    cnv_reference: Path
    msi_reference: Path
    show_therapies: Boolean
    title: String?
    disclaimer: String?
    front_page_note: String?
    details: String?

    output:
    record(id: String, report: file(filename), tmpdir: file("report_tmp"))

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
        "cosmic_signatures": cosmic_signatures,
        "sigprofiler": sigprofiler,
        "cnv_reference": cnv_reference,
        "clingen_dosage_sensitivity": clingen_dosage_sensitivity, 
        "msi_reference": msi_reference,
    ]
    other_text = ["title": title, "disclaimer": disclaimer, "front_page_note": front_page_note, "details": details]
    config = ["paths": paths, "metadata": patient_metadata, "other_text": other_text, "download_therapy_data": false, "show_therapies": show_therapies]
    json_text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(config))
    """
    echo '${json_text}' > config.json
    
    pipeline_report -c config.json \\
        -o ${filename} \\
        -d ./report_tmp

    get_nextflow_log.bash report.log
    """
    //
}
