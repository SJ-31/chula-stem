nextflow.enable.types = true

process BQSR {
    input:
    record(
        id: String,
        aligned: Path,
        suffix: String
    )
    // Recalibrate and also obtain covariate plot
    reference: String
    known_sites: List<String>
    record_recal: Boolean

    output:
    record(
        id: id,
        aligned: file(recal),
        suffix: suffix,
        report: file(report, optional: true),
        recal_tables: file(recal_dir),
    )

    topic:
    record(id: id, suffix: suffix, process: "bqsr", file: "bqsr.log") >> "logs"
    tuple("bqsr", eval("gatk --version | grep GATK | sed 's/.*v//'")) >> "versions"

    script:
    recal = "${id}${suffix}-recal.bam"
    report = "${id}${suffix}-AnalyzeCovariates.pdf"
    recal_dir = "recalibration_tables"
    sites_command = known_sites.collect { val -> "--known-sites ${val}" }.join(' ')
    """
    gatk BaseRecalibrator \\
        -R ${reference} \\
        -I ${aligned} \\
        ${sites_command} \\
        -O recalibration_1.table

    gatk ApplyBQSR \\
        -R ${reference} \\
        -I ${aligned} \\
        -bqsr-recal-file recalibration_1.table \\
        -O ${recal}

    mkdir "${recal_dir}"
    mv recalibration_1.table ${recal_dir}

    if [[ ${record_recal} == "true" ]]; then
        gatk BaseRecalibrator \\
            -R ${reference} \\
            -I ${recal} \\
            ${sites_command} \\
            -O recalibration_2.table

        gatk AnalyzeCovariates \\
            -before recalibration_1.table \\
            -after recalibration_2.table \\
            -plots ${report}

        mv recalibration_2.table ${recal_dir}
    else
        echo "Report not requested" > ${report}
    fi

    get_nextflow_log.bash bqsr.log
    """
}
