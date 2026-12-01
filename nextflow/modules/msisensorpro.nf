nextflow.enable.types = true

process MSISENSORPRO_SCAN {
    input:
    genome: String

    output:
    file(scan_file)

    script:
    scan_file = file(genome).name
    args = task.ext.args ?: ""
    """
    msisensor-pro scan -d ${genome} ${args} -o ${scan_file}  
    """
}

process MSISENSORPRO {
    input:
    record(id: String,
           normal_bam: Path?,
           tumor_bam: Path,
           normal_bam_index: Path?,
           tumor_bam_index: Path
    )
    reference: Path
    omics_type: String

    output:
    record(id: id, unstable: file(unstable_file), all: file(all_file), summary: file(summary_file), dis: file(dis_file))
    
    topic:
    record(id: id, process: "msisensorpro", file: file("msisensorpro.log")) >> "logs"
    tuple("msisensorpro", eval("script -q -c 'msisensor-pro --version' | grep Version | sed 's/Version: //'")) >> "versions"

    script:
    prefix = "${id}-MSIsensor-pro"
    command = normal_bam ? "msi" : "pro"
    n_flag = normal_bam ? "-n ${normal_bam}" : ""
    args = task.ext.args ?: ""
    cov_threshold = omics_type == "exome" ? 20 : 15
    all_file = "${prefix}_all.tsv"
    dis_file = "${prefix}_dis.txt"
    summary_file = "${prefix}_summary.tsv"
    unstable_file = "${prefix}_unstable.tsv"
    """
    msisensor-pro ${command} \\
        ${n_flag} \\
        ${args} \\
        -t ${tumor_bam} \\
        -d ${reference} \\
        -o ${prefix} \\
        -c ${cov_threshold}

    mv ${prefix} ${summary_file}
    mv ${prefix}_all ${all_file}
    mv ${prefix}_unstable ${unstable_file}
    mv ${prefix}_dis ${dis_file}
    
    get_nextflow_log.bash msisensorpro.log
    """
}
