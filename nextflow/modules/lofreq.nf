nextflow.enable.types = true

// [2026-12-10 Thu] Installed with
// pixi global install lofreq=2.1.5 -c conda-forge -c bioconda --with libdeflate=1.25

process LOFREQ {
    input:
    record(
        id: String,
        tumor: Path,
        tumor_index: Path,
        normal: Path?,
        normal_index: Path?
    )
    reference: String
    targets: String?
    germline_resource: String? // A germline resource in the form of a population vcf with AF

    output:
    record(id: id, vcf: file(output))

    topic:
    record(id: id, file: file("lofreq.log")) >> "logs"
    tuple("lofreq", eval("lofreq version | grep version | sed 's/.*: //'")) >> "versions"

    script:
    output = "${id}-lofreq.vcf.gz"
    germline_flag = germline_resource ? "-d ${germline_resource}" : ""
    call_command = normal == null ? "call" : "somatic"
    file_input = normal == null ? "${tumor}" : "-n ${normal} -t ${tumor} ${germline_flag}"
    target_flag = targets ? "-l ${targets}" : ""
    args = task.ext.args ?: ""
    """
    lofreq ${call_command} ${args} \\
        ${target_flag} \\
        -f ${reference} \\
        ${file_input} | \\
        bcftools view -O z > ${output}
    
    get_nextflow_log.bash mutect2.log
    """
}
