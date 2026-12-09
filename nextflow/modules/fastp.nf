nextflow.enable.types = true

process FASTP {
    errorStrategy "ignore" // BUG: [2025-07-24 Thu] a weird result for one sample causes this to fail

    input:
    record(
        id: String,
        fastq_1: Path,
        fastq_2: Path,
        suffix: String
    )

    output:
    record(
        id: id,
        fastq_1: file(output1),
        fastq_2: file(output2),
        suffix: suffix,
        failed: file("${id}.fail.fastq.gz", optional: true),
        json: file("${prefix}.json"),
        html: file("${prefix}.html"),
    )

    topic:
    record(id: id, suffix: suffix, process: "fastp", file: "fastp.log") >> "logs"
    tuple("fastp", eval("script -q -c 'fastp --version' | sed 's/fastp //'")) >> "versions"

    script:
    //
    n0 = fastq_1.baseName.replaceAll(".fastq", "")
    n1 = fastq_2.baseName.replaceAll(".fastq", "")
    output1 = "${n0}.fastp.fastq.gz"
    output2 = "${n1}.fastp.fastq.gz"
    prefix = "${id}${suffix}-fastp"
    args = task.ext.args ?: ""
    """
    fastp -i ${fastq_1} -I ${fastq_2} \\
        -h ${prefix}.html \\
        -j ${prefix}.json \\
        -R ${id}_report \\
        --failed_out ${prefix}.fail.fastq.gz \\
        ${args} \\
        -o "${output1}" -O "${output2}"

    get_nextflow_log.bash fastp.log
    """
    //
}
