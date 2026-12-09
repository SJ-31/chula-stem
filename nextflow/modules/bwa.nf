nextflow.enable.types = true

process BWA {
    input:
    record(
        id: String,
        fastq_1: Path,
        fastq_2: Path,
        suffix: String?,
        rglb: String?,
        rgpl: String?,
        rgpu: String?,
        rgsm: String?
    )
    reference: String

    output:
    record(
        id: id,
        aligned: file(out),
        suffix: suffix,
    )

    topic:
    record(id: id, process: "bwa", file: "bwa.log") >> "logs"
    tuple("bwa", eval("bwa-mem3 version")) >> "versions"

    script:
    //
    suffix = suffix ?: ""
    out = "${id}${suffix}.bam"
    rgpl = rgpl ?: "ILLUMINA"
    rgsm = rgsm ?: "${id}${suffix}"
    rglb = rglb ?: "${id}${suffix}"
    rgpu = rgpu ?: "1"
    """
    bwa-mem3 mem \\
        -o aligned.sam \\
        -v 3 \\
        -t ${task.cpus} \\
        ${reference} \\
        ${fastq_1} ${fastq_2}

    samtools view -S -b aligned.sam > aligned.bam
    get_nextflow_log.bash bwa.log

    gatk AddOrReplaceReadGroups \\
        -I aligned.bam \\
        -O ${out} \\
        --RGLB ${rglb} \\
        --RGPL ${rgpl} \\
        --RGPU ${rgpu} \\
        --RGSM ${rgsm}
    """
}
