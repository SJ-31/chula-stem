nextflow.enable.types = true

process MARK_DUPLICATES {
    input:
    record(id: String,
           aligned: Path,    
           suffix: String?
    )
    reference: String

    output:
    record(id: id, aligned: file(out), qc: file(txt), suffix: suffix)
    
    topic:
    record(id: id, suffix: suffix, process: "mark_duplicates", file: "dedup.log") >> "logs"
    tuple("mark_duplicates", eval("gatk --version | grep GATK | sed 's/.*v//'")) >> "versions"

    script:
    suffix = suffix ?: ""
    out = "${id}${suffix}-dedup.bam"
    txt = "${id}${suffix}-dedup_metrics.txt"
    """
    gatk SortSam -I ${aligned} \\
        -O sorted.bam \\
        --SORT_ORDER coordinate

    gatk ReorderSam -I sorted.bam \\
        -O reordered.bam \\
        --SEQUENCE_DICTIONARY ${reference}

    gatk MarkDuplicates \\
        -I sorted.bam \\
        --ASSUME_SORT_ORDER coordinate \\
        -M ${txt} \\
        -O ${out}

    get_nextflow_log.bash dedup.log
    """
}
// GATK requires that reads are sorted in coordinate order
// Contigs are also expected to be ordered the same way across files
