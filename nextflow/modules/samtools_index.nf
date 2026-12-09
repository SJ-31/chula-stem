nextflow.enable.types = true

process SAMTOOLS_INDEX {

    input:
    record(id: String, aligned: Path)

    output:
    record(id: id, aligned_index: file("${aligned}.bai"))

    script:
    //
    """
    samtools index ${aligned}
    """
}
