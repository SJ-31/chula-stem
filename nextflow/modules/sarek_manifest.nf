nextflow.enable.types = true

process SAREK_MANIFEST {
    input:
    sarek_config: Path
    somatic_annotations_from: String
    germline_annotations_from: String

    output:
    record(tool_outs: file("tool_outs.csv"), preprocessed: file("preprocessed.csv"))

    script:
    """
    make_sarek_manifest -c ${sarek_config} \\
       -t tool_outs.csv \\
       -p preprocessed.csv \\
       -a ${germline_annotations_from} \\
       -s ${somatic_annotations_from}
    """
}
