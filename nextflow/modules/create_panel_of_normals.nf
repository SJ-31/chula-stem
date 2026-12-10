nextflow.enable.types = true

process CREATE_PANEL_OF_NORMALS {
    input:
    prefix: String
    vcfs: Bag<Path>
    minimum: Integer
    reference: Path
    external_vcfs: List<String>?

    output:
    record(pon: file(output), pon_ws: file(output_ws), pon_index: file("${output}.tbi"), pon_ws_index: file("${output_ws}.tbi"))

    topic:
    tuple("CREATE_PON", file("create_panel_of_normals.log")) >> "logs"

    script:
    //
    output = "${prefix}-PON.vcf.gz"
    output_ws = "${prefix}-PON_ws.vcg.gz"
    to_sample_spec = vcfs.toList().join("\n")
    to_sample_spec = "${to_sample_spec}\n"
    other_flag = external_vcfs ? " -v other.txt " : ""
    external_vcf_spec = external_vcfs.join("\n")
    """
    echo -e -n "${to_sample_spec}" > samples.txt
    echo -e -n "${external_vcf_spec}" > other.txt

    create_panel_of_normals.bash -l samples.txt \\
        -m ${minimum} \\
        ${other_flag} \\
        -t ${task.cpus} \\
        -o tmp.vcf.gz \\
        -a tmp_ws.vcf.gz

    standardize_vcf_clean.bash -i tmp.vcf.gz \\
        -r ${reference} \\
        -o ${output} 

    gatk IndexFeatureFile -I ${output}

    standardize_vcf_clean.bash -i tmp_ws.vcf.gz \\
        -r ${reference} \\
        -o ${output_ws}
    
    gatk IndexFeatureFile -I ${output_ws}
    
    get_nextflow_log.bash create_panel_of_normals.log
    """
}
// Variant resources like dbSNP or gNOMAD have no samples by default
