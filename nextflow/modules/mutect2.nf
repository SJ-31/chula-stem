nextflow.enable.types = true


process MUTECT2 {

    input:
    record(id: String,
           tumor: Path,
           tumor_index: Path,
           normal: Path?,
           normal_index: Path?,
           normal_sample_name: String?
    )
    reference: String
    target_intervals: String? // For exome data, path to target intervals file
    germline_resource: String? // A germline resource in the form of a population vcf with AF
    panel_of_normals: String?
    interval_padding: Integer

    output:
    record(id: id, variants: file(out), raw: file(raw), stats: file(stats))
    topic:
    record(id: id, file: file("mutect2.log")) >> "logs"

    script:
    //
    out = "${id}-Mutect2.vcf.gz"
    stats = "${out}.stats"
    raw = "${id}-Mutect2_raw.tar.gz"
    tumor_only = normal == null
    target_flag = target_intervals ? " --intervals ${target_intervals} " : ""
    normal_flag = !tumor_only ? "-I ${normal} -normal ${normal_sample_name} " : ""

    args = task.ext.args ?: ""
    germline_flag = germline_resource ? " --germline-resource ${germline_resource} " : ""
    pon_flag = panel_of_normals ? " --panel-of-normals ${panel_of_normals}" : ""

    // Required for PureCN
    genotype_germline_flag = !tumor_only ? " --genotype-germline-sites true" : ""
    genotype_pon_flag = panel_of_normals ? "--genotype-pon-sites true" : ""
    """
    gatk Mutect2 \\
        ${args} \\
        -R ${reference} \\
        -I ${tumor} \\
        ${normal_flag} \\
        ${germline_flag} \\
        ${pon_flag} \\
        ${genotype_germline_flag} \\
        ${genotype_pon_flag} \\
        ${target_flag} \\
        --f1r2-tar-gz ${raw} \\
        --interval-padding ${interval_padding} \\
        --output ${out}

    get_nextflow_log.bash mutect2.log
    """
}
