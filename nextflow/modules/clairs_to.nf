nextflow.enable.types = true

process CLAIRS_TO {


    input:
    record(id: String,
           aligned: Path,
           aligned_index: Path,
           previous_variants: Path?
    )
    reference: String
    target_intervals: String?
    platform: String?

    output:
    record(id: id, vcf: file(output))

    topic:
    record(id: id, process: "clairs-to", file: file("clairs-to.log")) >> "logs"

    script:
    //
    platform_map = ["ILLUMINA": "ilmn"]
    output = "${id}-ClairS-TO.vcf.gz"
    target_flag = target_intervals != "" ? " --bed_fn ${target_intervals} " : ""
    prev_flag = previous_variants && previous_variants.size() != 0 ? "--hybrid_mode_vcf_fn ${previous_variants}" : ""
    args = task.ext.args ?: ""
    platform = platform ?: "ilmn"
    if (platform in platform_map.keySet()) {
        platform = platform_map[platform]
    }
    """
    name=\$( tag_from_sam.sh ${aligned} RG SM )
    run_clairs_to ${args} \\
        --tumor_bam_fn ${aligned} \\
        --ref_fn ${reference} \\
        --sample_name \${name} \\
        --threads ${task.cpus} \\
        --platform ${platform} \\
        ${target_flag} \\
        ${prev_flag} \\
        --output_dir .
    
    bcftools concat snv_*.vcf.gz indel_*.vcf.gz -a -o tmp.vcf.gz
    
    clairs_to_fixes.bash tmp.vcf.gz ${output}

    get_nextflow_log.bash clairs-to.log
    """
}
// TODO: can use panel of normals
