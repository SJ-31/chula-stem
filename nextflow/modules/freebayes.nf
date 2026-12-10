
nextflow.enable.types = true

process FREEBAYES_JOINT {
    input:
    prefix: String
    all_aligned: Bag<Path>
    all_aligned_index: Bag<Path>
    reference: String
    targets: String?
    
    output:
    file(joint_calls)

    topic:
    record(process: "freebayes_joint", file: file("freebayes_joint")) >> "logs"
    tuple("freebayes", eval("freebayes --version | sed 's/.*v//'")) >> "versions"
    
    script:
    joint_calls = "${prefix}-freebayes_joint.vcf.gz"
    args = task.ext.args ?: ""
    targets_flag = targets ? "-targets ${targets}" : ""
    """
    freebayes ${args} -f ${reference} \\
        ${targets_flag} \\
        ${all_aligned} | \\
        bcftools view -O z > ${joint_calls}
    
    get_nextflow_log.bash freebayes_joint.log
    """
} 
