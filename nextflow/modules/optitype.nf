nextflow.enable.types = true

// [2026-11-24 Tue] Installed with
// pixi global install optitype==1.5.0 -c conda-forge -c bioconda --with pyomo --with pysam

process OPTITYPE {
    input:
    record(
        id: String,
        fastq_1: Path,
        fastq_2: Path
    )
    data_type: String

    output:
    record(
        id: id,
        tsv: file(out_tsv),
        pdf: file(out_pdf),
    )

    topic:
    record(id: id, process: "optitype", file: file("optitype.log")) >> "logs"
    tuple("optitype", eval("optitype --version | sed 's/optitype, version //'")) >> "versions"    

    script:
    prefix = "${id}-optitype"
    out_tsv = "${prefix}_result.tsv"
    out_pdf = "${prefix}_coverage_plot.pdf"
    data_type_flag = "dna" == data_type ? "--dna" : "--rna"
    args = task.ext.args ?: ""
    """
    optitype run -i "${fastq_1}" -i "${fastq_2}" \
        ${data_type_flag} \
        -o . \
        --prefix "${prefix}" \
        ${args}
    
    get_nextflow_log.bash optitype.log
    """
}
