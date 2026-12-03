nextflow.enable.types = true

process PURECN_COVERAGE {
    input:
    record(
        id: String,
        bam_or_cov: Path,
        index: Path,
        prefix: String
    )
    bait_intervals: Path
    normalize_only: Boolean
    purecn_path: String

    output:
    // PureCN supports using third-party tools for coverage calculation. If `normalize_only` is true, then the precomputed coverage files are GC-normalized
    record(
        id: id,
        loess: file(o1),
        coverage: file(o2),
    )

    topic:
    record(id: id, process: "purecn_coverage", file: "purecn_coverage.log") >> "logs"
    tuple("PureCN", eval("Rscript -e \"message(installed.packages()['PureCN', 'Version'])\"")) >> "versions"    

    script:
    o1 = "${prefix}${id}-coverage_loess.txt.gz"
    o2 = "${prefix}${id}-coverage.txt.gz"
    sample_flag = normalize_only ? " --coverage " : " --bam "
    args = task.ext.args ?: ""

    """
    Rscript ${purecn_path}/Coverage.R \\
        ${args} \\
        --out-dir . \\
        ${sample_flag} ${bam_or_cov} \\
        --intervals ${bait_intervals} \\
        --cores ${task.cpus}

    mv *_loess.txt.gz ${o1}
    mv *_coverage.txt.gz ${o2}

    get_nextflow_log.bash purecn_coverage.log
    """
}
