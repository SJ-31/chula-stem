nextflow.enable.types = true

process PURECN_NORMALDB {

    input:
    normals: Bag<Path>
    pon: String?
    genome_build: String
    purecn_path: String

    output:
    record(
        db: file(output),
        mapping_bias: file(mapping_bias, optional: true),
        mapping_bias_hq: file(mapping_bias_hq, optional: true),
        png: file(png),
        low_cov: file(low_cov),
    )

    topic:
    record(process: "purecn_normaldb", file: file("purecn_normaldb.log")) >> "logs"
    tuple("PureCN", eval("Rscript -e \"message(installed.packages()['PureCN', 'Version'])\"")) >> "versions"    

    script:
    output = "normalDB_${genome_build}.rds"
    png = "interval_weights_${genome_build}.png"
    low_cov = "low_coverage_targets_${genome_build}.bed"
    mapping_bias = "mapping_bias_${genome_build}.rds"
    mapping_bias_hq = "mapping_bias_hq_sites_${genome_build}.bed"

    args = task.ext.args ?: ""
    pon_flag = pon ? " --normal-panel ${pon}" : ""

    """
    ls *coverage*.txt.gz > files.list

    Rscript ${purecn_path}/NormalDB.R \\
        ${args} \\
        --out-dir . \\
        --coverage-files files.list \\
        ${pon_flag} \\
        --genome ${genome_build}

    get_nextflow_log.bash purecn_normaldb.log
    """
    //
}
