include { PURECN_BAIT_INTERVALS } from "../modules/purecn_bait_intervals.nf"
include { PURECN_COVERAGE as COVERAGE_NORMAL } from "../modules/purecn_coverage.nf"
include { PURECN_COVERAGE as COVERAGE_TUMOR } from "../modules/purecn_coverage.nf"
include { PURECN_NORMALDB } from "../modules/purecn_normaldb.nf"
include { PURECN_CALL } from "../modules/purecn_call.nf"

nextflow.enable.types = true

record Sample {
    id: String
    mutect2_vcf: Path
    tumor_bam: Path
    normal_bam: Path
    tumor_bam_index: Path
    normal_bam_index: Path
}

workflow PURECN_COMPLETE {
    take:
    samples: Channel<Sample>
    panel_of_normals: String?
    genome: Path
    baits: Path
    mappability: Path
    purecn_bait_intervals: Path?
    purecn_mapping_bias: Path?
    purecn_normaldb: Path
    snp_blacklist: Path
    default_ploidy: String
    default_purity: String
    genome_build: String
    purecn_path: String

    main:
    if (!purecn_bait_intervals) {
        baits_proc = PURECN_BAIT_INTERVALS(
            genome,
            baits,
            mappability,
            genome_build,
            purecn_path
        )
        bait_intervals = baits_proc.map { v -> v.baits }
    }
    else {
        bait_intervals = channel.value(purecn_bait_intervals)
    }
    tumor_bam = samples.map { v -> record(id: v.id,
                                          bam_or_cov: v.tumor_bam,
                                          index: v.tumor_bam_index,
                                          prefix: "1-"
    ) }
    normal_bam = samples.map { v -> record(id: v.id,
                                           bam_or_cov: v.normal_bam,
                                           index: v.normal_bam_index,
                                           prefix: "0-",
    ) }


    if (!purecn_normaldb && !purecn_mapping_bias) {
        to_normaldb = COVERAGE_NORMAL(normal_bam,
                                      bait_intervals,
                                      false,
                                      purecn_path)
            .map { val -> val.loess }
            .collect()

        db_ch = PURECN_NORMALDB(to_normaldb,
                                panel_of_normals,
                                genome_build,
                                purecn_path)
        normaldb = db_ch.map { v -> v.db }
        mapping_bias = db_ch.map { v -> v.mapping_bias }
    }
    else {
        normaldb = channel.value(purecn_normaldb)
        mapping_bias = channel.value(purecn_mapping_bias)
    }
    coverage_tumor = COVERAGE_TUMOR(tumor_bam, bait_intervals, false, purecn_path)

    to_call = coverage_tumor
        .map { v -> record(id: v.id, coverage: v.coverage) }
        .join(samples
              .map { v -> record(id: v.id,
                                 mutect2_vcf: v.mutect2_vcf) },
              by: "id")

    purecn_call = PURECN_CALL(
        to_call,
        normaldb,
        bait_intervals,
        mapping_bias,
        snp_blacklist,
        default_purity,
        default_ploidy,
        genome_build,
        purecn_path
    )

    emit:
    normaldb = normaldb
    mapping_bias = mapping_bias
    bait_intervals = bait_intervals
    call = purecn_call
    coverage = coverage_tumor
}
