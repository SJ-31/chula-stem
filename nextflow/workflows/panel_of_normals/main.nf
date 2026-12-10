include { FASTP } from "./modules/fastp.nf"
include { BWA } from "./modules/bwa.nf"
include { MARK_DUPLICATES } from "./modules/mark_duplicates.nf"
include { BQSR } from "./modules/bqsr.nf"
include { SAMTOOLS_INDEX } from "./modules/samtools_index.nf"
include { MUTECT2 } from "./modules/mutect2.nf"
include { CLAIRS_TO } from "./modules/clairs_to.nf"

nextflow.enable.types = true

params {
    input: Path
    callers: String = "mutect2,octopus,clairs-to"
    genome: String
    cohort: String = "cohort"
    known_variants: List<String> = []
    targets: String?
    mutect2_interval_padding: Integer = 50
    platform: String?
}
// TODO: put down previous vcf as a field in the input csv
// and have the option to specify samples with different file formats
// the structure of the input should be
// id,fastq_1,fastq_2,vcf,aligned,aligned_index
// Split up each sample depending on what file is available
// TODO: set up https://github.com/freebayes/freebayes
// TODO: set up https://github.com/CSB5/lofreq

workflow {
    input_ch = channel.of(params.input)
        .flatMap { v -> v.splitCsv(header: true) }
    callers = params.callers.tokenize(",")
    fastq_ch = input_ch
        .filter { v -> v?.fastq_1 && v?.fastq_2 }
        .map { v ->
            record(
                id: v.id,
                fastq_1: v.fastq_1,
                fastq_2: v.fastq_2,
                suffix: "",
            )
        }
    aligned_from_input = input_ch
        .filter { v -> v?.aligned && v?.aligned_index }
        .map { v ->
            record(
                id: v.id,
                aligned: v.aligned,
                aligned_index: v.aligned_index,
            )
        }
    vcf_from_input = input_ch
        .filter { v -> v?.vcf }
        .map { v -> record(id: v.id, vcf: v.vcf) }


    if (callers) {
        fastp = FASTP(fastq_ch)
        to_bwa = fastp.map { v -> record(id: v.id, fastq_1: v.fastq_1, fastq_2: v.fastq_2, suffix: v.suffix) }
        mapped = BWA(to_bwa, params.genome)
        dedup = MARK_DUPLICATES(mapped, params.genome)
        recal = BQSR(
            dedup,
            params.genome,
            params.known_variants,
            false,
        )

        aligned_only = recal
            .map { v -> record(id: v.id, aligned: v.aligned) }
            .mix(aligned_from_input)

        indices = SAMTOOLS_INDEX(aligned_only)

        to_pon = aligned_only.join(indices, by: "id")

        mutect2 = "mutect2" in callers
            ? MUTECT2(
                to_pon.map { v ->
                    record(
                        id: v.id,
                        tumor: v.aligned,
                        tumor_index: v.aligned_index,
                    )
                },
                params.genome,
                params.targets,
                null,
                null,
                params.mutect2_interval_padding,
            )
            : channel.empty()
        clairs_to = "clairs-to" in callers
            ? CLAIRS_TO(
                to_pon,
                params.genome,
                params.targets,
                params.platform,
            )
        : channel.empty()
        
    }
}
