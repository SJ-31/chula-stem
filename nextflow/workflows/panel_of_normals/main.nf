include { FASTP } from "./modules/fastp.nf"
include { BWA } from "./modules/bwa.nf"
include { MARK_DUPLICATES } from "./modules/mark_duplicates.nf"
include { BQSR } from "./modules/bqsr.nf"
include { SAMTOOLS_INDEX } from "./modules/samtools_index.nf"
include { MUTECT2 } from "./modules/mutect2.nf"
include { CLAIRS_TO } from "./modules/clairs_to.nf"
include { FREEBAYES_JOINT } from "./modules/freebayes.nf"
include { LOFREQ } from "./modules/lofreq.nf"
include { CREATE_PANEL_OF_NORMALS } from "./modules/create_panel_of_normals.nf"

nextflow.enable.types = true

params {
    input: Path
    callers: String = "mutect2,freebayes,clairs-to,lofreq"
    genome: String
    cohort: String = "cohort"
    known_variants: List<String> = []
    targets: String?
    platform: String?
    clairs_to_platform: String = "ilmn"
    min_samples: Integer = 2
    external_vcfs: List<String> = []
}

workflow {

    main:
    input_ch = channel.of(params.input)
        .flatMap { v -> v.splitCsv(header: true) }
    callers = params.callers.tokenize(",")
    fastq_ch = input_ch
        .filter { v -> v?.fastq_1 && v?.fastq_2 }
        .map { v ->
            record(
                id: v.id,
                fastq_1: file(v.fastq_1),
                fastq_2: file(v.fastq_2),
                suffix: "",
            )
        }
    aligned_from_input = input_ch
        .filter { v -> v?.aligned && v?.aligned_index }
        .map { v ->
            record(
                id: v.id,
                aligned: file(v.aligned),
                aligned_index: file(v.aligned_index),
            )
        }
    vcf_from_input = input_ch
        .filter { v -> v?.vcf }
        .map { v -> record(id: v.id, vcf: file(v.vcf)) }


    if (callers) {
        fastp = FASTP(fastq_ch)
        to_bwa = fastp.map { v -> record(id: v.id, fastq_1: v.fastq_1, fastq_2: v.fastq_2, suffix: v.suffix, rgpl: params.platform) }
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

        indices = SAMTOOLS_INDEX(aligned_only)

        to_pon = aligned_only.join(indices, by: "id").mix(aligned_from_input)
        renamed_as_tumor = to_pon.map { v ->
            record(
                id: v.id,
                tumor: v.aligned,
                tumor_index: v.aligned_index,
            )
        }

        lofreq = "lofreq" in callers
            ? LOFREQ(
                renamed_as_tumor,
                params.genome,
                params.targets,
                null,
            )
            : channel.empty()

        mutect2 = "mutect2" in callers
            ? MUTECT2(
                renamed_as_tumor,
                params.genome,
                params.targets,
                null,
                null,
            )
            : channel.empty()

        clairs_to = "clairs-to" in callers
            ? CLAIRS_TO(
                to_pon,
                params.genome,
                params.targets,
                params.clairs_to_platform,
            )
            : channel.empty()

        freebayes = "freebayes" in callers
            ? FREEBAYES_JOINT(
                params.cohort,
                to_pon.map { v -> v.aligned }.collect(),
                to_pon.map { v -> v.aligned_index }.collect(),
                params.genome,
                params.targets,
            )
        : null
        // BUG: you want to add freebayes to `external_vcfs` somehow
        // so that it isn't incorrectly considered as representing
        // a single sample

        vcf_ch = mutect2
            .map { v -> record(id: v.id, vcf: v.vcf) }
            .mix(clairs_to)
            .mix(lofreq)
            .mix(
                freebayes.map { v -> record(id: "freebayes_joint", vcf: v) }
            )
    }
    else {
        vcf_ch = vcf_from_input
        mutect2 = channel.empty()
        clairs_to = channel.empty()
    }

    pon = CREATE_PANEL_OF_NORMALS(
        params.cohort,
        vcf_ch.map { v -> v.vcf }.collect(),
        params.min_samples,
        file(params.genome),
        params.external_vcfs,
    )

    publish:
    mutect2 = mutect2
    lofreq = lofreq
    clairs_to = clairs_to
    pon = pon
    freebayes = freebayes
}

output {
    pon {
    }
    mutect2 {
        path { v -> "variant_calling/${v.id}/mutect2" }
    }
    lofreq {
        path { v -> "variant_calling/${v.id}/lofreq" }
    }
    clairs_to {
        path { v -> "variant_calling/${v.id}/clairs-to" }
    }
    freebayes {
        path { "variant_calling" }
    }
}
