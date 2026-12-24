**Author:** Shann Chongwattananukul

**Date:** 2026-12-24

# Important directories
The following provides an overview of the directory structure in the `/data/project/stemcell` and points to resources you may find useful. In the text below, paths are relative to `/data/project/stemcell`.

- `runs`
    - Outputs for my updated pipelines. There are currently two example runs of each which you can use as a reference for how to start a run yourself. I recommend creating a separate subdirectory within `runs` so that everything is self-contained.
- `shannc/output`
    - Outputs from my old whole-exome and RNA-seq pipelines.
- `shannc/reference`
    - Reference data used for pipeline runs and other misc. analyses. See "" for more details on its contents
- `cache`
    - Various directories containing tools/data that can also be accessed by **stemcelluser**. Of particular note are `cache/pixi_cache` and `cache/pixi`, containing tools installed by `pixi`, as well as `cache/singularity`, which contains `apptainer` images downloaded by `nf-core` pipelines.
- `envs`
    - Conda environments that are shared with **stemcelluser**
- Raw data directories
    - Includes `CCA`, `HCC`, `Single_cell_ATACseq_HN00190261_mod`, `CRC`, `PDAC`, `shannc/CCA`, `shannc/CRC`,

# Cohort data

- All scRNA data acquired with 10x genomics, sequencer is either NovaSeq or HiSeq
- **Naming conventions**
  - Samples suffixed with "-2" or "_2" are post-treatment samples
  - Samples suffixed with "C_1" are TODO: don't know

## CRC (Colorectal cancer) COAD-READ

### Exome

- Sequencing platform: NovaSeq 6000
- Capture kit: SureSelect Human All Exon V6

#### Sample collection

> "Colorectal cancer tissues were obtained from primary rectal cancer patients during Endoscopic procedure. The approval of collecting patient data and tissues in this study was approved by the institutional review board of the Faculty of Medicine of Chulalongkorn University, and informed consent was provided from all patients. IRB No. 021/62.
>
> For organoid establishment and culture, cancer and normal adjacent tissue biopsies were cut into 1x1 mm pieces and washed 5 times with AdDF+++ (AdvancedDMEM/F12 (Gibco, Thermo scientific) supplemented with 1x anti-anti (Gibco, Thermo scientific), 1X Glutamax (Gibco, Thermo scientific) and 10mM HEPES (Gibco, Thermo scientific)). Tissues were incubated with DispaseII (Gibco, Thermo scientific) and CollagenaseD (Roche, Sigma Aldrich) for 1 hour at 37°C then vortex at high speed for 5 secs, 3 times. Small clump cells in suspension were collected by centrifugation and washed 5 times with AdDF+++. Cell pellet was resuspended in 70% Matrigel (Corning) and dropped on pre-warmed 24 well culture plate. After matrigel solidification, 500 ul of Colorectal organoid culture media (AdvancedDMEM/F12 containing 10% R-Spondin condition media, 10% Wnt3a condition media, 1 mM N-Acetylcysteine, 10 mM Nicotinamide, 1x B27 supplement, 1x N2 supplement, 100 ng/ml Noggin, 1uM Gastrin-I, 50 ng/ml EGF, 50 uM A83-01, 1uM SB202190) was added. Organoids were cultured at 37°C 5% CO2. Media was changed every 4 days and passaged every 1-2 weeks mechanically dissociated using P1000 pipette tip."

### RNA-Seq

- Sequencing platform: Illumina HiSeq
  - **Adapter sequences**
    - P7 adapter（read1）：AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
    - P5 adapter（read2）：AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT
- Isolated poly(A) mRNA with magnetic isolation module (rRNA removal kit)
- Capture kit:
- Sequencing protocol

  > Total RNA of each sample was extracted using TRIzol Reagent (Invitrogen)/RNeasy Mini Kit (Qiagen)/other kits. Total RNA of each sample was quantified and qualified by Agilent 2100 Bioanalyzer (Agilent Technologies, Palo Alto, CA, USA), NanoDrop (Thermo Fisher Scientific Inc.) and 1% agrose gel. 1 μg total RNA with RIN value above 6.5 was used for following library preparation. Next generation sequencing library preparations were constructed according to the manufacturer’s protocol. The poly(A) mRNA isolation was performed using Poly(A) mRNA Magnetic Isolation Module or rRNA removal Kit. The mRNA fragmentation and priming was performed using First Strand Synthesis Reaction Buffer and Random Primers. First strand cDNA was synthesized using ProtoScript II Reverse Transcriptase and the second-strand cDNA was synthesized using Second Strand Synthesis Enzyme Mix. The purified double-stranded cDNA by beads was then treated with End Prep Enzyme Mix to repair both ends and add a dA-tailing in one reaction, followed by a T-A ligation to add adapters to both ends. Size selection of Adapter-ligated DNA was then performed using beads, and fragments of ~420 bp (with the approximate insert size of 300 bp) were recovered. Each sample was then amplified by PCR for 13 cycles using P5 and P7 primers, with both primers carrying sequences which can anneal with flow cell to perform bridge PCR and P7 primer carrying a six-base index allowing for multiplexing. The PCR products were cleaned up using beads, validated using an Qsep100 (Bioptic，Taiwan， China), and quantified by Qubit3.0 Fluorometer (Invitrogen, Carlsbad, CA, USA).
  >
  > Then libraries with different indices were multiplexed and loaded on an Illumina HiSeq instrument according to manufacturer’s instructions (Illumina, San Diego, CA, USA). Sequencing was carried out using a 2x150bp paired-end (PE) configuration; image analysis and base calling were conducted by the HiSeq Control Software (HCS) + OLB + GAPipeline-1.6 (Illumina) on the HiSeq instrument.
  >
  > The sequences were processed and analyzed by GENEWIZ.

- **Misc:**
  - Files containing N-W-GF are normal with growth factor
  - Files with the -2 suffix are post-treatment

## PDAC (Pancreatic ductal adenocarcinoma)  PAAD

### Exome

- Sequencing platform:
- Capture kit: SureSelect Human All Exon V6

## PDAC PHCase

- Sequencing platform: [DNBSEQ-G400](https://en.mgi-tech.com/products/instruments_info/2/)
- Capture kit: [MGIEasy Exome Capture V5](https://en.mgi-tech.com/products/reagents_info/10/) (made for hg19)
  - 2025-03-03: The file "MGI_Exome_Capture_V5.bed" in the link above is the **target regions** according to this [UCSC](https://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_group=map&hgta_track=exomeProbesets&hgta_table=xGen_Research_Probes_V2&hgta_doSchema=describe+table+schema) document. A bed file for the probe regions doesn't seem to be available

## HCC (Hepatocellular carcinoma) LHC
 [Link](https://drive.google.com/drive/folders/1-7pRRFO_zJWeztu1Yl_bp5_pKFYWbDOh)

### RNASeq

- Library: TruSeq stranded mRNA (see [TruSeq Stranded mRNA Reference Guide (Illumina)](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-stranded-mrna-workflow/truseq-stranded-mrna-workflow-reference-1000000040498-00.pdf))
  - Captures poly-A containing mRNA with poly-T oligos attached to magnetic beads
  - Strand specificity with dUTP marking method, reverse-forward orientation
    - R1 maps to antisense strand, R2 to sense strand i.e. R1 has the same sequence as the antisense strand
- HTS: NovaSeq6000 150bp PE
- **Misc:**
  - Samples 9 and above (as well as sample 1) were cultured in hepatocyte media

### Exome

- Capture kit: SureSelect Human All Exon V6
- Sequencing platform: NovaSeq 6000

## CCA (Cholangiocarcinoma) CHOL

### RNASeq

TODO: check the library prep

- Library: TruSeq stranded mRNA (see [TruSeq Stranded mRNA Reference Guide (Illumina)](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/samplepreps_truseq/truseq-stranded-mrna-workflow/truseq-stranded-mrna-workflow-reference-1000000040498-00.pdf))
  - Captures poly-A containing mRNA with poly-T oligos attached to magnetic beads
  - Strand specificity with dUTP marking method, reverse-forward orientation
    - R1 maps to antisense strand, R2 to sense strand i.e. R1 has the same sequence as the antisense strand
- HTS: NovaSeq6000 150bp PE
- **Misc:**
  - Files with "LIN28B" are from normal samples with LIN28 overexpression

# Whole-Exome Sequencing (WES) pipeline development history
The "old" output in `shannc/output` comes from previous versions of my WES and RNA-seq pipelines, written in Nextflow as untyped workflows (valid for version < 26.04).

For future runs, I recommend starting an initial run with nf-core's `sarek` pipeline and following up with `sarek_plus` to process the data with additional tools, cross-reference called variants with clinical data, and to generate a PDF report for each patient.

My original WES pipeline didn't ingest `sarek`'s data because, at the time, `sarek` supported only a few variant callers, had no tumor-only mode, and no support for a consensus calling strategy. Since then, all these features have been implemented. When it came time for me to migrate my pipelines to the new, statically-typed versions of Nextflow, I decided it would be best to build on top of `sarek` to offload some of the maintenance and support to a larger development team.

The old outputs are still valid and can be used for downstream analyses/interpretation if you don't need any of the `sarek_plus` or newer `sarek` features. If you would like to re-analyze them, you can use the recalibrated alignment files (named `4-SAMPLE_NAME-recal.bam`) as a starting point to save time. They were generated the same way as `sarek`, following GATK best practices.
