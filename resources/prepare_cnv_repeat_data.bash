#!/usr/bin/env bash

# Script for aggregating the repeat and CNV data for cross-referencing purposes
# Format: a tsv file of chr, start, stop, gene_name, source, type, accession
# Accessions are from dbVar

get_from_somatic_sv() {
	awk 'BEGIN { FS = "\t"; OFS="\t" }
  {
    gene = gensub(/.*affected:(.*), Position.*/, "\\1", "g", $13)
    source = "dbVar:"$14
    print $1,$2,$3,gene,source,$11,$4
  }' "$1"
}

get_header() {
	echo -e "chr\tstart\tend\tgenes\tsource\ttype\taccession" >"${1}"
}

svdir="$(yq ".dir.ref" meta.yaml)/variants/structural"
dbvar_clinical="${svdir}/nstd102_clinical_sv.csv"
somatic_sv="${svdir}/somatic_sv.bed"
final_msi="${svdir}/aggregated_msi.tsv"
final_cnv="${svdir}/aggregated_cnv.tsv"

clinvar_link="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"

# Repetitive elements data
clinvar_vcf="${svdir}/clinvar.vcf.gz"
clinvar_msi="${svdir}/clinvar_microsatellites_somatic.vcf.gz" #
dbvar_msi="${svdir}/dbvar_repetitive.bed"

if [[ ! -e "${clinvar_vcf}" ]]; then
	wget -O "${clinvar_vcf}" "${clinvar_link}"
fi

if [[ ! -e "${clinvar_msi}" ]]; then
	bcftools filter -i "INFO/CLNVC = 'Microsatellite'" "${clinvar_vcf}" -O z >"${clinvar_msi}"
fi

get_header "$final_msi"
if [[ ! -e "${dbvar_msi}" ]]; then
	awk 'BEGIN {FS = "\t"; OFS="\t"}
      { if ($10 == "Curated" && $11 == "tandem duplication")
      { print } }' "${somatic_sv}" >"${dbvar_msi}"
fi
bcftools query -f "%CHROM\t%POS\tNA\t%INFO/GENEINFO\tClinVar\t%CLNVCSO\t%DBVARID" "${clinvar_msi}" |
	awk 'BEGIN { FS="\t"; OFS="\t" }
{ $4 = gensub(/\|/, ",", "g", $4)
  $3 = $2 + 10
 print }' >>"$final_msi"
# Adding 10 based on the Sequence ontology's definition of microsatellites
get_from_somatic_sv "${dbvar_msi}" >>"$final_msi"

# CNV data
gnomad_cnv="${svdir}/gnomad.v4.1.cnv.non_neuro.vcf.gz"
dbvar_cnvs="${svdir}/dbvar_cnvs_somatic.bed"
dbvar_clinical_cnvs="${svdir}/dbvar_clinical_cnvs.csv" # Don't actually need this
# because somatic.bed already contains nstd102 data
if [[ ! -e "${dbvar_cnvs}" ]]; then
	awk 'BEGIN {FS = "\t"; OFS="\t"}
        $11 ~ /copy number/ { print }' "${somatic_sv}" >"${dbvar_cnvs}"
fi
if [[ ! -e "${dbvar_clinical_cnvs}" ]]; then
	awk 'BEGIN {FS = ","; OFS="\t"}
          { if ($4 ~ /copy number/)
            { print $0 } }' "${dbvar_clinical}" >"${dbvar_clinical_cnvs}"
fi
get_header "${svdir}/tmp.tsv"
bcftools query -f "%CHROM\t%POS\t%INFO/END\t%INFO/Genes\tgnomADv4.1\t%INFO/SVTYPE\tNA" "${gnomad_cnv}" >>"${svdir}/tmp.tsv"
get_from_somatic_sv "${dbvar_cnvs}" >>"${svdir}/tmp.tsv"
awk 'BEGIN { FS="\t"; OFS="\t" }
{
    if ($6 ~ /loss/) $6 = "DEL"
    else if ($6 ~ /gain/) $6 = "DUP"
    print
 }' "${svdir}/tmp.tsv" >"${final_cnv}"
rm "${svdir}/tmp.tsv"
