nextflow.enable.types = true

process GET_CLINGEN_DOSAGE_SENSITIVITY {
    // Last updated [2026-11-25 Wed]
    
    output:
    file(out)

    script:
    out = "ClinGen_Dosage_Sensitivity.csv"
    url = "https://search.clinicalgenome.org/kb/gene-dosage/downloadall"
    """
    wget -O ${out} '${url}' --no-check-certificate
    if [[ ! -s ${out} ]]; then
        echo "File is empty"
        exit 1
    fi
    """
    
}

process GET_COSMIC_SIGNATURES {
    // Last updated [2026-12-09 Wed]
    output:
    file(out)

    script:
    out = "cosmic_signatures_v3.6.csv"
    """
    cosmic_signatures.py -o ${out} -s ,
    """
}

process GET_CLINGEN_GENE_DISEASE_VALIDITY {
    // Last updated [2026-11-25 Wed]
    output:
    file(out)

    script:
    out = "ClinGen_Gene_Disease_Summary.csv"
    url = "https://search.clinicalgenome.org/kb/gene-validity/download"
    """
    wget -O ${out} '${url}' --no-check-certificate
    if [[ ! -s ${out} ]]; then
        echo "File is empty"
        exit 1
    fi
    """    
    
}

process GET_CLINVAR {
    output:
    file(out)

    script:
    out = "clinvar.vcf.gz"
    url = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
    """
    wget -O ${out} '${url}'
    if [[ ! -s ${out} ]]; then
        echo "File is empty"
        exit 1
    fi
    """    
}

process GET_GNOMAD_CNV {
    // Last updated [2026-11-25 Wed]
    output:
    file(out)
    
    script:
    out = "gnomad.v4.1.cnv.non_neuro.vcf.gz"
    url = "https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/exome_cnv/gnomad.v4.1.cnv.non_neuro.vcf.gz"
    """
    wget -O ${out} ${url}
    if [[ ! -s ${out} ]]; then
        echo "File is empty"
        exit 1
    fi
    """
}

process GET_DBVAR_SOMATIC_SV {
    output:
    file(out)

    script:
    out = "dbvar_somatic_sv.bed"
    url = "https://ftp.ncbi.nlm.nih.gov/pub/dbVar/sandbox/dbvarhub/hg38/somatic_sv.bed"
    """
    wget -O ${out} ${url}
    if [[ ! -s ${out} ]]; then
        echo "File is empty"
        exit 1
    fi
    """
}

process GET_CNV_REFERENCE {
    input:
    gnomad_cnv: Path
    dbvar_somatic_sv: Path

    output:
    file(final_file)

    script:
    final_file = "aggregated_cnv.tsv"
    """
    bcftools query -f "%CHROM\t%POS\t%INFO/END\t%INFO/Genes\tgnomADv4.1\t%INFO/SVTYPE\tNA" "${gnomad_cnv}" | \\
    xan -d "\t" -n rename chr,start,end,genes,source,type,accession > ${final_file}

    xan -d "\t" -n filter 'contains(col(10), /copy number/)' ${dbvar_somatic_sv} | \\
    xan -n transform 12 'replace(_, /.*affected:(.*), Position.*/, "\$1")' | \\
    xan -n transform 13 'fmt("dbVar:{}", _)' | \\
    xan -n select 0,1,2,12,13,10,3 | \\
    xan -n transform 5 'if(contains(_, /loss/), "DEL", "DUP")' | \\
    xan fmt --tabs >> ${final_file}
    """
}


process GET_MSI_REFERENCE {
    input:
    clinvar: Path
    dbvar_somatic_sv: Path

    output:
    file(final_file)
    
    script:
    clinvar_msi = "msi-${clinvar.name}"
    final_file = "aggregated_msi.tsv" 
    """
    bcftools filter -i "INFO/CLNVC = 'Microsatellite'" ${clinvar} -O z >"${clinvar_msi}"

    bcftools query -f "%CHROM\t%POS\t%INFO/GENEINFO\tClinVar\t%CLNVCSO\t%DBVARID" ${clinvar_msi} | \\
    xan -d "\t" --no-headers rename chr,start,genes,source,type,accession| \\
    xan map -d "\t" 'start + 10 as end' | \\
    xan transform genes 'replace(_, "|", ",")' | \\
    xan select chr,start,end,genes,source,type,accession | \\
    xan fmt --tabs > ${final_file}
    
    xan filter -d "\t" -n 'col(9) eq "Curated" && col(10) eq "tandem duplication"' ${dbvar_somatic_sv} | \\
    xan -n transform 12 'replace(_, /.*affected:(.*), Position.*/, "\$1")' | \\
    xan -n transform 13 'fmt("dbVar:{}", _)' | \\
    xan -n select 0,1,2,12,13,10,3 | \\
    xan fmt --tabs >> ${final_file}
    """
}

