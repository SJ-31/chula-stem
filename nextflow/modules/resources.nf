nextflow.enable.types = true

process GET_CLINGEN_DOSAGE_SENSITIVITY {
    // Last updated [2026-11-25 Wed]
    
    output:
    file(out)

    script:
    date = java.time.LocalDate.now()
    out = "ClinGen_Dosage_Sensitivity_${date}.csv"
    url = "https://search.clinicalgenome.org/kb/gene-dosage/downloadall"
    """
    wget -O ${out} '${url}' --no-check-certificate
    """
    
}

process GET_CLINGEN_GENE_DISEASE_VALIDITY {
    // Last updated [2026-11-25 Wed]
    output:
    file(out)

    script:
    date = java.time.LocalDate.now()
    out = "ClinGen_Gene_Disease_Summary_${date}.csv"
    url = "https://search.clinicalgenome.org/kb/gene-validity/download"
    """
    wget -O ${out} '${url}' --no-check-certificate
    """    
    
}

// process GET_CNV_REFERENCE {
    
// }
