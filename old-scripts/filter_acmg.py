
import gzip
import csv

# 1. YOUR 84 ACMG GENES (Add all 84 gene symbols here)
acmg_84_genes = {
    "ACTA2", "ACTC1", "ACVRL1", "APC", "APOB", "ATP7B", "BAG3", "BMPR1A",
    "BRCA1", "BRCA2", "BTD", "CACNA1S", "CALM1", "CALM2", "CALM3", "CASQ2",
    "COL3A1", "DES", "DSC2", "DSG2", "DSP", "ENG", "FBN1", "FLNC",
    "GAA", "GLA", "HFE", "HNF1A", "KCNH2", "KCNQ1", "LDLR", "LMNA",
    "MAX", "MEN1", "MLH1", "MSH2", "MSH6", "MUTYH", "MYBPC3", "MYH11",
    "MYH7", "MYL2", "MYL3", "NF2", "OTC", "PALB2", "PCSK9", "PKP2",
    "PMS2", "PRKAG2", "PTEN", "RB1", "RBM20", "RET", "RPE65", "RYR1",
    "RYR2", "SCN5A", "SDHAF2", "SDHB", "SDHC", "SDHD", "SMAD3", "SMAD4",
    "STK11", "TGFBR1", "TGFBR2", "TMEM127", "TMEM43", "TNNC1", "TNNI3", "TNNT2",
    "TP53", "TPM1", "TSC1", "TSC2", "TTN", "TTR", "TRDN", "VHL", "WT1",
} 

# 2. TARGET CLASSIFICATIONS TO KEEP
TARGET_SIGNIFICANCES = {
    "Pathogenic", 
    "Likely pathogenic", 
    "Pathogenic/Likely pathogenic", 
    "Uncertain significance", 
    "Benign", 
    "Likely benign"
}

# 3. 2+ STAR REVIEW STATUSES (Matches multiple submitters / expert panels)
TWO_PLUS_STAR_STATUSES = {
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline"
}

input_file = "variant_summary.txt"
output_file = "filtered_acmg_variants.csv"

matched_rows = []
print("Scanning ClinVar data for your ACMG genes...")

# Open the unzipped ClinVar summary file
with open(input_file, "r", encoding="utf-8") as f:
    header = f.readline()
    column_names = header.strip().split("\t")
    
    # Find column indexes
    gene_idx = column_names.index("GeneSymbol")
    clinsig_idx = column_names.index("ClinicalSignificance")
    review_idx = column_names.index("ReviewStatus")
    assembly_idx = column_names.index("Assembly")
	    
    # Read line by line to save computer memory
    for line in f:
        columns = line.strip().split("\t")
        if len(columns) <= max(gene_idx, clinsig_idx, review_idx, assembly_idx):
            continue
            
        gene = columns[gene_idx]
        if columns[assembly_idx] != "GRCh38":
            continue	
        clinsig = columns[clinsig_idx]
        review_status = columns[review_idx]
        
        # Check if gene is in your 84-gene list
        if gene not in acmg_84_genes:
            continue
            
        # Check if clinical significance matches what you want
        is_target_sig = any(sig.lower() in clinsig.lower() for sig in TARGET_SIGNIFICANCES)
        if not is_target_sig:
            continue
            
        # Apply 2+ star review filter strictly to Pathogenic/Likely Pathogenic variants
        if "pathogenic" in clinsig.lower():
            if review_status not in TWO_PLUS_STAR_STATUSES:
                continue
                
        matched_rows.append(columns)

print(f"Found {len(matched_rows)} matching variants.")

# Save the filtered results to your folder
with open(output_file, "w", newline="", encoding="utf-8") as out_f:
    writer = csv.writer(out_f)
    writer.writerow(column_names)
    writer.writerows(matched_rows)

print(f"Saved clean file to {output_file}")
