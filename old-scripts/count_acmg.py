# count_acmg_variants.py
#
# Reads the raw ClinVar file (variant_summary.txt) and counts:
#   - all variants in ClinVar
#   - variants in the ACMG genes
#   - variants with 2+ star review status (overall, and within ACMG genes)
#
# Only GRCh38 rows are counted, so each variant is counted once.
#
# Run:  python3 count_acmg_variants.py
# Output: variant_counts_summary.csv and variant_counts_by_gene.csv

import csv
from collections import Counter

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

INPUT_FILE = "variant_summary.txt"
SUMMARY_OUT = "variant_counts_summary.csv"
BY_GENE_OUT = "variant_counts_by_gene.csv"

# ACMG SF v3.2 gene list (81 genes)
ACMG_GENES = {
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

# ClinVar review statuses worth 2 stars or more
TWO_PLUS_STAR = {
    "criteria provided, multiple submitters, no conflicts",  # 2 stars
    "reviewed by expert panel",                              # 3 stars
    "practice guideline",                                    # 4 stars
}


def pct(part, whole):
    if whole == 0:
        return "0.0%"
    return f"{100 * part / whole:.1f}%"


def main():
    total = 0            # every GRCh38 variant in ClinVar
    total_2star = 0      # ...with 2+ stars
    acmg = 0             # variants in ACMG genes
    acmg_2star = 0       # ...in ACMG genes with 2+ stars

    gene_total = Counter()
    gene_2star = Counter()

    print("Scanning ClinVar file (this takes a minute or two)...")

    with open(INPUT_FILE, "r", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader)

        idx = {name: i for i, name in enumerate(header)}
        assembly_i = idx["Assembly"]
        gene_i = idx["GeneSymbol"]
        review_i = idx["ReviewStatus"]

        for row in reader:
            if len(row) < len(header):
                continue

            # GRCh38 only, so each variant is counted once
            if row[assembly_i] != "GRCh38":
                continue

            total += 1
            is_2star = row[review_i] in TWO_PLUS_STAR
            if is_2star:
                total_2star += 1

            # GeneSymbol can list several genes separated by ";"
            matched = set(row[gene_i].split(";")) & ACMG_GENES
            if not matched:
                continue

            acmg += 1
            if is_2star:
                acmg_2star += 1

            for gene in matched:
                gene_total[gene] += 1
                if is_2star:
                    gene_2star[gene] += 1

    # -----------------------------------------------------------
    # Summary table
    # -----------------------------------------------------------
    summary = [
        ("All variants in ClinVar (GRCh38)", total, "100.0%"),
        ("All ClinVar variants with 2+ star review", total_2star, pct(total_2star, total)),
        ("Variants in ACMG genes", acmg, pct(acmg, total)),
        ("Variants in ACMG genes with 2+ star review", acmg_2star, pct(acmg_2star, acmg)),
    ]

    print()
    print(f"{'Category':<48}{'Count':>12}{'Percent':>10}")
    print("-" * 70)
    for label, count, percent in summary:
        print(f"{label:<48}{count:>12,}{percent:>10}")
    print()
    print("Percent column: first three rows are out of all ClinVar variants,")
    print("last row is out of the variants in ACMG genes.")

    with open(SUMMARY_OUT, "w", newline="", encoding="utf-8") as out_f:
        writer = csv.writer(out_f)
        writer.writerow(["Category", "Count", "Percent"])
        writer.writerows(summary)

    # -----------------------------------------------------------
    # Per-gene table
    # -----------------------------------------------------------
    gene_rows = []
    for gene in sorted(ACMG_GENES):
        t = gene_total[gene]
        s = gene_2star[gene]
        gene_rows.append((gene, t, s, pct(s, t)))

    # Biggest genes first
    gene_rows.sort(key=lambda r: r[1], reverse=True)

    with open(BY_GENE_OUT, "w", newline="", encoding="utf-8") as out_f:
        writer = csv.writer(out_f)
        writer.writerow(["Gene", "Total variants", "Variants with 2+ star review", "Percent 2+ star"])
        writer.writerows(gene_rows)

    print(f"Saved {SUMMARY_OUT} and {BY_GENE_OUT}")


if __name__ == "__main__":
    main()
