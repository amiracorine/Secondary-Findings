# step1_acmg_genes.py
#
# Reads the raw ClinVar file (variant_summary.txt) and keeps only variants
# in the ACMG genes. GRCh38 rows only, so each variant appears once.
#
# Run:  python3 step1_acmg_genes.py
# Output: acmg_variants.csv

import csv

INPUT_FILE = "variant_summary.txt"
OUTPUT_FILE = "acmg_variants.csv"

# The ACMG SF v3.3 gene list (84 genes) is read from this file, one gene per line.
# If your file has a different name, change it here (check with ls).
GENE_FILE = "acmg_sf_v3.3_genes.txt"

with open(GENE_FILE, "r", encoding="utf-8") as gf:
    ACMG_GENES = {line.strip() for line in gf if line.strip()}

# Stops the script right away if the gene file does not have exactly 84 genes
assert len(ACMG_GENES) == 84, f"Gene file has {len(ACMG_GENES)} genes, expected 84"


def main():
    scanned = 0
    count_grch38 = 0
    kept = []

    print("Scanning ClinVar file for ACMG genes...")

    with open(INPUT_FILE, "r", encoding="utf-8") as f:
        # QUOTE_NONE stops stray quote marks in the data from confusing the reader
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader)

        assembly_i = header.index("Assembly")
        gene_i = header.index("GeneSymbol")

        for row in reader:
            scanned += 1

            # Skip broken or short lines
            if len(row) < len(header):
                continue

            # GRCh38 only (drops the duplicate GRCh37 copy of each variant)
            if row[assembly_i] != "GRCh38":
                continue
            count_grch38 += 1

            # ACMG genes. GeneSymbol can hold several genes separated by ";"
            # so we check each one.
            genes_in_row = set(row[gene_i].split(";"))
            if not genes_in_row & ACMG_GENES:
                continue

            kept.append(row)

    print(f"Rows scanned:         {scanned}")
    print(f"GRCh38 rows:          {count_grch38}")
    print(f"In ACMG genes:        {len(kept)}")

    with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as out_f:
        writer = csv.writer(out_f)
        writer.writerow(header)
        writer.writerows(kept)

    print(f"Saved {len(kept)} variants to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
