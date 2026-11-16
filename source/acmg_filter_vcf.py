# acmg_filter_vcf.py
#
# Reads the ClinVar GRCh38 VCF (clinvar.vcf.gz, no need to unzip it) and writes
# two files that contain ONLY the 84 ACMG genes:
#
#   acmg_variants.csv        all ACMG-gene variants, any review level
#   acmg_2star_variants.csv  the same, but only 2+ star review status
#
# The columns are named the same way as in the earlier pipeline, so
# categorize_variants.py and gnomad_lookup.py work on these files unchanged.
#
# Run:  python3 acmg_filter_vcf.py

import csv
import gzip

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

VCF_FILE = "clinvar.vcf.gz"
ALL_OUT = "acmg_variants.csv"
STAR_OUT = "acmg_2star_variants.csv"

# The ACMG SF v3.3 gene list (84 genes) is read from this file, one gene per line.
# If your file has a different name, change it here (check with ls).
GENE_FILE = "acmg_sf_v3.3_genes.txt"

with open(GENE_FILE, "r", encoding="utf-8") as gf:
    ACMG_GENES = {line.strip() for line in gf if line.strip()}

# Stops the script right away if the gene file does not have exactly 84 genes
assert len(ACMG_GENES) == 84, f"Gene file has {len(ACMG_GENES)} genes, expected 84"

# ClinVar review statuses worth 2 stars or more.
# (The VCF writes these with underscores, and we convert them to spaces below.)
TWO_PLUS_STAR = {
    "criteria provided, multiple submitters, no conflicts",  # 2 stars
    "reviewed by expert panel",                              # 3 stars
    "practice guideline",                                    # 4 stars
}

OUT_COLUMNS = [
    "VariationID", "AlleleID", "Type", "Name", "GeneSymbol",
    "ClinicalSignificance", "ReviewStatus", "PhenotypeList", "MolecularConsequence",
    "RS# (dbSNP)", "Assembly", "Chromosome", "PositionVCF",
    "ReferenceAlleleVCF", "AlternateAlleleVCF", "ACMG_Gene",
]


def parse_info(info_text):
    # The INFO column looks like KEY=value;KEY=value;...  Turn it into a dictionary.
    info = {}
    for item in info_text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            info[key] = value
    return info


def clean(text):
    # The VCF uses underscores where the summary file uses spaces
    return text.replace("_", " ")


def main():
    scanned = 0
    count_acmg = 0
    count_star = 0
    genes_seen = set()

    print("Scanning ClinVar VCF (takes a minute or two)...")

    with gzip.open(VCF_FILE, "rt", encoding="utf-8") as f, \
         open(ALL_OUT, "w", newline="", encoding="utf-8") as all_f, \
         open(STAR_OUT, "w", newline="", encoding="utf-8") as star_f:

        all_writer = csv.writer(all_f)
        star_writer = csv.writer(star_f)
        all_writer.writerow(OUT_COLUMNS)
        star_writer.writerow(OUT_COLUMNS)

        for line in f:
            # Skip the header lines (they start with #)
            if line.startswith("#"):
                continue
            scanned += 1

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, variation_id, ref, alt, _, _, info_text = parts[:8]

            # Quick skip: no gene listed
            if "GENEINFO=" not in info_text:
                continue
            info = parse_info(info_text)

            # GENEINFO looks like BRCA1:672|NBR2:10230 (gene:ID, separated by |)
            genes = [g.split(":")[0] for g in info.get("GENEINFO", "").split("|")]
            matched = sorted(set(genes) & ACMG_GENES)
            if not matched:
                continue
            count_acmg += 1
            genes_seen.update(matched)

            review = clean(info.get("CLNREVSTAT", ""))

            row = [
                variation_id,                              # VariationID
                info.get("ALLELEID", ""),                  # AlleleID
                info.get("CLNVC", ""),                     # Type
                info.get("CLNHGVS", ""),                   # Name (genomic HGVS, no c. name in the VCF)
                ";".join(genes),                           # GeneSymbol
                clean(info.get("CLNSIG", "")),             # ClinicalSignificance
                review,                                    # ReviewStatus
                clean(info.get("CLNDN", "")),              # PhenotypeList
                info.get("MC", ""),                        # MolecularConsequence
                info.get("RS", "-1").split("|")[0],        # RS# (dbSNP), -1 if none
                "GRCh38",                                  # Assembly
                chrom,                                     # Chromosome
                pos,                                       # PositionVCF
                ref,                                       # ReferenceAlleleVCF
                alt,                                       # AlternateAlleleVCF
                ";".join(matched),                         # ACMG_Gene
            ]
            all_writer.writerow(row)

            # 2+ star version. Skip rows with odd ALT values that gnomAD cannot look up.
            if review in TWO_PLUS_STAR:
                odd_alt = alt in (".", "") or alt.startswith("<") or "," in alt
                if not odd_alt:
                    count_star += 1
                    star_writer.writerow(row)

    print()
    print(f"VCF rows scanned:                  {scanned:,}")
    print(f"Variants in the 84 ACMG genes:     {count_acmg:,}   -> {ALL_OUT}")
    print(f"  ...with 2+ star review:          {count_star:,}   -> {STAR_OUT}")
    print()
    print(f"Distinct ACMG genes found:         {len(genes_seen)} of 84")

    missing = sorted(ACMG_GENES - genes_seen)
    if missing:
        print("ACMG genes with no variants found: " + ", ".join(missing))


if __name__ == "__main__":
    main()
