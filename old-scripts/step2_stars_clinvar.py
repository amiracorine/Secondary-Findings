# step2_stars_clinvar.py
#
# Reads acmg_variants.csv (made by step 1) and keeps only variants with
# 2+ star review status that gnomAD can look up.
#
# Run:  python3 step2_stars_clinvar.py
# Output: acmg_2star_variants.csv

import pandas as pd

INPUT_FILE = "acmg_variants.csv"
OUTPUT_FILE = "acmg_2star_variants.csv"

# ClinVar review statuses worth 2 stars or more
TWO_PLUS_STAR = {
    "criteria provided, multiple submitters, no conflicts",  # 2 stars
    "reviewed by expert panel",                              # 3 stars
    "practice guideline",                                    # 4 stars
}

df = pd.read_csv(INPUT_FILE, dtype=str, keep_default_na=False)
print("Variants in ACMG genes:      ", len(df))

# Keep only 2+ star review status
df = df[df["ReviewStatus"].isin(TWO_PLUS_STAR)]
print("With 2+ star review:         ", len(df))

# Drop rows with no position or ref/alt bases, since gnomAD cannot look those up
bad = ["", "na", "-1", "-"]
df = df[~df[["PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF"]].isin(bad).any(axis=1)]
print("With usable VCF alleles:     ", len(df))

df.to_csv(OUTPUT_FILE, index=False)
print("Saved to", OUTPUT_FILE)
