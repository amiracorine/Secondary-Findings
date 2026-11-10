# categorize_variants.py
#
# Reads acmg_2star_variants.csv and:
#   1. adds a Category column (Pathogenic, Likely pathogenic, VUS, Likely benign, Benign)
#   2. adds a Group column (P/LP, VUS, B/LB) so you can compare big groups
#   3. drops classifications that do not fit those categories
#   4. writes the full categorized file, plus one file per Group (P/LP, VUS, B/LB)
#   5. writes a smaller file for the gnomAD lookup (all P/LP, a random sample of VUS and B/LB)
#
# Run:  python3 categorize_variants.py

import pandas as pd

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

INPUT = "acmg_2star_variants.csv"
FULL_OUT = "acmg_2star_categorized.csv"
LOOKUP_OUT = "gnomad_input.csv"

# ClinVar label -> Category. Any label not listed here gets dropped
# (for example "Pathogenic; drug response" or "Uncertain significance/Uncertain risk allele").
CATEGORY = {
    "Pathogenic": "Pathogenic",
    "Likely pathogenic": "Likely pathogenic",
    "Pathogenic/Likely pathogenic": "Pathogenic/Likely pathogenic",
    "Uncertain significance": "VUS",
    "Likely benign": "Likely benign",
    "Benign": "Benign",
    "Benign/Likely benign": "Benign/Likely benign",
    # Mixes Pathogenic with low penetrance (for example HFE C282Y). It is kept in
    # P/LP and flagged in the Low_penetrance column so burden can be shown with and without it.
    "Pathogenic/Pathogenic, low penetrance|risk factor": "Pathogenic",
}

# Category -> broader Group
GROUP = {
    "Pathogenic": "P/LP",
    "Likely pathogenic": "P/LP",
    "Pathogenic/Likely pathogenic": "P/LP",
    "VUS": "VUS",
    "Likely benign": "B/LB",
    "Benign": "B/LB",
    "Benign/Likely benign": "B/LB",
}

# How many variants per Group go into the gnomAD lookup file.
# None means keep all of them. Numbers mean a random sample of that size.
MAX_PER_GROUP = {
    "P/LP": None,
    "VUS": 2000,
    "B/LB": 2000,
}

# The lookup does about 10 variants per 7 seconds
SECONDS_PER_BATCH_OF_10 = 7


def main():
    df = pd.read_csv(INPUT, dtype=str, keep_default_na=False)
    print(f"Variants in {INPUT}: {len(df):,}")

    # Add Category, then drop anything that did not match
    df["Category"] = df["ClinicalSignificance"].map(CATEGORY)
    dropped = df["Category"].isna().sum()
    df = df[df["Category"].notna()].copy()

    # Add Group
    df["Group"] = df["Category"].map(GROUP)

    # True for variants whose ClinVar label mentions low penetrance
    df["Low_penetrance"] = df["ClinicalSignificance"].str.contains("low penetrance", na=False)

    print(f"Dropped (labels that do not fit the categories): {dropped:,}")
    print(f"Kept: {len(df):,}")
    print()
    print("By Category:")
    print(df["Category"].value_counts().to_string())
    print()
    print("By Group:")
    print(df["Group"].value_counts().to_string())

    df.to_csv(FULL_OUT, index=False)
    print(f"\nSaved {FULL_OUT}")

    # One file per Group: acmg_PLP.csv, acmg_VUS.csv, acmg_BLB.csv
    for group in ["P/LP", "VUS", "B/LB"]:
        group_file = "acmg_" + group.replace("/", "") + ".csv"
        sub = df[df["Group"] == group]
        sub.to_csv(group_file, index=False)
        print(f"Saved {group_file} ({len(sub):,} variants)")

    # Build the smaller file for gnomAD
    parts = []
    for group, cap in MAX_PER_GROUP.items():
        sub = df[df["Group"] == group]
        if cap is not None and len(sub) > cap:
            sub = sub.sample(cap, random_state=1)
        parts.append(sub)

    lookup = pd.concat(parts)
    lookup.to_csv(LOOKUP_OUT, index=False)

    hours = len(lookup) / 10 * SECONDS_PER_BATCH_OF_10 / 3600
    print(f"Saved {LOOKUP_OUT} with {len(lookup):,} variants")
    print(f"Estimated gnomAD lookup time: about {hours:.1f} hours")


if __name__ == "__main__":
    main()
