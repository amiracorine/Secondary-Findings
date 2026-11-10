# ancestry_tables.py
#
# Reads gnomad_results.csv (from gnomad_lookup.py) and builds the step 4 tables
# comparing the three ancestry groups for P/LP, VUS, and B/LB variants.
#
# Run:  python3 ancestry_tables.py
#
# Output:
#   group_overview.csv            how many variants per group were found in gnomAD
#   ancestry_tables_by_group.csv  one row per Group x Ancestry with the main numbers
#   plp_by_gene_ancestry.csv      P/LP burden per ACMG gene and ancestry

import pandas as pd

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

INPUT = "gnomad_results.csv"

POPS = {
    "afr": "African/African American",
    "amr": "Admixed American",
    "nfe": "European (non-Finnish)",
}

GROUPS = ["P/LP", "VUS", "B/LB"]


def main():
    df = pd.read_csv(INPUT, dtype=str, keep_default_na=False)

    # in_gnomad is saved as the text True or False
    df["in_gnomad"] = df["in_gnomad"] == "True"

    # Low_penetrance is True for variants whose ClinVar label mentions low penetrance
    if "Low_penetrance" in df.columns:
        df["Low_penetrance"] = df["Low_penetrance"] == "True"
    else:
        df["Low_penetrance"] = False

    # Turn the count and frequency columns into numbers (blank becomes NaN)
    for pop in POPS:
        for kind in ("ac", "an", "af"):
            col = f"{pop}_{kind}"
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # -----------------------------------------------------------
    # Table 1: how many variants in each group were found in gnomAD
    # -----------------------------------------------------------
    overview_rows = []
    for g in GROUPS:
        sub = df[df["Group"] == g]
        found = int(sub["in_gnomad"].sum())
        overview_rows.append({
            "Group": g,
            "variants": len(sub),
            "found_in_gnomad": found,
            "not_in_gnomad": len(sub) - found,
            "pct_found": round(100 * found / len(sub), 1) if len(sub) else 0,
        })
    overview = pd.DataFrame(overview_rows)
    overview.to_csv("group_overview.csv", index=False)

    print("TABLE 1: variants found in gnomAD, by group")
    print(overview.to_string(index=False))

    # -----------------------------------------------------------
    # Table 2: each Group x Ancestry
    # -----------------------------------------------------------
    rows = []
    for g in GROUPS:
        sub = df[df["Group"] == g]
        for pop, label in POPS.items():
            ac = sub[f"{pop}_ac"]
            af = sub[f"{pop}_af"]

            seen = ac > 0   # at least one person in this ancestry carries it
            n = len(sub)
            total_af = af.sum()  # blanks count as 0

            rows.append({
                "Group": g,
                "Ancestry": label,
                "variants_in_input": n,
                "variants_seen": int(seen.sum()),
                "pct_seen": round(100 * seen.sum() / n, 2) if n else 0,
                "sum_of_af": total_af,
                # Each person has 2 copies of each gene, so the expected number of
                # these variant alleles per person is 2 x the sum of the frequencies.
                "expected_alleles_per_person": 2 * total_af,
                "expected_alleles_excluding_low_penetrance": 2 * af[~sub["Low_penetrance"]].sum(),
                "mean_af_of_seen": af[seen].mean(),
                "median_af_of_seen": af[seen].median(),
            })

    long_tbl = pd.DataFrame(rows)
    long_tbl.to_csv("ancestry_tables_by_group.csv", index=False)

    def show(title, column, fmt):
        wide = long_tbl.pivot(index="Group", columns="Ancestry", values=column)
        wide = wide.reindex(GROUPS)
        print()
        print(title)
        print(wide.to_string(float_format=lambda x: format(x, fmt)))

    show("TABLE 2a: variants seen in each ancestry (at least 1 carrier)", "variants_seen", ".0f")
    show("TABLE 2b: percent of the group's variants seen in each ancestry", "pct_seen", ".2f")
    show("TABLE 2c: expected variant alleles per person (burden)", "expected_alleles_per_person", ".4g")
    show("TABLE 2d: same burden, leaving out low-penetrance variants", "expected_alleles_excluding_low_penetrance", ".4g")

    # -----------------------------------------------------------
    # Table 3: P/LP burden per ACMG gene
    # -----------------------------------------------------------
    plp = df[df["Group"] == "P/LP"].copy()
    if "ACMG_Gene" in plp.columns:
        plp["ACMG_Gene"] = plp["ACMG_Gene"].str.split(";")
        plp = plp.explode("ACMG_Gene")

        gene_tbl = plp.groupby("ACMG_Gene").agg(
            plp_variants=("gnomad_variant_id", "count"),
            afr_sum=("afr_af", "sum"),
            amr_sum=("amr_af", "sum"),
            nfe_sum=("nfe_af", "sum"),
        )
        for pop in POPS:
            gene_tbl[f"{pop}_expected_alleles_per_person"] = 2 * gene_tbl[f"{pop}_sum"]
        gene_tbl = gene_tbl.drop(columns=["afr_sum", "amr_sum", "nfe_sum"])
        gene_tbl = gene_tbl.sort_values("plp_variants", ascending=False)
        gene_tbl.to_csv("plp_by_gene_ancestry.csv")
        print()
        print("Saved plp_by_gene_ancestry.csv (P/LP burden for each ACMG gene)")

    print()
    print("Saved group_overview.csv and ancestry_tables_by_group.csv")
    print()
    print("NOTE: all P/LP variants are in the input, but VUS and B/LB are a random")
    print("sample. Compare ancestries WITHIN a group. Do not compare the VUS or B/LB")
    print("totals to the P/LP totals.")


if __name__ == "__main__":
    main()
