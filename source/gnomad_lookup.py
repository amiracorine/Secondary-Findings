# gnomad_lookup.py
#
# Reads gnomad_input.csv, looks up every variant in gnomAD v4, and saves the
# allele count (ac), allele number (an), and allele frequency (af) for each
# ancestry group.
#
# Progress is saved to gnomad_cache.csv after every batch. If the run stops
# (laptop sleeps, wifi drops, Ctrl+C), run the same command again and it
# picks up where it left off.
#
# Run:  python3 gnomad_lookup.py
# Tip:  caffeinate -i python3 gnomad_lookup.py   (keeps your Mac awake)
#
# Output:
#   gnomad_results.csv        your variants plus all the gnomAD columns
#   gnomad_results_slim.csv   just the columns you care about

import csv
import os
import time
import requests
import pandas as pd

# ---------------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------------

INPUT_CSV = "acmg_2star_categorized.csv"
CACHE_CSV = "gnomad_cache.csv"
OUTPUT_CSV = "gnomad_results.csv"
SLIM_CSV = "gnomad_results_slim.csv"

GNOMAD_API = "https://gnomad.broadinstitute.org/api"
DATASET = "gnomad_r4"

# The five ancestry groups we keep: the non-founder groups with at least
# 20,000 people in gnomAD v4.
POPULATIONS = {
    "afr": "African/African American",
    "amr": "Admixed American",
    "eas": "East Asian",
    "nfe": "European (non-Finnish)",
    "sas": "South Asian",
}

# The other gnomAD v4 groups. We ignore these on purpose.
OTHER_GROUPS = {"ami", "asj", "fin", "mid", "remaining"}

# gnomAD limits how fast you can ask. 10 variants per request, one request
# every 7 seconds, keeps us under the limit.
BATCH_SIZE = 20
SECONDS_BETWEEN_BATCHES = 7
MAX_RETRIES = 5

CACHE_COLUMNS = ["gnomad_variant_id", "in_gnomad", "source"]
for _pop in POPULATIONS:
    CACHE_COLUMNS += [f"{_pop}_ac", f"{_pop}_an", f"{_pop}_af"]


# ---------------------------------------------------------------
# Asking gnomAD
# ---------------------------------------------------------------

def build_batch_query(variant_ids):
    # One request can ask about many variants if each gets its own alias (v0, v1, ...)
    pieces = []
    for i, vid in enumerate(variant_ids):
        pieces.append(f'''
        v{i}: variant(variantId: "{vid}", dataset: {DATASET}) {{
            variant_id: variantId
            joint {{ populations {{ id ac an }} }}
            exome {{ populations {{ id ac an }} }}
            genome {{ populations {{ id ac an }} }}
        }}
        ''')
    return "query {" + "".join(pieces) + "}"


def query_batch(variant_ids):
    # Returns gnomAD's data for the batch, or None if every retry failed.
    query = build_batch_query(variant_ids)
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            response = requests.post(GNOMAD_API, json={"query": query}, timeout=60)
            if response.status_code == 429:
                print("  Rate limited, waiting 60 seconds...")
                time.sleep(60)
                continue
            response.raise_for_status()
            data = response.json().get("data")
            if data is not None:
                return data
            print(f"  gnomAD returned no data (attempt {attempt}), retrying...")
        except requests.RequestException as err:
            print(f"  Request failed ({err}), attempt {attempt}...")
        time.sleep(10 * attempt)
    return None


def extract(variant_data, unknown_ids):
    # variant_data is None when gnomAD has no record of the variant.
    row = {"in_gnomad": variant_data is not None, "source": ""}
    for pop in POPULATIONS:
        row[f"{pop}_ac"] = ""
        row[f"{pop}_an"] = ""
        row[f"{pop}_af"] = ""

    if variant_data is None:
        return row

    # Prefer the combined exome+genome numbers, then genome, then exome
    for source in ("joint", "genome", "exome"):
        block = variant_data.get(source)
        if block and block.get("populations"):
            row["source"] = source
            for entry in block["populations"]:
                pid = entry["id"]
                if pid in POPULATIONS:
                    ac = entry["ac"]
                    an = entry["an"]
                    row[f"{pid}_ac"] = ac
                    row[f"{pid}_an"] = an
                    row[f"{pid}_af"] = ac / an if an else ""
                elif "_" not in pid and pid not in ("XX", "XY") and pid not in OTHER_GROUPS:
                    unknown_ids.add(pid)  # a group we did not expect
            break
    return row


# ---------------------------------------------------------------
# Progress file
# ---------------------------------------------------------------

def load_done():
    if not os.path.exists(CACHE_CSV):
        return set()
    done = pd.read_csv(CACHE_CSV, dtype=str, usecols=["gnomad_variant_id"])
    return set(done["gnomad_variant_id"])


# ---------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------

def main():
    df = pd.read_csv(INPUT_CSV, dtype=str, keep_default_na=False)
    df = df[df["Assembly"] == "GRCh38"].copy()
    df["gnomad_variant_id"] = (
        df["Chromosome"] + "-" + df["PositionVCF"] + "-"
        + df["ReferenceAlleleVCF"] + "-" + df["AlternateAlleleVCF"]
    )

    all_ids = list(dict.fromkeys(df["gnomad_variant_id"]))  # unique, same order
    done = load_done()
    todo = [v for v in all_ids if v not in done]

    hours = len(todo) / BATCH_SIZE * SECONDS_BETWEEN_BATCHES / 3600
    print(f"Variants in input:      {len(all_ids):,}")
    print(f"Already looked up:      {len(done):,}")
    print(f"Left to do:             {len(todo):,}  (about {hours:.1f} hours)")
    print("Safe to stop with Ctrl+C. Run the same command again to resume.\n")

    unknown_ids = set()
    skipped = 0
    new_file = not os.path.exists(CACHE_CSV)
    total_batches = (len(todo) + BATCH_SIZE - 1) // BATCH_SIZE

    with open(CACHE_CSV, "a", newline="", encoding="utf-8") as cache_f:
        writer = csv.DictWriter(cache_f, fieldnames=CACHE_COLUMNS)
        if new_file:
            writer.writeheader()

        for b, start in enumerate(range(0, len(todo), BATCH_SIZE), start=1):
            batch = todo[start:start + BATCH_SIZE]
            data = query_batch(batch)

            if data is None:
                # Leave these out of the progress file so the next run retries them
                skipped += len(batch)
                print(f"  Skipped {len(batch)} variants (will retry on the next run)")
            else:
                for i, vid in enumerate(batch):
                    row = extract(data.get(f"v{i}"), unknown_ids)
                    row["gnomad_variant_id"] = vid
                    writer.writerow(row)
                cache_f.flush()

            if b % 10 == 0 or b == total_batches:
                print(f"Batch {b} of {total_batches} done")

            if b < total_batches:
                time.sleep(SECONDS_BETWEEN_BATCHES)

    # Put the results together with your original columns
    cache = pd.read_csv(CACHE_CSV, dtype=str, keep_default_na=False)
    cache = cache.drop_duplicates("gnomad_variant_id")
    out = df.merge(cache, on="gnomad_variant_id", how="left")
    out.to_csv(OUTPUT_CSV, index=False)

    slim_cols = ["Group", "Category", "GeneSymbol", "ACMG_Gene", "Name",
                 "ClinicalSignificance", "gnomad_variant_id", "in_gnomad"]
    slim_cols += [f"{p}_af" for p in POPULATIONS]
    slim_cols = [c for c in slim_cols if c in out.columns]
    out[slim_cols].to_csv(SLIM_CSV, index=False)

    not_looked_up = int(out["in_gnomad"].isna().sum())
    found = int((out["in_gnomad"] == "True").sum())
    print(f"\nDone. Wrote {len(out):,} rows to {OUTPUT_CSV} and {SLIM_CSV}")
    print(f"Found in gnomAD:        {found:,}")
    print(f"Not in gnomAD:          {len(out) - found - not_looked_up:,}")
    if not_looked_up:
        print(f"Not looked up yet:      {not_looked_up:,}  (run the script again to retry)")
    if unknown_ids:
        print("Ancestry groups gnomAD returned that are not in the list above: "
              + ", ".join(sorted(unknown_ids)))


if __name__ == "__main__":
    main()
