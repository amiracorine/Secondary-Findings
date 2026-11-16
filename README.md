# Ancestry-Based Evidence Gaps in ACMG Secondary Findings

*Understanding the practicality and clinical utility of reportable and secondary findings using ACMG genes*

Analysis of how ancestry differences in variant evidence affect the classification and reportability of ACMG secondary findings, using ClinVar classifications and gnomAD v4 population frequencies across the 84 ACMG SF v3.3 genes.

**Author:** Amira C. Herring (Jordan Lab, Georgia Tech)

## Research questions

**H1.** Non-European ancestry groups have a higher burden of variants of uncertain significance (VUS) relative to pathogenic and likely pathogenic (P/LP) variants in ACMG genes than the European group, because variants specific to those populations are underrepresented in clinical databases.

**H2.** Because filtering allele frequency (FAF) depends on reference sample size, frequency-based filtering changes the perceived frequency of variants and the proportion of findings judged reportable in non-European groups.

## Data sources

| Source | Details |
|---|---|
| Gene set | 84 genes of the ACMG SF v3.3 list (Lee et al., 2025) |
| Variant classifications | ClinVar GRCh38 VCF, downloaded 22 October 2026 |
| Population frequencies | gnomAD v4, queried through the public gnomAD API by chromosome, position, reference allele, and alternate allele. Combined exome and genome frequencies are used where available, otherwise genome, then exome |
| Ancestry groups | Non-founder gnomAD v4 genetic ancestry groups with at least 20,000 individuals (see below) |

### Ancestry groups

Column prefixes in the results files are in the first column.

| Prefix | Group | Individuals |
|---|---|---|
| `nfe` | Non-Finnish European | 590,031 |
| `sas` | South Asian | 45,546 |
| `afr` | African/African American | 37,545 |
| `amr` | Admixed American | 30,019 |
| `eas` | East Asian | 22,448 |

**Excluded:** Finnish and Ashkenazi Jewish (founder populations), Middle Eastern (3,031), Amish (456), and unassigned individuals.

gnomAD assigns individuals to groups by genetic similarity, so these are statistical clusters, not identities or nationalities.

## Variant selection

ClinVar was cross-referenced with the ACMG gene list (340,171 variants in the 84 genes). Variants with a review status of two stars or higher were kept:

- criteria provided, multiple submitters, no conflicts (2 stars)
- reviewed by expert panel (3 stars)
- practice guideline (4 stars)

This left 118,175 variants. Variants were grouped into five ClinVar categories (pathogenic, likely pathogenic, VUS, likely benign, benign), which form three analysis groups:

| Group | Variants |
|---|---|
| P/LP | 25,310 |
| VUS | 47,244 |
| B/LB | 45,520 |

ClinVar's combined labels were kept within these groups. 101 variants with labels that did not fit (for example, drug response) were excluded, giving 118,074 variants in the results files.

One low-penetrance *HFE* variant (rs1800562) is kept in P/LP and flagged in the `Low_penetrance` column, so results can be reported with and without it.

## Repository contents

| File | Description |
|---|---|
| `gnomad_lookup.py` | Queries the gnomAD API for each variant. Works in chunks of 20, writes progress to `gnomad_cache.csv`, and can be stopped with Ctrl + C and restarted without losing completed work |
| `gnomad_cache.csv` | Cache of completed lookups, used to resume the script |
| `gnomad_results.csv` | Full results: ClinVar fields plus gnomAD allele counts, allele numbers, and allele frequencies per ancestry group (118,074 rows) |
| `gnomad_results_slim.csv` | Reduced version with classification fields and the five allele-frequency columns |
| `gnomad_figures.R` | Makes Figure 1 and Figure 3 and prints the summary numbers used in Preliminary Results |
| `figures/` | Output folder for the figures (created by `gnomad_figures.R`) |

> **TODO:** add the script or notebook used for the ClinVar and ACMG cross-referencing step, and the name of the input file that `gnomad_lookup.py` reads.

## Results file columns

`gnomad_results.csv` contains:

- **ClinVar fields:** `VariationID`, `AlleleID`, `Type`, `Name`, `GeneSymbol`, `ClinicalSignificance`, `ReviewStatus`, `PhenotypeList`, `MolecularConsequence`, `RS#` (dbSNP), `Assembly`, `Chromosome`, `PositionVCF`, `ReferenceAlleleVCF`, `AlternateAlleleVCF`
- **Derived fields:** `ACMG_Gene`, `Category` (ClinVar classification), `Group` (P/LP, VUS, or B/LB), `Low_penetrance` (*HFE* flag)
- **gnomAD fields:** `gnomad_variant_id`, `in_gnomad` (whether the variant was found), `source` (which gnomAD dataset the frequencies came from)
- **Per-group frequencies:** `<group>_ac`, `<group>_an`, `<group>_af` for `afr`, `amr`, `eas`, `nfe`, and `sas`

Variants not found in gnomAD have no frequency data. They are not the same as variants with an allele frequency of zero.

## How to run

### gnomAD lookup

```bash
python gnomad_lookup.py
```

> **TODO:** add the exact command and arguments.

Progress is saved to `gnomad_cache.csv`, so the script can be interrupted (for example, when changing Wi-Fi networks) and restarted. When it finishes, it writes `gnomad_results.csv` and `gnomad_results_slim.csv` and prints how many variants were and were not found in gnomAD.

### Figures and summary numbers

Requires R with the `tidyverse` package:

```r
install.packages("tidyverse")
```

Open `gnomad_figures.R` and change the `setwd()` line to the folder that holds `gnomad_results.csv`. Run it in RStudio or from the command line:

```bash
Rscript gnomad_figures.R
```

Outputs:

- `figures/fig1_observed_variants.png`: variants observed in each ancestry group
- `figures/fig3_heatmap.png`: ClinVar classification by ancestry group (color is classification, shading is the percent of the group's observed variants, numbers are raw counts)
- Printed tables: observed variants per group, fold gaps versus European, P/LP, VUS, and B/LB shares, European-to-other-group ratios by category, and expected variant alleles per person with the VUS to P/LP ratio (with and without the *HFE* variant)

## Metrics

- **Observed variant:** a variant with at least one allele seen in that ancestry group (allele frequency above 0).
- **Allele frequency (AF):** allele count divided by allele number in that group.
- **Burden (expected variant alleles per person):** twice the sum of AFs across a set of variants. This assumes two copies of each gene, so it is approximate for X-linked genes.
- **VUS to P/LP ratio:** expected VUS alleles per person divided by expected P/LP alleles per person. This is the main test of H1.
- **FAF:** planned, to test H2. It is not yet in the results files.

## Status

The gnomAD lookup is complete: 118,074 variants processed, 71,701 found in gnomAD, and 46,373 not found. Figures 1 and 3 and the summary statistics come from `gnomad_figures.R`.

Still to do:

- FAF for H2
- Per-person VUS to P/LP ratio results for H1

## Limitations

- Variants not found in gnomAD have no frequency data (about 25% of P/LP, 63% of VUS, and 79% of B/LB variants were found), so the rarest variants are the least represented.
- Differences in observed variant counts reflect both genetic diversity and the much larger European sample size. Per-person burden and FAF are used to separate the two.
- Ancestry groups are statistical clusters assigned by gnomAD, not self-reported identities.

## Planned work

- Screen the BAQ (Magdalena) and COR (Córdoba) cohort genotypes against the variant list, infer local ancestry against an HGDP + 1000 Genomes reference panel, and compare expected and observed burden.
- Release an interactive public heatmap, kept current by an agent that monitors ClinVar releases and a query agent that answers plain-language questions from precomputed tables.

## References

- Lee, K., et al. (2025). ACMG SF v3.3 list for reporting of secondary findings in clinical exome and genome sequencing. *Genetics in Medicine*, 27(8), 101454. https://doi.org/10.1016/j.gim.2025.101454
- Chao, K., & gnomAD Production Team. (2023, November 1). Genetic ancestry. *gnomAD Blog*. https://gnomad.broadinstitute.org/news/2023-11-genetic-ancestry
- ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/
- gnomAD: https://gnomad.broadinstitute.org/

## License

> **TODO:** add a license.
