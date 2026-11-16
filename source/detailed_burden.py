import pandas as pd

df = pd.read_csv("gnomad_results.csv", low_memory=False)

# P/LP only (exact labels)
sig = df['ClinicalSignificance'].astype(str).str.strip().str.lower()
plp = df[sig.isin(['pathogenic', 'likely pathogenic',
                   'pathogenic/likely pathogenic'])].copy()

# Find the gene column (check with print(df.columns) if this fails)
gene_col = next((c for c in ['GeneSymbol', 'Gene', 'gene', 'gene_symbol', 'Gene.name']
                 if c in plp.columns), None)
if gene_col is None:
    raise SystemExit(f"No gene column found. Columns are: {list(df.columns)}")

# Drop duplicate rows
id_col = next((c for c in ['gnomad_id', 'gnomAD_ID', 'variant_id'] if c in plp.columns), None)
plp = plp.drop_duplicates(subset=id_col) if id_col else plp.drop_duplicates()

# ClinVar sometimes lists several genes as "GENE1;GENE2": give each gene its own row
plp[gene_col] = plp[gene_col].astype(str).str.split(';')
plp = plp.explode(gene_col)
plp[gene_col] = plp[gene_col].str.strip()

ancestries = {'nfe': 'nfe_af', 'afr': 'afr_af', 'amr': 'amr_af',
              'sas': 'sas_af', 'eas': 'eas_af'}

rows = []
for gene, g in plp.groupby(gene_col):
    for code, col in ancestries.items():
        af = pd.to_numeric(g[col], errors='coerce')
        rows.append({
            'Gene': gene,
            'Ancestry_Group': code,
            'PLP_Variants_Total': len(g),                    # P/LP variants in ClinVar for this gene
            'PLP_Variants_Found_In_Group': int((af > 0).sum()),  # seen at least once in this group
            'Per_Person_Burden': 2 * af.sum(skipna=True),
        })

out = pd.DataFrame(rows)
out.to_csv("acmg_per_gene_burden_table.csv", index=False)
print(f"{plp[gene_col].nunique()} genes, {len(plp)} gene-variant rows")
print(out.sort_values('Per_Person_Burden', ascending=False).head(15))
