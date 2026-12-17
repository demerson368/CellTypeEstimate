import pandas as pd
import numpy as np

df = pd.read_excel("/research/groups/mackgrp/home/demerson/CellTypeEstimate/db/Yao_et_al_mouse_format_addendum.xlsx",sheet_name = "subsclass_immune_merged_v1")
gaba_df = df[df["cellName"] == "GABA"]
glut_df = df[df["cellName"] == "Glut"]


gaba_genes = (
...     gaba_df["geneSymbolmore1"]
...     .dropna()
...     .str.split(",")
...     .explode()
...     .str.strip()
...     .unique()
...     .tolist()
... )


glut_genes = (
...     glut_df["geneSymbolmore1"]
...     .dropna()
...     .str.split(",")
...     .explode()
...     .str.strip()
...     .unique()
...     .tolist()
... )

gaba_set = set(gaba_genes)
glut_set = set(glut_genes)


gaba_unique = sorted(gaba_set - glut_set)
glut_unique = sorted(glut_set - gaba_set)

len(gaba_unique) #187
len(gaba_set) #331

len(glut_unique) #245
len(glut_set) #389


tmp = df[["cellName", "geneSymbolmore1"]].copy()

tmp["gene"] = tmp["geneSymbolmore1"].str.split(",")

# One row per gene
tmp = tmp.explode("gene")
tmp["gene"] = tmp["gene"].str.strip()

# Remove missing/empty genes
tmp = tmp[tmp["gene"].notna() & (tmp["gene"] != "")]

# Find how many different cellName categories each gene occurs in
gene_category_counts = tmp.groupby("gene")["cellName"].nunique()

# Keep genes that occur in only ONE cellName category
unique_genes = gene_category_counts[gene_category_counts == 1].index

# Add the category associated with each unique gene
unique_df = tmp[tmp["gene"].isin(unique_genes)][["cellName", "gene"]].drop_duplicates()

# Convert back to comma-separated strings for each cellName
unique_markers = (
    unique_df
    .groupby("cellName")["gene"]
    .agg(",".join)
    .reset_index()
    .rename(columns={"gene": "unique_geneSymbolmore1"})
)

print(unique_markers)


#fully unique:     total
#Astro-Epen 21      
#GABA 181 331
#Glut 238 389
#Immune 13
#MB Dopa 2
#OEC 1
#OPC-Oligo 5
#Vascular 14

