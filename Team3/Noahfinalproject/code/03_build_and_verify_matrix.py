#!/usr/bin/env python
"""Step 03: Rebuild the orthogroup x species gene-count matrix from the OrthoFinder deposit
(Orthogroup_Sequences.tar.gz + SequenceIDs.txt/SpeciesIDs46.txt) and verify that it matches the
authors' ML input matrix (Fig3 source data: surSigExp-all.txt).

Outputs (data/processed/):
  orthofinder_genecount_rebuilt.tsv   OG x 46 species counts rebuilt from FASTA headers (species = OrthoFinder file names)
  species_name_map.tsv                OrthoFinder species file  <->  authors' matrix column (matched by identical count vectors)
  matrix_verification.txt             summary of the comparison
"""
import sys, re, tarfile, collections
import numpy as np, pandas as pd

P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
RAW = f"{P}/data/raw/orthofinder"
FIG3 = f"{P}/data/raw/supplementary/source_data/8-Source_Data_and_code/Fig3_data_and_code"
OUT = f"{P}/data/processed"
N_REAL_OG = 39321  # "OrthoFinder assigned 564873 genes ... to 39321 orthogroups" (log_orthofinder.txt line 286)

# gene name -> species index
sp_names = {}
for l in open(f"{RAW}/Orthofinder46/SpeciesIDs46.txt"):
    k, v = l.rstrip("\n").split(": ", 1); sp_names[int(k)] = v
# OrthoFinder writes Orthogroup_Sequences headers as the first whitespace-delimited token of the
# original ID with ':' ',' '(' ')' replaced by '_' -> apply the same normalisation to SequenceIDs names.
def norm(x):
    x = x.strip().split()[0] if x.strip() else x
    for ch in ":,()": x = x.replace(ch, "_")
    return x
gene2sp, collide = {}, 0
for l in open(f"{RAW}/Orthofinder46/SequenceIDs.txt"):
    k, v = l.rstrip("\n").split(": ", 1); v = norm(v); sp = int(k.split("_")[0])
    if v in gene2sp and gene2sp[v] != sp: collide += 1
    gene2sp[v] = sp
print("normalised-ID collisions between species:", collide)

counts = np.zeros((N_REAL_OG, len(sp_names)), dtype=np.int32)
missing = 0
with tarfile.open(f"{RAW}/Orthogroup_Sequences.tar.gz", "r:gz") as tf:
    for m in tf:
        mm = re.match(r"Orthogroup_Sequences/OG(\d{7})\.fa$", m.name)
        if not mm: continue
        i = int(mm.group(1))
        if i >= N_REAL_OG: continue   # files beyond OG0039320 are unassigned single genes
        for line in tf.extractfile(m):
            if line.startswith(b">"):
                g = norm(line[1:].decode())
                if g in gene2sp: counts[i, gene2sp[g]] += 1
                else: missing += 1
ogs = [f"OG{i:07d}" for i in range(N_REAL_OG)]
reb = pd.DataFrame(counts, index=ogs, columns=[sp_names[i] for i in range(len(sp_names))])
reb.index.name = "Orthogroup"
reb.to_csv(f"{OUT}/orthofinder_genecount_rebuilt.tsv", sep="\t")

auth = pd.read_csv(f"{FIG3}/surSigExp-all.txt", sep="\t", index_col=0)
extra_rows = [r for r in auth.index if not r.startswith("OG")]
auth_og = auth.drop(index=extra_rows).loc[ogs]

# match species by identical count vectors
rows, lines = [], []
for c in reb.columns:
    hits = [a for a in auth_og.columns if np.array_equal(auth_og[a].values, reb[c].values)]
    rows.append({"orthofinder_file": c, "matrix_column": hits[0] if len(hits) == 1 else ";".join(hits),
                 "n_genes_in_OGs": int(reb[c].sum())})
mp = pd.DataFrame(rows); mp.to_csv(f"{OUT}/species_name_map.tsv", sep="\t", index=False)
n_unique = (mp.matrix_column.str.count(";") == 0) & (mp.matrix_column != "")
lines += [f"OrthoFinder orthogroups rebuilt: {N_REAL_OG}; genes not found in SequenceIDs: {missing}",
          f"Total genes assigned to OGs (rebuilt): {counts.sum()}  (log reports 564873)",
          f"Authors' matrix: {auth.shape[0]} rows x {auth.shape[1]} species columns; non-OG rows: {extra_rows}",
          f"Species whose rebuilt count vector exactly equals one authors' column: {int(n_unique.sum())}/{len(mp)}",
          f"Authors' columns matched: {mp.matrix_column[n_unique].nunique()}"]
for r in extra_rows:
    lines.append(f"Row '{r}' values: " + ", ".join(f"{c}={v}" for c, v in auth.loc[r].items()))
open(f"{OUT}/matrix_verification.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines)); print(mp.to_string())
