#!/usr/bin/env python
"""Step 06: Compare our Random Forest gene-family ranking with the authors' published feature sets
  - Supplementary Data 7 : 138 families from RandomForest + Enet[0.6] (44 Marine / 94 Freshwater)
  - model_result.txt     : authors' 'RandomForest'-only model (3006 families, acc 0.862)
  - Supplementary Data 8 : 614 families from the 60% cutoff method
Also: (i) re-checks the paper's MEM25 / Chloropicon counts, (ii) CV accuracy of our RF on the authors' 138,
(iii) provisional annotation + MEM25 gene IDs for our selected families.
Output: results/06_comparison/*
"""
import re, collections, json
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import balanced_accuracy_score, accuracy_score

P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
FIG3 = f"{P}/data/raw/supplementary/source_data/8-Source_Data_and_code/Fig3_data_and_code"
XL = f"{P}/data/raw/supplementary/41467_2026_68287_MOESM3_ESM.xlsx"
OUT = f"{P}/results/06_comparison"
fi = pd.read_csv(f"{P}/results/05_rf/feature_importance_all.tsv", sep="\t")
summ = json.load(open(f"{P}/results/05_rf/run_summary.json")); K = summ["K_star"]
sel = fi.head(K)
B = pd.read_csv(f"{P}/data/processed/presence_absence_46species.tsv.gz", sep="\t", index_col=0)  # species x OG
md = pd.read_csv(f"{P}/data/processed/species_metadata.tsv", sep="\t").set_index("matrix_column")
chl = md[md.is_chlorophyta].index; y = md.loc[chl, "y_salt"].values

s7 = pd.read_excel(XL, "S7", header=1)
s7.columns = ["Orthogroup", "coef", "classification", "MEM25_genes"]
mr = pd.read_csv(f"{FIG3}/model_result.txt", sep="\t")
auth_rf = mr.loc[mr.Model.str.strip() == "RandomForest", "Gene"].iloc[0].strip('"').split(",")
auth_rfenet = mr.loc[mr.Model.str.strip() == "RandomForest + Enet[0.6]", "Gene"].iloc[0].strip('"').split(",")
s8 = pd.read_excel(XL, "S8", header=1); s8 = s8.rename(columns={s8.columns[0]: "Orthogroup", s8.columns[1]: "class"})
sets = {"authors_RF+Enet0.6_138 (SupData7)": set(s7.Orthogroup), "authors_RF_only_3006 (model_result)": set(auth_rf),
        "authors_cutoff60_614 (SupData8)": set(s8.Orthogroup)}
lines = [f"SupData7 vs model_result RF+Enet[0.6] list identical: {set(s7.Orthogroup) == set(auth_rfenet)} (n={len(s7)}, {len(auth_rfenet)})"]

universe = set(fi.Orthogroup); N = len(universe)
rank = dict(zip(fi.Orthogroup, fi["rank"]))
rows = []
for name, S in sets.items():
    Su = S & universe
    for k in [K, 138, 500, 1000, 3006]:
        top = set(fi.Orthogroup.head(k)); ov = len(top & Su)
        rows.append(dict(author_set=name, n_author=len(S), n_author_in_universe=len(Su), our_topK=k, overlap=ov,
                         expected=round(k * len(Su) / N, 2), fold_enrichment=round(ov / (k * len(Su) / N), 2) if Su else np.nan,
                         hypergeom_p=hypergeom.sf(ov - 1, N, len(Su), k)))
    r = [rank[o] for o in Su]
    lines.append(f"{name}: {len(Su)}/{len(S)} informative in 36 Chlorophyta; median rank in our list = {np.median(r):.0f} of {N}")
ovdf = pd.DataFrame(rows); ovdf.to_csv(f"{OUT}/overlap_with_author_sets.tsv", sep="\t", index=False)

# direction agreement on families shared with SupData7
m = s7.merge(fi[["Orthogroup", "rank", "direction", "prev_salt", "prev_fresh"]], on="Orthogroup", how="left")
m["our_direction_matches"] = (m.classification.str.lower().map({"marine": "saltwater", "freshwater": "freshwater"}) == m.direction)
m.to_csv(f"{OUT}/authors138_in_our_ranking.tsv", sep="\t", index=False)
lines.append(f"Direction agreement (authors' Marine/Freshwater vs our prevalence direction) for 138: {m.our_direction_matches.sum()}/{m.direction.notna().sum()}")

# paper's claims: MEM25 has 32/44 saltwater and 75/94 freshwater features; C. primus 23 / 34
def presence(fams, sp): return int(B.loc[sp, list(fams)].sum())
for lab, cls in [("Marine", "saltwater"), ("Freshwater", "freshwater")]:
    fa = s7.Orthogroup[s7.classification == lab]; fo = sel.Orthogroup[sel.direction == cls]
    lines.append(f"Authors' {lab} features n={len(fa)}: present in MEM25={presence(fa,'CP_MEM25')}, C.primus={presence(fa,'Chloropicon_primus')}"
                 f" | Ours {cls} n={len(fo)}: MEM25={presence(fo,'CP_MEM25')}, C.primus={presence(fo,'Chloropicon_primus')}")

# RF CV accuracy using the authors' 138 (NB optimistic: authors selected them on the full data)
X = B.loc[chl, list(s7.Orthogroup)].values; acc, bacc = [], []
for f, (tr, te) in enumerate(RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42).split(X, y)):
    rf = RandomForestClassifier(n_estimators=1000, max_features="sqrt", class_weight="balanced", random_state=42 + f, n_jobs=8).fit(X[tr], y[tr])
    yh = rf.predict(X[te]); acc.append(accuracy_score(y[te], yh)); bacc.append(balanced_accuracy_score(y[te], yh))
lines.append(f"Our RF on authors' 138 features (36 Chlorophyta, 5x10 CV): acc={np.mean(acc):.3f}, bal_acc={np.mean(bacc):.3f} (optimistic: features pre-selected on all data)")

# provisional annotation + MEM25 genes for our selected families
desc_sp = {13, 20, 21, 26, 31, 33, 44}   # species indices whose IDs carry NCBI descriptions (see SpeciesIDs46.txt)
def norm(x):
    x = x.strip().split()[0] if x.strip() else x
    for ch in ":,()": x = x.replace(ch, "_")
    return x
RAW = f"{P}/data/raw/orthofinder"
id2full, id2sp = {}, {}
for l in open(f"{RAW}/Orthofinder46/SequenceIDs.txt"):
    k, v = l.rstrip("\n").split(": ", 1); sp = int(k.split("_")[0]); n = norm(v); id2sp[n] = sp
    if sp in desc_sp: id2full[n] = v
def clean(v):
    if v.startswith("jgi|"):                                   # e.g. jgi|Picsp_1|1295|NSC_04776-R1_nuclear-pore-complex-protein
        v = re.sub(r"^NSC_\d+-R\d+_?", "", v.split("|")[-1])
    v = re.sub(r"\s*\[[^\]]*\]\s*$", "", v)                  # trailing [species]
    v = re.sub(r"^[A-Za-z]{1,4}_?\d+(\.\d+)?[\s_\-]*", "", v)  # leading accession (XP_001691412.1, KDD71164.1, QDZ17483.1)
    v = re.sub(r"[_\-]+", " ", v)
    v = re.sub(r",?\s*partial\s*$", "", v, flags=re.I)
    v = re.sub(r"\b[A-Z0-9]+_[A-Za-z0-9]+\b", "", v)          # locus tags
    return re.sub(r"\s+", " ", v).strip(" ,")
bad = re.compile(r"hypothetical|predicted protein|uncharacteri[sz]ed|unnamed|unknown|^\S*$", re.I)
ann = []
for og in sel.Orthogroup:
    descs, mem = [], []
    for line in open(f"{RAW}/Orthogroup_Sequences/{og}.fa"):
        if line.startswith(">"):
            g = norm(line[1:])
            if id2sp.get(g) == 42: mem.append(g)
            if g in id2full:
                d = clean(id2full[g])
                if not bad.search(d): descs.append(d.lower())
    top = collections.Counter(descs).most_common(1)
    ann.append(dict(Orthogroup=og, provisional_annotation=top[0][0] if top else "no informative description",
                    n_supporting=top[0][1] if top else 0, MEM25_genes=",".join(mem)))
out = sel.merge(pd.DataFrame(ann), on="Orthogroup")
# exchangeable features: OGs with an identical presence/absence profile across the 36 Chlorophyta
# (RF cannot distinguish them, so importance is split arbitrarily among them -> explains seed instability)
prof = B.loc[chl, sorted(universe)].T
key = prof.astype(str).agg("".join, axis=1)
grp_size = key.map(key.value_counts())
gid = {k: i + 1 for i, k in enumerate(key.loc[out.Orthogroup].unique())}
out = out.assign(n_OGs_with_identical_profile=grp_size.loc[out.Orthogroup].values,
                 identical_profile_group=key.loc[out.Orthogroup].map(gid).values)
lines.append(f"Distinct presence/absence profiles among {len(universe)} informative OGs: {key.nunique()}")
lines.append(f"Selected top-{K}: {out.identical_profile_group.nunique()} distinct profiles; "
             f"OGs sharing a selected family's exact profile (incl. itself): median {int(np.median(out.n_OGs_with_identical_profile))}, "
             f"max {int(out.n_OGs_with_identical_profile.max())}")
ex = pd.DataFrame({"Orthogroup": key.index, "profile": key.values})
ex = ex[ex.profile.isin(gid)].assign(identical_profile_group=lambda d: d.profile.map(gid), our_rank=lambda d: d.Orthogroup.map(rank))
ex.drop(columns="profile").sort_values(["identical_profile_group", "our_rank"]).to_csv(f"{OUT}/exchangeable_OGs_for_selected_profiles.tsv", sep="\t", index=False)
out["in_authors_138"] = out.Orthogroup.isin(sets["authors_RF+Enet0.6_138 (SupData7)"])
out["in_authors_RF3006"] = out.Orthogroup.isin(sets["authors_RF_only_3006 (model_result)"])
out["in_authors_cutoff614"] = out.Orthogroup.isin(sets["authors_cutoff60_614 (SupData8)"])
out.to_csv(f"{OUT}/selected_gene_families_annotated.tsv", sep="\t", index=False)
open(f"{OUT}/comparison_summary.txt", "w").write("\n".join(lines) + "\n\n" + ovdf.to_string(index=False) + "\n")
print("\n".join(lines)); print(ovdf.to_string(index=False))
