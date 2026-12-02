#!/usr/bin/env python
"""Step 07: PCA of the RF-selected gene families (analogue of paper Fig. 3) + diagnostic figures.
PCA = centred, unscaled presence/absence of the selected families across all 46 species
(equivalent to R prcomp(center=TRUE, scale.=FALSE), the R default). Outgroups are included, as in Fig. 3.
Two PCAs: (a) our RF top-K families, (b) the authors' 138 families (SupData7) as a reference re-creation of Fig. 3.
Output: results/07_pca_figures/*
"""
import json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
OUT = f"{P}/results/07_pca_figures"
XL = f"{P}/data/raw/supplementary/41467_2026_68287_MOESM3_ESM.xlsx"
B = pd.read_csv(f"{P}/data/processed/presence_absence_46species.tsv.gz", sep="\t", index_col=0)
md = pd.read_csv(f"{P}/data/processed/species_metadata.tsv", sep="\t").set_index("matrix_column").loc[B.index]
fi = pd.read_csv(f"{P}/results/05_rf/feature_importance_all.tsv", sep="\t")
summ = json.load(open(f"{P}/results/05_rf/run_summary.json")); K = summ["K_star"]
s7 = pd.read_excel(XL, "S7", header=1)

# palette validated with dataviz validate_palette.js (light): slots 1-3; shapes give secondary encoding
STY = {"fresh": ("#257de0", "o", "Freshwater"), "salt": ("#f47230", "^", "Saltwater"), "outgroup": ("#00b894", "s", "Outgroup")}
LABEL = {"CP_MEM25": "MEM25", "Dunaliella_salina": "D. salina", "Arabidopsis_thaliana": "A. thaliana",
         "Oryza_sativa": "O. sativa", "FACHB-9": "FACHB-9", "Chloropicon_primus": "C. primus"}
OFF = {"Oryza_sativa": (4, -10)}          # label offsets (points) to avoid A. thaliana / O. sativa overprint
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False})

def run_pca(fams, tag, title):
    X = B[list(fams)].values.astype(float)
    pca = PCA(n_components=3).fit(X); Z = pca.transform(X); ev = pca.explained_variance_ratio_ * 100
    sc = pd.DataFrame(Z, index=B.index, columns=["PC1", "PC2", "PC3"]); sc["label"] = md.label_used
    sc.to_csv(f"{OUT}/pca_scores_{tag}.tsv", sep="\t")
    fc = sc.loc[sc.label == "fresh", ["PC1", "PC2", "PC3"]].mean()
    d = sc[sc.label == "salt"].copy()
    d["dist_to_fresh_centroid_PC123"] = np.sqrt(((d[["PC1", "PC2", "PC3"]] - fc) ** 2).sum(1))
    d = d.sort_values("dist_to_fresh_centroid_PC123"); d.to_csv(f"{OUT}/saltwater_distance_to_fresh_{tag}.tsv", sep="\t")
    fig = plt.figure(figsize=(15, 5))
    ax = fig.add_subplot(1, 3, 1, projection="3d")
    for lab, (c, mk, nm) in STY.items():
        s = sc[sc.label == lab]; ax.scatter(s.PC1, s.PC2, s.PC3, c=c, marker=mk, s=40, edgecolors="white", linewidths=0.8, label=nm, depthshade=False)
    for k, v in LABEL.items():
        if k == "Oryza_sativa": continue   # coincides with A. thaliana in 3D; labelled in 2D panels
        ax.text(sc.loc[k, "PC1"], sc.loc[k, "PC2"], sc.loc[k, "PC3"], " " + (v + " / O. sativa" if k == "Arabidopsis_thaliana" else v), fontsize=7, color="#191919")
    ax.set_xlabel(f"PC1 ({ev[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)"); ax.set_zlabel(f"PC3 ({ev[2]:.1f}%)")
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    for i, (a, b) in enumerate([("PC1", "PC2"), ("PC1", "PC3")]):
        ax2 = fig.add_subplot(1, 3, i + 2)
        ax2.axhline(0, color="#e6e6e6", lw=0.8, zorder=0); ax2.axvline(0, color="#e6e6e6", lw=0.8, zorder=0)
        for lab, (c, mk, nm) in STY.items():
            s = sc[sc.label == lab]; ax2.scatter(s[a], s[b], c=c, marker=mk, s=42, edgecolors="white", linewidths=0.8, label=nm)
        for k, v in LABEL.items(): ax2.annotate(v, (sc.loc[k, a], sc.loc[k, b]), xytext=OFF.get(k, (4, 3)), textcoords="offset points", fontsize=7, color="#191919")
        ia, ib = int(a[-1]) - 1, int(b[-1]) - 1
        ax2.set_xlabel(f"{a} ({ev[ia]:.1f}%)"); ax2.set_ylabel(f"{b} ({ev[ib]:.1f}%)")
    fig.suptitle(title, fontsize=10, color="#191919")
    fig.text(0.5, 0.01, "Centred, unscaled 0/1 PCA (= R prcomp defaults). Species with identical profiles plot on the same point.",
             ha="center", fontsize=7.5, color="#666666")
    fig.subplots_adjust(left=0.02, right=0.98, wspace=0.32, bottom=0.14, top=0.9)
    fig.savefig(f"{OUT}/pca_{tag}.png", dpi=200); plt.close(fig)
    rank_mem = list(d.index).index("CP_MEM25") + 1
    return dict(tag=tag, n_features=len(fams), var_explained=[round(x, 1) for x in ev],
                MEM25_rank_closest_saltwater_to_fresh_centroid=f"{rank_mem}/{len(d)}", closest_saltwater=d.index[0])

res = [run_pca(fi.Orthogroup.head(K), "ours_RF_top%d" % K, f"PCA of RF-selected top-{K} gene families (presence/absence, 46 species)"),
       run_pca(s7.iloc[:, 0], "authors_138", "Reference: PCA of the authors' 138 RF+Enet[0.6] families (Supplementary Data 7)")]

# top-K CV curve
kc = pd.read_csv(f"{P}/results/05_rf/cv_topK_curve.tsv", sep="\t")
fig, ax = plt.subplots(figsize=(6.4, 3.6))
ax.errorbar(kc.K, kc.bal_acc_mean, yerr=kc.bal_acc_se, color="#257de0", lw=2, marker="o", ms=4, capsize=2)
ax.axvline(K, color="#666666", ls="--", lw=1); ax.annotate(f"K* = {K}", (K, kc.bal_acc_mean.min()), xytext=(4, 0), textcoords="offset points", fontsize=8, color="#191919")
ax.set_xscale("log"); ax.set_xlabel("Number of top-ranked gene families (ranked within each training fold)")
ax.set_ylabel("Balanced accuracy (mean ± SE)"); ax.set_title("Nested 5-fold × 10 CV: accuracy vs. feature-set size", fontsize=10)
ax.grid(axis="y", color="#eeeeee"); fig.tight_layout(); fig.savefig(f"{OUT}/cv_topK_curve.png", dpi=200); plt.close(fig)

# top-30 importance (single measure -> one hue; direction shown as text label, not color)
t = fi.head(30).iloc[::-1]
fig, ax = plt.subplots(figsize=(6.4, 7))
ax.barh(t.Orthogroup, t.importance_MDI, color="#257de0", height=0.7)
for i, (v, d) in enumerate(zip(t.importance_MDI, t.direction)):
    ax.text(v, i, f"  {d.replace('water', '')}", va="center", fontsize=7, color="#666666")
ax.set_xlabel("Mean decrease in Gini impurity (5 seeds × 2000 trees)"); ax.set_title("Top 30 gene families (label = enriched in)", fontsize=10)
ax.set_xlim(0, t.importance_MDI.max() * 1.18); fig.tight_layout(); fig.savefig(f"{OUT}/top30_importance.png", dpi=200); plt.close(fig)

json.dump(res, open(f"{OUT}/pca_summary.json", "w"), indent=2)
print(json.dumps(res, indent=2))
