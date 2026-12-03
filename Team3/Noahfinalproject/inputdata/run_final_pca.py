#!/usr/bin/env python
"""Final PCA (paper Fig. 3 analogue) of the RF -> Elastic Net [alpha = 0.6] gene families.

Stand-alone: reads its inputs from, and writes its outputs to, the CURRENT directory. Nothing else is needed.
(For a PCA of the 36 Chlorophyta only, without outgroups, use run_final_pca_chlorophyta36.py instead.)

------------------------------------------------------------------------------------------------------------
WHAT YOU NEED IN THE CURRENT DIRECTORY (copy them in; in the project they live at the paths shown)
  1. presence_absence_46species.tsv.gz        <- data/processed/presence_absence_46species.tsv.gz      (step 05)
       species x orthogroup 0/1 matrix, first column = species name
  2. species_metadata.tsv                     <- data/processed/species_metadata.tsv                   (step 04)
       needs columns: matrix_column (species name), label_used (fresh / salt / outgroup)
  3. enet_selected_chl36__ours_top3006.tsv    <- results/10_enet/enet_selected_chl36__ours_top3006.tsv (step 10)
       the Elastic-Net selected families (primary run, 33 families); needs column: Orthogroup
     Any other step-10 selection file can be used instead by naming it on the command line, e.g.
       enet_selected_sg45__ours_top3006.tsv   (45-species 3-class run, 96 families)
       enet_selected_all46__ours_top3006.tsv  (46-species run, 41 families)

SOFTWARE
  Python 3 with numpy, pandas, matplotlib, scikit-learn.
  On the ARC cluster (TinkerCliffs) the easiest way is the project environment:
      source /projects/intro2gds/I2GDS2026/Team3/Noah/finalproject/scripts/env.sh
  or load the modules directly:
      module load scikit-learn/1.5.2-gfbf-2024a matplotlib/3.9.2-gfbf-2024a
  Runs in a few seconds on a login node; no Slurm job needed.

HOW TO RUN (from the folder that holds the three input files)
      python -P run_final_pca.py                                         # primary run (default file above)
      python -P run_final_pca.py enet_selected_sg45__ours_top3006.tsv    # another selection file
  (-P keeps the current directory off Python's import path; if the script lives elsewhere, give its full path.)

OUTPUTS (written to the current directory; <tag> = selection file name without "enet_selected_" and ".tsv")
  pca_<tag>.png                          3-panel figure: 3-D PC1-PC3, PC1 vs PC2, PC1 vs PC3
  pca_scores_<tag>.tsv                   PC1-PC3 score of every species + its label
  saltwater_distance_to_fresh_<tag>.tsv  saltwater species ranked by distance to the freshwater centroid (PC1-3)
  pca_summary_<tag>.json                 n families, % variance explained, MEM25's rank, closest saltwater species
------------------------------------------------------------------------------------------------------------
Method (docs/DECISIONS.md D11): PCA of the centred, UNSCALED 0/1 presence/absence of the selected families
across all 46 species (= R prcomp(center = TRUE, scale. = FALSE)); outgroups included, as in the paper's Fig. 3.
Colours: validated categorical palette (dataviz skill), with marker shape as a second cue (circle/triangle/square).
"""
import sys, json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

MATRIX = "presence_absence_46species.tsv.gz"
META = "species_metadata.tsv"
SELECTION = sys.argv[1] if len(sys.argv) > 1 else "enet_selected_chl36__ours_top3006.tsv"
TITLES = {"chl36__ours_top3006": "primary: 36 Chlorophyta, binary",
          "all46__ours_top3006": "46 species, binary",
          "sg45__ours_top3006": "45 species, 3-class multinomial"}

missing = [f for f in (MATRIX, META, SELECTION) if not os.path.exists(f)]
if missing:
    sys.exit(f"Missing input file(s) in {os.getcwd()}: {', '.join(missing)}  (see the header of this script)")

B = pd.read_csv(MATRIX, sep="\t", index_col=0)
md = pd.read_csv(META, sep="\t").set_index("matrix_column").loc[B.index]
fams = pd.read_csv(SELECTION, sep="\t").Orthogroup.tolist()
absent = [f for f in fams if f not in B.columns]
if absent:
    sys.exit(f"{len(absent)} selected families are not in {MATRIX}, e.g. {absent[:3]}")
tag = os.path.basename(SELECTION).removeprefix("enet_selected_").removesuffix(".tsv")

# ---- PCA ----
X = B[fams].values.astype(float)
pca = PCA(n_components=3).fit(X)
Z = pca.transform(X); ev = pca.explained_variance_ratio_ * 100
sc = pd.DataFrame(Z, index=B.index, columns=["PC1", "PC2", "PC3"]); sc["label"] = md.label_used
sc.to_csv(f"pca_scores_{tag}.tsv", sep="\t")
fc = sc.loc[sc.label == "fresh", ["PC1", "PC2", "PC3"]].mean()
d = sc[sc.label == "salt"].copy()
d["dist_to_fresh_centroid_PC123"] = np.sqrt(((d[["PC1", "PC2", "PC3"]] - fc) ** 2).sum(1))
d = d.sort_values("dist_to_fresh_centroid_PC123"); d.to_csv(f"saltwater_distance_to_fresh_{tag}.tsv", sep="\t")

# ---- figure ----
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False})
STY = {"fresh": ("#257de0", "o", "Freshwater"), "salt": ("#f47230", "^", "Saltwater"), "outgroup": ("#00b894", "s", "Outgroup")}
LABEL = {"CP_MEM25": "MEM25", "Dunaliella_salina": "D. salina", "Arabidopsis_thaliana": "A. thaliana",
         "Oryza_sativa": "O. sativa", "FACHB-9": "FACHB-9", "Chloropicon_primus": "C. primus"}
OFF = {"Oryza_sativa": (4, -10)}            # nudge so O. sativa does not print over A. thaliana

fig = plt.figure(figsize=(15, 5))
ax = fig.add_subplot(1, 3, 1, projection="3d")
for lab, (c, mk, nm) in STY.items():
    s = sc[sc.label == lab]
    ax.scatter(s.PC1, s.PC2, s.PC3, c=c, marker=mk, s=40, edgecolors="white", linewidths=0.8, label=nm, depthshade=False)
for k, v in LABEL.items():
    if k != "Oryza_sativa" and k in sc.index:
        ax.text(sc.loc[k, "PC1"], sc.loc[k, "PC2"], sc.loc[k, "PC3"], " " + v, fontsize=7, color=INK)
ax.set_xlabel(f"PC1 ({ev[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)"); ax.set_zlabel(f"PC3 ({ev[2]:.1f}%)")
ax.legend(loc="upper left", fontsize=8, frameon=False)
for i, (a, b) in enumerate([("PC1", "PC2"), ("PC1", "PC3")]):
    ax2 = fig.add_subplot(1, 3, i + 2)
    ax2.axhline(0, color=GRID, lw=0.8, zorder=0); ax2.axvline(0, color=GRID, lw=0.8, zorder=0)
    for lab, (c, mk, nm) in STY.items():
        s = sc[sc.label == lab]; ax2.scatter(s[a], s[b], c=c, marker=mk, s=42, edgecolors="white", linewidths=0.8, label=nm)
    for k, v in LABEL.items():
        if k in sc.index:
            ax2.annotate(v, (sc.loc[k, a], sc.loc[k, b]), xytext=OFF.get(k, (4, 3)), textcoords="offset points", fontsize=7, color=INK)
    ax2.set_xlabel(f"{a} ({ev[int(a[-1]) - 1]:.1f}%)"); ax2.set_ylabel(f"{b} ({ev[int(b[-1]) - 1]:.1f}%)")
fig.suptitle(f"PCA of the {len(fams)} RF→Elastic Net [α = 0.6] gene families ({TITLES.get(tag, tag)})", fontsize=10, color=INK)
fig.text(0.5, 0.01, "Centred, unscaled 0/1 PCA (= R prcomp defaults), all 46 species. Species with identical profiles plot on the same point.",
         ha="center", fontsize=7.5, color=INK2)
fig.subplots_adjust(left=0.02, right=0.98, wspace=0.32, bottom=0.14, top=0.9)
fig.savefig(f"pca_{tag}.png", dpi=200); plt.close(fig)

summary = dict(selection_file=SELECTION, n_families=len(fams), var_explained_PC1_PC2_PC3=[round(x, 1) for x in ev],
               MEM25_rank_closest_saltwater_to_fresh_centroid=f"{list(d.index).index('CP_MEM25') + 1}/{len(d)}",
               closest_saltwater=d.index[0])
json.dump(summary, open(f"pca_summary_{tag}.json", "w"), indent=2)
print(json.dumps(summary, indent=2))
print(f"Wrote pca_{tag}.png, pca_scores_{tag}.tsv, saltwater_distance_to_fresh_{tag}.tsv, pca_summary_{tag}.json in {os.getcwd()}")
