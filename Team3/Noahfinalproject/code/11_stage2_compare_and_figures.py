#!/usr/bin/env python
"""Step 11 (Stage 2, part 3): compare the RF -> Enet[0.6] selections with the authors' 138 families and make figures.
  - overlap / Jaccard / hypergeometric test of each selected set vs the authors' 138 (SupData 7) and vs Stage-1 top-20
  - direction (Enet sign) agreement with SupData 7 Marine/Freshwater, and coefficient correlation on shared families
  - the paper's MEM25 statistic re-computed on our selected set (authors: 32/44 marine, 75/94 freshwater)
  - provisional annotation + MEM25 gene IDs for the PRIMARY selected set (same parser as Stage-1 step 06)
  - Fig.3-style PCA of the PRIMARY and the all46 selections; alpha-grid figure; accuracy summary figure
Output: results/11_stage2_comparison/*
"""
import re, json, collections
import numpy as np, pandas as pd
from scipy.stats import hypergeom, spearmanr
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
E = f"{P}/results/10_enet"; IN = f"{P}/results/09_stage2_inputs"; OUT = f"{P}/results/11_stage2_comparison"
XL = f"{P}/data/raw/supplementary/41467_2026_68287_MOESM3_ESM.xlsx"
B = pd.read_csv(f"{P}/data/processed/presence_absence_46species.tsv.gz", sep="\t", index_col=0)
md = pd.read_csv(f"{P}/data/processed/species_metadata.tsv", sep="\t").set_index("matrix_column").loc[B.index]
s7 = pd.read_excel(XL, "S7", header=1); s7.columns = ["Orthogroup", "auth_coef", "auth_class", "auth_MEM25_genes"]
a138 = set(s7.Orthogroup)
st1 = pd.read_csv(f"{P}/results/05_rf/feature_importance_all.tsv", sep="\t")
top20 = set(st1.Orthogroup.head(json.load(open(f"{P}/results/05_rf/run_summary.json"))["K_star"]))
RUNS = ["chl36__ours_top3006", "chl36__authors_RF3006", "all46__ours_top3006", "all46__authors_RF3006",
        "sg45__ours_top3006", "sg45__authors_RF3006"]
PRIMARY = RUNS[0]
sel = {r: pd.read_csv(f"{E}/enet_selected_{r}.tsv", sep="\t") for r in RUNS}
lines = []

# ---------------- overlaps ----------------
sg = md.index[md.species_group_label.isin(["fresh_water", "sea_water", "outgroup"])]
sec = pd.read_csv(f"{P}/results/05_rf/secondary_45sp_3class_importance.tsv", sep="\t").sort_values("importance_MDI", ascending=False)
def universe(design):
    sp = {"chl36": md.index[md.is_chlorophyta], "all46": md.index, "sg45": sg}[design]
    X = B.loc[sp]; return set(X.columns[(X.sum(0) > 0) & (X.sum(0) < len(sp))])
pre = {"ours_top3006": {**{d: set(open(f"{IN}/preselect_{d}_ours_top3006.txt").read().split()) for d in ["chl36", "all46"]},
                        "sg45": set(sec.Orthogroup.head(3006))},
       "authors_RF3006": set(open(f"{IN}/preselect_authors_RF3006.txt").read().split())}
rows = []
for r in RUNS:
    d, inp = r.split("__"); S = set(sel[r].Orthogroup)
    inp_set = pre[inp][d] if inp == "ours_top3006" else pre[inp]
    for ref_name, ref in [("authors_138", a138), ("stage1_RF_top20", top20)]:
        for uname, U in [("input_list", inp_set), ("informative_OGs", universe(d))]:
            refU = ref & U; ov = len(S & refU)
            rows.append(dict(run=r, reference=ref_name, universe=uname, N=len(U), n_selected=len(S), n_ref_in_universe=len(refU),
                             overlap=ov, jaccard=round(ov / len(S | ref), 3), expected=round(len(S) * len(refU) / len(U), 2),
                             hypergeom_p=hypergeom.sf(ov - 1, len(U), len(refU), len(S))))
ov = pd.DataFrame(rows); ov.to_csv(f"{OUT}/overlap_stage2_vs_reference_sets.tsv", sep="\t", index=False)

# ---------------- directions / coefficients ----------------
dirrows = []
for r in RUNS:
    m = sel[r].merge(s7, on="Orthogroup")
    agree = (m.direction == m.auth_class.str.lower().map({"marine": "saltwater", "freshwater": "freshwater"}))
    rho = spearmanr(m.coef, m.auth_coef).correlation if len(m) > 2 else np.nan
    dirrows.append(dict(run=r, n_shared_with_138=len(m), direction_agree=int(agree.sum()), spearman_coef_vs_authors=round(rho, 3)))
    m.assign(direction_agrees=agree).to_csv(f"{OUT}/shared_with_authors138_{r}.tsv", sep="\t", index=False)
dr = pd.DataFrame(dirrows); dr.to_csv(f"{OUT}/direction_agreement.tsv", sep="\t", index=False)

# ---------------- MEM25 / C. primus statistic ----------------
memrows = []
for r in RUNS + ["authors_138"]:
    t = s7.assign(direction=s7.auth_class.str.lower().map({"marine": "saltwater", "freshwater": "freshwater"})) if r == "authors_138" else sel[r]
    for dname in ["saltwater", "freshwater"]:
        f = t.Orthogroup[t.direction == dname]
        memrows.append(dict(set=r, direction=dname, n_families=len(f), present_in_MEM25=int(B.loc["CP_MEM25", f].sum()),
                            present_in_C_primus=int(B.loc["Chloropicon_primus", f].sum())))
mem = pd.DataFrame(memrows); mem.to_csv(f"{OUT}/MEM25_presence_stats.tsv", sep="\t", index=False)

# ---------------- provisional annotation of PRIMARY set (parser copied from step 06) ----------------
desc_sp = {13, 20, 21, 26, 31, 33, 44}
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
    if v.startswith("jgi|"): v = re.sub(r"^NSC_\d+-R\d+_?", "", v.split("|")[-1])
    v = re.sub(r"\s*\[[^\]]*\]\s*$", "", v)
    v = re.sub(r"^[A-Za-z]{1,4}_?\d+(\.\d+)?[\s_\-]*", "", v)
    v = re.sub(r"[_\-]+", " ", v)
    v = re.sub(r",?\s*partial\s*$", "", v, flags=re.I)
    v = re.sub(r"\b[A-Z0-9]+_[A-Za-z0-9]+\b", "", v)
    return re.sub(r"\s+", " ", v).strip(" ,")
bad = re.compile(r"hypothetical|predicted protein|uncharacteri[sz]ed|unnamed|unknown|^\S*$", re.I)
chl = md.index[md.is_chlorophyta]; ysal = md.loc[chl, "y_salt"].values
ann = []
for og in sel[PRIMARY].Orthogroup:
    descs, mem_g = [], []
    for line in open(f"{RAW}/Orthogroup_Sequences/{og}.fa"):
        if line.startswith(">"):
            g = norm(line[1:])
            if id2sp.get(g) == 42: mem_g.append(g)
            if g in id2full:
                dsc = clean(id2full[g])
                if not bad.search(dsc): descs.append(dsc.lower())
    top = collections.Counter(descs).most_common(1)
    x = B.loc[chl, og].values
    ann.append(dict(Orthogroup=og, prev_salt=round(x[ysal == 1].mean(), 2), prev_fresh=round(x[ysal == 0].mean(), 2),
                    provisional_annotation=top[0][0] if top else "no informative description",
                    n_supporting=top[0][1] if top else 0, MEM25_genes=",".join(mem_g)))
pa = sel[PRIMARY].merge(pd.DataFrame(ann), on="Orthogroup").merge(s7[["Orthogroup", "auth_coef", "auth_class"]], on="Orthogroup", how="left")
pa["stage1_rank"] = pa.Orthogroup.map(dict(zip(st1.Orthogroup, st1["rank"])))
pa["in_stage1_top20"] = pa.Orthogroup.isin(top20)
pa.to_csv(f"{OUT}/primary_selected_families_annotated.tsv", sep="\t", index=False)

# ---------------- figures ----------------
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False})
STY = {"fresh": ("#257de0", "o", "Freshwater"), "salt": ("#f47230", "^", "Saltwater"), "outgroup": ("#00b894", "s", "Outgroup")}
LABEL = {"CP_MEM25": "MEM25", "Dunaliella_salina": "D. salina", "Arabidopsis_thaliana": "A. thaliana",
         "Oryza_sativa": "O. sativa", "FACHB-9": "FACHB-9", "Chloropicon_primus": "C. primus"}
OFF = {"Oryza_sativa": (4, -10)}
def run_pca(fams, tag, title):
    X = B[list(fams)].values.astype(float)
    pca = PCA(n_components=3).fit(X); Z = pca.transform(X); ev = pca.explained_variance_ratio_ * 100
    sc = pd.DataFrame(Z, index=B.index, columns=["PC1", "PC2", "PC3"]); sc["label"] = md.label_used
    sc.to_csv(f"{OUT}/pca_scores_{tag}.tsv", sep="\t")
    fc = sc.loc[sc.label == "fresh", ["PC1", "PC2", "PC3"]].mean()
    d = sc[sc.label == "salt"].copy(); d["dist_to_fresh_centroid_PC123"] = np.sqrt(((d[["PC1", "PC2", "PC3"]] - fc) ** 2).sum(1))
    d = d.sort_values("dist_to_fresh_centroid_PC123"); d.to_csv(f"{OUT}/saltwater_distance_to_fresh_{tag}.tsv", sep="\t")
    fig = plt.figure(figsize=(15, 5)); ax = fig.add_subplot(1, 3, 1, projection="3d")
    for lab, (c, mk, nm) in STY.items():
        s = sc[sc.label == lab]; ax.scatter(s.PC1, s.PC2, s.PC3, c=c, marker=mk, s=40, edgecolors="white", linewidths=0.8, label=nm, depthshade=False)
    for k, v in LABEL.items():
        if k != "Oryza_sativa": ax.text(sc.loc[k, "PC1"], sc.loc[k, "PC2"], sc.loc[k, "PC3"], " " + v, fontsize=7, color=INK)
    ax.set_xlabel(f"PC1 ({ev[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({ev[1]:.1f}%)"); ax.set_zlabel(f"PC3 ({ev[2]:.1f}%)")
    ax.legend(loc="upper left", fontsize=8, frameon=False)
    for i, (a, b) in enumerate([("PC1", "PC2"), ("PC1", "PC3")]):
        ax2 = fig.add_subplot(1, 3, i + 2); ax2.axhline(0, color=GRID, lw=0.8, zorder=0); ax2.axvline(0, color=GRID, lw=0.8, zorder=0)
        for lab, (c, mk, nm) in STY.items():
            s = sc[sc.label == lab]; ax2.scatter(s[a], s[b], c=c, marker=mk, s=42, edgecolors="white", linewidths=0.8, label=nm)
        for k, v in LABEL.items(): ax2.annotate(v, (sc.loc[k, a], sc.loc[k, b]), xytext=OFF.get(k, (4, 3)), textcoords="offset points", fontsize=7, color=INK)
        ax2.set_xlabel(f"{a} ({ev[int(a[-1])-1]:.1f}%)"); ax2.set_ylabel(f"{b} ({ev[int(b[-1])-1]:.1f}%)")
    fig.suptitle(title, fontsize=10, color=INK)
    fig.text(0.5, 0.01, "Centred, unscaled 0/1 PCA (= R prcomp defaults), all 46 species. Species with identical profiles plot on the same point.",
             ha="center", fontsize=7.5, color=INK2)
    fig.subplots_adjust(left=0.02, right=0.98, wspace=0.32, bottom=0.14, top=0.9)
    fig.savefig(f"{OUT}/pca_{tag}.png", dpi=200); plt.close(fig)
    return dict(tag=tag, n_features=len(fams), var_explained=[round(x, 1) for x in ev],
                MEM25_rank_closest_saltwater_to_fresh_centroid=f"{list(d.index).index('CP_MEM25') + 1}/{len(d)}", closest_saltwater=d.index[0])
pcas = [run_pca(sel["sg45__ours_top3006"].Orthogroup, "stage2_sg45_3class", f"PCA of the {len(sel['sg45__ours_top3006'])} RF→Enet[0.6] families (45-species 3-class multinomial design)"),
        run_pca(sel[PRIMARY].Orthogroup, "stage2_primary_chl36", f"PCA of the {len(sel[PRIMARY])} RF→Enet[0.6] families (primary: 36 Chlorophyta, our RF top-3006)"),
        run_pca(sel["all46__ours_top3006"].Orthogroup, "stage2_all46", f"PCA of the {len(sel['all46__ours_top3006'])} RF→Enet[0.6] families (46-species design)")]

# alpha grid: 4 runs (validated categorical slots 1-4, light) + authors' published counts as a dark dashed reference
G = pd.read_csv(f"{E}/alpha_grid.tsv", sep="\t")
SER = [("chl36", "ours_top3006", "36 sp · our RF list", "#257de0", "o"), ("chl36", "authors_RF3006", "36 sp · authors' RF list", "#f47230", "^"),
       ("all46", "ours_top3006", "46 sp · our RF list", "#00b894", "s"), ("all46", "authors_RF3006", "46 sp · authors' RF list", "#f2a600", "D"),
       ("sg45", "ours_top3006", "45 sp 3-class · our RF list", "#ee7fac", "v"), ("sg45", "authors_RF3006", "45 sp 3-class · authors' RF list", "#008a17", "P")]
fig, ax = plt.subplots(figsize=(7.2, 4.2))
for d, inp, nm, c, mk in SER:
    g = G[(G.design == d) & (G.input == inp)].sort_values("alpha")
    ax.plot(g.alpha, g.n_selected_avgcurve, color=c, lw=2, marker=mk, ms=6, mec="white", mew=1, label=nm)
ga = G.drop_duplicates("alpha").sort_values("alpha")
ax.plot(ga.alpha, ga.authors_n, color=INK, lw=1.5, ls="--", marker="x", ms=6, label="Authors (model_result.txt)")
ax.annotate("authors: 138 at α = 0.6", (0.6, 138), xytext=(8, 10), textcoords="offset points", fontsize=7.5, color=INK)
ax.set_yscale("log"); ax.set_yticks([5, 10, 20, 50, 100, 200, 500]); ax.set_yticklabels(["5", "10", "20", "50", "100", "200", "500"])
ax.axvline(0.6, color=GRID, lw=1, zorder=0)
ax.set_xlabel("Elastic-Net alpha (glmnet mixing; 1 = lasso)"); ax.set_ylabel("Gene families selected (λ.min, averaged CV; log scale)")
ax.set_title("RF pre-selection → Elastic Net: number of families selected vs alpha", fontsize=10)
ax.set_xlim(0.05, 0.95); ax.grid(axis="y", color="#eeeeee"); ax.legend(fontsize=7.5, frameon=False, loc="lower left")
fig.tight_layout(); fig.savefig(f"{OUT}/alpha_grid_counts.png", dpi=200); plt.close(fig)

# accuracy summary (one measure -> one hue; honest vs optimistic stated in the label text)
ns = pd.read_csv(f"{E}/nested_cv_summary.tsv", sep="\t").set_index("design")
oc = pd.read_csv(f"{E}/optimistic_cv_fixed_lists.tsv", sep="\t")
s1 = json.load(open(f"{P}/results/05_rf/run_summary.json"))
acc = [("Stage 1 RF, all features (nested)", s1["cv_acc_mean"]),
       ("Stage 1 RF, top-20 (nested)", pd.read_csv(f"{P}/results/05_rf/cv_topK_curve.tsv", sep="\t").set_index("K").loc[20, "acc_mean"]
        if "acc_mean" in pd.read_csv(f"{P}/results/05_rf/cv_topK_curve.tsv", sep="\t").columns else np.nan),
       ("RF→Enet, 36 sp (nested)", ns.loc["chl36", "acc"]), ("RF→Enet, 46 sp (nested)", ns.loc["all46", "acc"])]
for _, r in oc.iterrows():
    dn = {"chl36": "36 sp", "all46": "46 sp", "sg45": "45 sp 3-class"}[r.design]
    acc.append((f"Enet on fixed {'our final list' if r.feature_list == 'ours_final' else 'authors 138'}, {dn} (optimistic)", r.acc))
acc.append(("Authors RF+Enet[0.6] (reported)", 0.97)); acc.append(("Authors RF only (reported)", 0.862))
A = pd.DataFrame(acc, columns=["model", "accuracy"]); A.to_csv(f"{OUT}/accuracy_comparison.tsv", sep="\t", index=False)
A = A.dropna().iloc[::-1]
fig, ax = plt.subplots(figsize=(7.6, 4.8))
ax.set_axisbelow(True); ax.grid(axis="x", color="#eeeeee")
ax.hlines(range(len(A)), 0.8, A.accuracy, color="#e6e6e6", lw=1)
ax.scatter(A.accuracy, range(len(A)), color="#257de0", s=48, edgecolors="white", linewidths=1, zorder=3)
for i, v in enumerate(A.accuracy): ax.annotate(f"{v:.3f}", (v, i), xytext=(7, 0), textcoords="offset points", va="center", fontsize=7.5, color=INK)
ax.set_yticks(range(len(A))); ax.set_yticklabels(A.model)
ax.set_xlim(0.8, 1.01); ax.set_xlabel("Cross-validated accuracy (axis starts at 0.8)")
ax.set_title("Nested (selection inside folds) vs optimistic (fixed list) vs reported", fontsize=10, loc="right")
fig.tight_layout(); fig.savefig(f"{OUT}/accuracy_comparison.png", dpi=200); plt.close(fig)

summ = dict(overlap_vs_authors138=ov[(ov.reference == "authors_138") & (ov.universe == "input_list")][["run", "n_selected", "overlap", "jaccard", "expected", "hypergeom_p"]].to_dict("records"),
            direction=dr.to_dict("records"), MEM25=mem.to_dict("records"), pca=pcas)
json.dump(summ, open(f"{OUT}/step11_summary.json", "w"), indent=2, default=float)
print(ov.to_string(index=False)); print(dr.to_string(index=False)); print(mem.to_string(index=False)); print(json.dumps(pcas, indent=1))
print(A.iloc[::-1].to_string(index=False))
