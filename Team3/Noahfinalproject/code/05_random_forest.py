#!/usr/bin/env python
"""Step 05: Random Forest classification of saltwater vs freshwater Chlorophyta from orthogroup
presence/absence, and ranking of the most predictive gene families.

Input : authors' Fig3 matrix surSigExp-all.txt (verified identical to OrthoFinder deposit in step 03)
        data/processed/species_metadata.tsv (step 04)
Output: results/05_rf/*
See docs/DECISIONS.md for the rationale behind every parameter below.
"""
import json, time, sys
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, permutation_test_score
from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score

P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
FIG3 = f"{P}/data/raw/supplementary/source_data/8-Source_Data_and_code/Fig3_data_and_code"
OUT = f"{P}/results/05_rf"
SEED = 42
NJ = int(sys.argv[1]) if len(sys.argv) > 1 else -1
RF_PARAMS = dict(n_estimators=1000, max_features="sqrt", class_weight="balanced", n_jobs=NJ)
K_GRID = [5, 10, 20, 30, 40, 50, 100, 138, 150, 200, 250, 300, 400, 500, 750, 1000, 1500, 2000, 3006, 5000]
t0 = time.time()
def log(*a): print(f"[{time.time()-t0:7.1f}s]", *a, flush=True)

# ---------------- data ----------------
auth = pd.read_csv(f"{FIG3}/surSigExp-all.txt", sep="\t", index_col=0)
auth = auth.drop(index="species")                    # label-like row -> would leak the answer (DECISION D2)
B = (auth > 0).astype(np.int8)                       # presence/absence (DECISION D3)
B.T.to_csv(f"{P}/data/processed/presence_absence_46species.tsv.gz", sep="\t", compression="gzip")
md = pd.read_csv(f"{P}/data/processed/species_metadata.tsv", sep="\t").set_index("matrix_column")
chl = md[md.is_chlorophyta].index.tolist()
X_df = B[chl].T                                      # 36 x 39321
y = md.loc[chl, "y_salt"].values                     # 1 = saltwater
nsp = X_df.sum(0)
informative = nsp[(nsp > 0) & (nsp < len(chl))].index  # DECISION D5
X_df = X_df[informative]; X = X_df.values; feats = np.array(informative)
log(f"Chlorophyta n={len(chl)} (salt={y.sum()}, fresh={len(y)-y.sum()}); informative OGs={len(feats)} of {B.shape[0]}")

prev_salt = X[y == 1].mean(0); prev_fresh = X[y == 0].mean(0)

def rf(seed, **kw):
    p = dict(RF_PARAMS); p.update(kw); return RandomForestClassifier(random_state=seed, **p)

# ---------------- A+C: repeated stratified 5-fold CV, all features and nested top-K -------------
cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=SEED)
fold_rows, k_rows, pred_rows = [], [], []
topN_counts = pd.Series(0, index=feats, dtype=int); TOPN = 200
for f, (tr, te) in enumerate(cv.split(X, y)):
    m = rf(SEED + f).fit(X[tr], y[tr])
    p = m.predict_proba(X[te])[:, 1]; yh = (p >= 0.5).astype(int)
    fold_rows.append(dict(fold=f, repeat=f // 5, n_test=len(te), acc=accuracy_score(y[te], yh),
                          bal_acc=balanced_accuracy_score(y[te], yh),
                          auc=roc_auc_score(y[te], p) if len(set(y[te])) == 2 else np.nan))
    for i, pi in zip(te, p): pred_rows.append(dict(repeat=f // 5, species=chl[i], y_true=y[i], p_salt=pi))
    order = np.argsort(-m.feature_importances_)        # ranking from TRAINING fold only (no leakage)
    topN_counts[feats[order[:TOPN]]] += 1
    for K in K_GRID + [len(feats)]:
        idx = order[:K]
        mk = rf(SEED + f, n_estimators=500).fit(X[tr][:, idx], y[tr])
        pk = mk.predict_proba(X[te][:, idx])[:, 1]; yk = (pk >= 0.5).astype(int)
        k_rows.append(dict(fold=f, K=K, acc=accuracy_score(y[te], yk), bal_acc=balanced_accuracy_score(y[te], yk)))
    if f % 5 == 4: log(f"CV repeat {f//5+1}/10 done")
folds = pd.DataFrame(fold_rows); folds.to_csv(f"{OUT}/cv_folds_allfeatures.tsv", sep="\t", index=False)
preds = pd.DataFrame(pred_rows)
sp = preds.groupby("species").agg(y_true=("y_true", "first"), mean_p_salt=("p_salt", "mean"),
                                  frac_misclassified=("p_salt", lambda s: np.nan)).reset_index()
sp["frac_misclassified"] = preds.assign(err=((preds.p_salt >= .5).astype(int) != preds.y_true)).groupby("species").err.mean().values
sp.sort_values("frac_misclassified", ascending=False).to_csv(f"{OUT}/cv_species_predictions.tsv", sep="\t", index=False)
kc = pd.DataFrame(k_rows).groupby("K").agg(acc_mean=("acc", "mean"), acc_sd=("acc", "std"),
                                           bal_acc_mean=("bal_acc", "mean"), bal_acc_sd=("bal_acc", "std")).reset_index()
kc["bal_acc_se"] = kc.bal_acc_sd / np.sqrt(50)
kc.to_csv(f"{OUT}/cv_topK_curve.tsv", sep="\t", index=False)
best = kc.bal_acc_mean.max()
K_star = int(kc[kc.bal_acc_mean >= best - 1e-12].K.min())         # DECISION D8: smallest K reaching max mean bal. acc
K_1se = int(kc[kc.bal_acc_mean >= best - kc.loc[kc.bal_acc_mean.idxmax(), "bal_acc_se"]].K.min())
log(f"All-feature CV: acc={folds.acc.mean():.3f}±{folds.acc.std():.3f}, bal_acc={folds.bal_acc.mean():.3f}, AUC={folds.auc.mean():.3f}")
log(f"Top-K curve best mean bal_acc={best:.3f} at K*={K_star} (1-SE rule K={K_1se})")

# ---------------- B: final importance on all 36 species (5 seeds x 2000 trees) ----------------
imps, oobs, tops = [], [], []
for s in range(5):
    m = rf(SEED + 100 + s, n_estimators=2000, oob_score=True).fit(X, y)
    imps.append(m.feature_importances_); oobs.append(m.oob_score_)
imp = np.mean(imps, 0)
for s in range(5): tops.append(set(feats[np.argsort(-imps[s])[:K_star]]))
jac = [len(a & b) / len(a | b) for i, a in enumerate(tops) for b in tops[i + 1:]]
fi = pd.DataFrame(dict(Orthogroup=feats, importance_MDI=imp, importance_sd_across_seeds=np.std(imps, 0),
                       prev_salt=prev_salt.round(3), prev_fresh=prev_fresh.round(3),
                       n_salt_present=X[y == 1].sum(0), n_fresh_present=X[y == 0].sum(0),
                       cv_top200_frequency=(topN_counts[feats].values / 50).round(3)))
fi["direction"] = np.where(fi.prev_salt > fi.prev_fresh, "saltwater", np.where(fi.prev_salt < fi.prev_fresh, "freshwater", "none"))
fi = fi.sort_values("importance_MDI", ascending=False).reset_index(drop=True); fi.insert(0, "rank", fi.index + 1)
# presence in MEM25 and Chloropicon primus (paper reports these counts for its 138 features)
for sp_ in ["CP_MEM25", "Chloropicon_primus"]: fi[f"present_{sp_}"] = B.loc[fi.Orthogroup, sp_].values
fi.to_csv(f"{OUT}/feature_importance_all.tsv", sep="\t", index=False)
sel = fi.head(K_star); sel.to_csv(f"{OUT}/selected_gene_families_topK.tsv", sep="\t", index=False)
log(f"Final RF OOB acc={np.mean(oobs):.3f}; top-{K_star} Jaccard across seeds mean={np.mean(jac):.3f}")

# ---------------- permutation test (label shuffling) ----------------
score, perm_scores, pval = permutation_test_score(
    rf(SEED, n_estimators=500), X, y, cv=StratifiedKFold(5, shuffle=True, random_state=SEED),
    n_permutations=200, scoring="balanced_accuracy", random_state=SEED, n_jobs=1)
log(f"Permutation test: bal_acc={score:.3f}, null mean={perm_scores.mean():.3f}, p={pval:.4f}")

# ---------------- hyper-parameter sensitivity ----------------
hp = []
cv5 = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=SEED)
for cw in [None, "balanced"]:
    for mf in ["sqrt", "log2", 0.1]:
        a, b = [], []
        for f, (tr, te) in enumerate(cv5.split(X, y)):
            m = rf(SEED + f, class_weight=cw, max_features=mf, n_estimators=500).fit(X[tr], y[tr]); yh = m.predict(X[te])
            a.append(accuracy_score(y[te], yh)); b.append(balanced_accuracy_score(y[te], yh))
        hp.append(dict(class_weight=str(cw), max_features=str(mf), acc_mean=np.mean(a), bal_acc_mean=np.mean(b)))
pd.DataFrame(hp).to_csv(f"{OUT}/hyperparameter_sensitivity.tsv", sep="\t", index=False)
log("hyper-parameter sensitivity done")

# ---------------- secondary: authors' apparent design (45 species, 3 classes) ----------------
grp = pd.read_csv(f"{FIG3}/species_group.txt", sep="\t")
nk = {c.replace("-", ".").replace("/", "."): c for c in B.columns}
cols45 = [nk[s] for s in grp["sample"]]; y45 = grp["group"].values
X45df = B[cols45].T; n45 = X45df.sum(0); X45df = X45df.loc[:, (n45 > 0) & (n45 < len(cols45))]
X45 = X45df.values; f45 = np.array(X45df.columns)
a = []
for f, (tr, te) in enumerate(RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=SEED).split(X45, y45)):
    m = rf(SEED + f).fit(X45[tr], y45[tr]); a.append(accuracy_score(y45[te], m.predict(X45[te])))
m45 = rf(SEED, n_estimators=10000).fit(X45, y45)
fi45 = pd.DataFrame(dict(Orthogroup=f45, importance_MDI=m45.feature_importances_)).sort_values("importance_MDI", ascending=False)
fi45.to_csv(f"{OUT}/secondary_45sp_3class_importance.tsv", sep="\t", index=False)
ov = len(set(fi45.Orthogroup.head(K_star)) & set(sel.Orthogroup))
log(f"Secondary 45sp/3-class: CV acc={np.mean(a):.3f}; top-{K_star} overlap with primary = {ov}")

summary = dict(n_species=len(chl), n_salt=int(y.sum()), n_fresh=int(len(y) - y.sum()), n_OG_total=int(B.shape[0]),
               n_OG_informative=int(len(feats)), rf_params={k: str(v) for k, v in RF_PARAMS.items()},
               cv="RepeatedStratifiedKFold(5 splits x 10 repeats, seed 42)",
               cv_acc_mean=folds.acc.mean(), cv_acc_sd=folds.acc.std(), cv_bal_acc_mean=folds.bal_acc.mean(),
               cv_auc_mean=folds.auc.mean(), K_star=K_star, K_1se=K_1se, topK_best_bal_acc=best,
               final_oob_acc=float(np.mean(oobs)), topK_seed_jaccard_mean=float(np.mean(jac)),
               n_selected_saltwater=int((sel.direction == "saltwater").sum()),
               n_selected_freshwater=int((sel.direction == "freshwater").sum()),
               perm_test_bal_acc=score, perm_null_mean=float(perm_scores.mean()), perm_p=pval,
               secondary_45sp_3class_cv_acc=float(np.mean(a)), secondary_topK_overlap=ov,
               runtime_s=time.time() - t0)
json.dump(summary, open(f"{OUT}/run_summary.json", "w"), indent=2, default=float)
log("DONE", json.dumps(summary, default=float))
