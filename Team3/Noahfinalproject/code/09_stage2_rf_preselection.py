#!/usr/bin/env python
"""Step 09 (Stage 2, part 1): Random-Forest PRE-SELECTION sets that feed the Elastic Net (step 10).

Two sample designs (docs/DECISIONS_STAGE2.md E2, E4):
  chl36 : 36 Chlorophyta, label = Supplementary Data 4 (13 salt / 23 fresh)      -> same samples as Stage 1 (primary)
  all46 : all 46 species, label = the authors' own 0/1 'species' row in surSigExp-all.txt (17 salt / 29 fresh)
          -> the authors' apparent design (fold-size arithmetic of model_result.txt fits n=45/46, not 36)

Pre-selection = top K_PRE = 3006 families by RF importance (MDI), the size of the authors' RF-only set (E3).
  chl36 full-data ranking: re-used unchanged from Stage 1 (results/05_rf/feature_importance_all.tsv).
  all46 full-data ranking: new, same recipe as Stage 1 (5 seeds x 2000 trees, mean MDI).
For honest (nested) evaluation of the 2-stage pipeline, the RF ranking is ALSO recomputed inside every training
fold of a 5-fold x 10-repeat stratified CV (seed 42; for chl36 the splits are identical to Stage 1).

Outputs: results/09_stage2_inputs/
  labels_<design>.tsv                      species, y_salt
  feature_importance_all46.tsv             full-data RF ranking for all46
  preselect_<design>_ours_top3006.txt      full-data pre-selection (one OG per line, ranked)
  preselect_authors_RF3006.txt             authors' RF-only list (model_result.txt)
  authors_RF_Enet0.6_138.txt               authors' final list (model_result.txt == SupData 7)
  outer_folds_<design>.tsv                 fold_id, repeat, fold, species, role (train/test)
  fold_top3006_<design>.tsv.gz             fold_id, rank, Orthogroup  (ranking from that fold's training species only)
  step09_summary.json
"""
import sys, json, time
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import RepeatedStratifiedKFold

P = "/projects/intro2gds/I2GDS2026/Team3/Noah/finalproject"
OUT = f"{P}/results/09_stage2_inputs"
FIG3 = f"{P}/data/raw/supplementary/source_data/8-Source_Data_and_code/Fig3_data_and_code"
NJ = int(sys.argv[1]) if len(sys.argv) > 1 else 8
K_PRE = 3006
RF_FOLD = dict(n_estimators=1000, max_features="sqrt", class_weight="balanced")   # = Stage 1 D6
T0 = time.time()
def log(m): print(f"[{time.time()-T0:8.1f}s] {m}", flush=True)

B = pd.read_csv(f"{P}/data/processed/presence_absence_46species.tsv.gz", sep="\t", index_col=0)
md = pd.read_csv(f"{P}/data/processed/species_metadata.tsv", sep="\t").set_index("matrix_column").loc[B.index]
designs = {"chl36": (md.index[md.is_chlorophyta], md.loc[md.is_chlorophyta, "y_salt"]),
           "all46": (md.index, md.matrix_species_row)}

mr = pd.read_csv(f"{FIG3}/model_result.txt", sep="\t")
gl = {r.Model.strip(): r.Gene.strip('"').split(",") for _, r in mr.iterrows()}
open(f"{OUT}/preselect_authors_RF3006.txt", "w").write("\n".join(gl["RandomForest"]) + "\n")
open(f"{OUT}/authors_RF_Enet0.6_138.txt", "w").write("\n".join(gl["RandomForest + Enet[0.6]"]) + "\n")

summary = {"K_PRE": K_PRE, "rf_fold_params": RF_FOLD}
for d, (sp, y) in designs.items():
    X = B.loc[sp]; y = y.astype(int)
    pd.DataFrame({"species": sp, "y_salt": y.values}).to_csv(f"{OUT}/labels_{d}.tsv", sep="\t", index=False)
    inf = X.columns[(X.sum(0) > 0) & (X.sum(0) < len(sp))]          # drop zero-variance OGs (Stage 1 D5)
    X = X[inf]; Xv = X.values; yv = y.values
    log(f"{d}: n={len(sp)} (salt={yv.sum()}, fresh={len(yv)-yv.sum()}), informative OGs={len(inf)}")

    # ---- full-data ranking ----
    if d == "chl36":
        fi = pd.read_csv(f"{P}/results/05_rf/feature_importance_all.tsv", sep="\t")
        assert set(fi.Orthogroup) == set(inf), "Stage-1 universe mismatch"
    else:
        imp = np.zeros(len(inf))
        for s in range(5):
            rf = RandomForestClassifier(n_estimators=2000, max_features="sqrt", class_weight="balanced",
                                        random_state=1000 + s, n_jobs=NJ).fit(Xv, yv)
            imp += rf.feature_importances_ / 5
        ps, pf = Xv[yv == 1].mean(0), Xv[yv == 0].mean(0)
        fi = pd.DataFrame({"Orthogroup": inf, "importance_MDI": imp, "prev_salt": ps, "prev_fresh": pf,
                           "direction": np.where(ps > pf, "saltwater", "freshwater")})
        fi = fi.sort_values("importance_MDI", ascending=False, kind="mergesort").reset_index(drop=True)
        fi.insert(0, "rank", np.arange(1, len(fi) + 1))
        fi.to_csv(f"{OUT}/feature_importance_all46.tsv", sep="\t", index=False)
        log(f"{d}: full-data RF ranking done; OOB-free 5x2000 trees")
    top = fi.Orthogroup.head(K_PRE).tolist()
    open(f"{OUT}/preselect_{d}_ours_top3006.txt", "w").write("\n".join(top) + "\n")
    n_pos_imp = int((fi.importance_MDI > 0).sum())

    # ---- fold-wise rankings for nested CV ----
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)
    frows, trows = [], []
    for fid, (tr, te) in enumerate(cv.split(Xv, yv)):
        rep, fo = divmod(fid, 5)
        rf = RandomForestClassifier(**RF_FOLD, random_state=42 + fid, n_jobs=NJ).fit(Xv[tr], yv[tr])
        order = np.argsort(-rf.feature_importances_, kind="mergesort")[:K_PRE]
        trows.append(pd.DataFrame({"fold_id": fid, "rank": np.arange(1, K_PRE + 1), "Orthogroup": inf[order]}))
        frows += [dict(fold_id=fid, repeat=rep, fold=fo, species=sp[i], role="train") for i in tr]
        frows += [dict(fold_id=fid, repeat=rep, fold=fo, species=sp[i], role="test") for i in te]
        if fo == 4: log(f"{d}: CV repeat {rep+1}/10 rankings done")
    pd.DataFrame(frows).to_csv(f"{OUT}/outer_folds_{d}.tsv", sep="\t", index=False)
    pd.concat(trows).to_csv(f"{OUT}/fold_top3006_{d}.tsv.gz", sep="\t", index=False)
    a3006 = set(gl["RandomForest"]); a138 = set(gl["RandomForest + Enet[0.6]"])
    summary[d] = dict(n=len(sp), n_salt=int(yv.sum()), n_informative=len(inf), n_with_positive_importance=n_pos_imp,
                      overlap_top3006_with_authors_RF3006=len(set(top) & a3006),
                      authors_138_in_our_top3006=len(set(top) & a138))
    log(f"{d}: {summary[d]}")

summary["runtime_s"] = round(time.time() - T0, 1)
json.dump(summary, open(f"{OUT}/step09_summary.json", "w"), indent=2)
log("DONE " + json.dumps(summary))
