# Reproducing Yamagishi et al. 2020 from the deposited *Neochlamydia* S13 genome

A self-contained, ARC-compatible pipeline that reproduces the assembly-level
analyses of

> Yamagishi J, Hayashida K, Matsuo J, Okubo T, Kuroda M, Nagai H, Sekizuka T,
> Yamaguchi H, Sugimoto C. 2020. "Complete genome and bimodal genomic structure
> of the amoebal symbiont *Neochlamydia* strain S13 revealed by ultra-long reads
> obtained from MinION." *J Hum Genet* 65:41–48.
> https://doi.org/10.1038/s10038-019-0684-3 (PMID 31723216)

from data anyone can download, and says plainly what it cannot reproduce.

ALS 5224 — Introduction to Genomic Data Science, Fall 2026
Virginia Tech · Advanced Research Computing (TinkerCliffs)

> **Reviewers: start at [`REVIEWERS.md`](REVIEWERS.md).** It has the run steps
> and the table of results to match. Example output to compare against is in
> [`example_output/`](example_output/).

---

## 1. What this repository is, and what it is not

This is the **replication arm** of a larger project. It is the arm given to
outside reviewers on purpose: every result in it has a published number to be
checked against, so a wrong run has somewhere to show up.

**In this repository:**

| Module | Reproduces |
|---|---|
| 20 | the paper's own MiGAP annotation, recovered from the 307-page PDF supplement |
| 25 | the identifier crosswalk between that annotation and the deposited records **[GATE]** |
| 28 | the crosswalk figure documenting the offset |
| 30 | Table 2 — genome statistics and completeness |
| 35 | Fig. 2 — draft-versus-complete redundancy |
| 40, 45 | harmonised proteomes and the Pfam domain scan |
| 65 | Fig. 4 — the 14-gene tandem F-box array and its domain architecture |

### How the modules connect

```mermaid
flowchart TD
    PDF["Paper supplement PDF<br/>(copied from the class ARC folder)"] --> M20
    M10["10 · fetch genomes and annotations<br/>from INSDC (login node)"] --> M25
    M20["20 · recover the paper's annotation<br/>GATE: CDS 2,003 + 172 must match Table 2"] --> M25
    M25["25 · ID crosswalk by coordinate<br/>GATE: one-to-one, offset pattern checked"]
    M25 --> M40["40 · proteomes from the<br/>deposited records"]
    M40 --> M45["45 · Pfam domain scan<br/>GATE: 5/5 LRR positive controls"]
    M45 --> M65["65 · Fig. 4: F-box cluster<br/>architecture"]
    M10 --> M30["30 · Table 2: genome statistics<br/>checked against the paper"]
    M10 --> M35["35 · Fig. 2: draft vs. complete<br/>dot plot"]
    CFG["config/verification/<br/>(committed evidence)"] --> M28["28 · crosswalk figure"]
```

A GATE exits non-zero on failure, which stops everything downstream of it.

**Not in this repository:** orthology, the out-of-clade/HGT screen,
phylogenetics, the expression layers, the 16S amplicon work, and the
cross-layer integration. Those extend past the paper, so there is no published
result to check them against. They live in the full project.

**Not reproducible by anyone, stated rather than worked around:** anything
needing the raw PacBio or MinION reads. They were never deposited. The genome's
assembly structure is reported here as the original authors' finding, and
nothing in this pipeline validates it independently.

**Not claimed:** that any gene causes anything. The F-box array is a candidate
for involvement in the host–symbiont interaction. A domain call is a structural
prediction, not a function.

---

## 2. The identifier problem — read this before using any gene ID

Two ID namespaces both refer to *Neochlamydia* S13 genes, and they disagree:

| Namespace | Example | Where it appears |
|---|---|---|
| `NCS13_1_####.1` | `NCS13_1_0051.1` | the 2020 paper's text and figures, and its annotation supplement |
| `NCS13_1_####` | `NCS13_1_0050` | the deposited records AP017977.1 / AP017978.1 |

**They are offset by one on chromosome 1:**

```
paper NCS13_1_N   ==   INSDC NCS13_1_(N-1)     for N >= 0002
paper NCS13_1_0001 ==  INSDC NCS13_1_2002      (a CDS spanning the circular junction)
```

The failure is silent. INSDC `NCS13_1_0051` is annotated "F-box only protein
11", so looking up the paper's identifier in the deposited proteome returns a
plausible-looking wrong gene and no error.

`scripts/25_build_id_crosswalk.py` derives the mapping **from coordinates, not
from the arithmetic offset**, and fails loudly if it is not one-to-one. Nothing
downstream may use an identifier that has not passed through it. Do not
hard-code `-1` anywhere.

---

## 3. Quick start

```bash
# On a TinkerCliffs login node
git clone https://github.com/LiLabAtVT/I2GDS2026.git
cd I2GDS2026/FinalIndividualProject/Elowen_Cox

# 1. Fill in the three required settings (Slurm account, project dir, scratch dir)
cp config/arc.example.yaml config/arc.yaml
$EDITOR config/arc.yaml          # every REQUIRED_USER_SETTING must be replaced

# 2. Supply the one restricted supplement (see resources/manual_inputs/README.md).
#    Class members: copy it from the class project folder on ARC.
cp "/projects/intro2gds/I2GDS2026/Team3/Elowen Final Project/10038_2019_684_MOESM1_ESM.pdf" resources/manual_inputs/

# 3. Verify the environment before anything else
bash scripts/00_check_environment.sh

# 4. Fetch reference data (login node, ~15 min, needs internet)
bash scripts/10_fetch_reference_data.sh

# 5. Dry-run the workflow
bash scripts/run_workflow.sh -n

# 6. Gates first, then the replication set
bash scripts/run_workflow.sh gates_only
bash scripts/run_workflow.sh replication
```

**Or just `bash run.sh`.** It does steps 3 to 6 in order — environment check,
fetch, dry run, gates, replication — and prints every module's own verdict at
the end. Before fetching or computing anything it checks that `config/arc.yaml`
is filled in, that the supplement PDF is where it needs to be, and that your
scratch directory is writable, reporting every problem at once rather than one
per attempt. `bash run.sh --gates-only` stops after the gates;
`bash run.sh --dry-run` resolves the DAG and computes nothing. Steps 1 and 2 are
still yours: only you can fill in your Slurm account, and the supplement PDF is
copied from the class ARC folder with the `cp` line in step 2 (anyone outside
the class fetches it from the DOI instead; see `resources/manual_inputs/README.md`).

`run_workflow.sh` loads the pinned snakemake version from `config/modules.yaml`,
renders the Slurm profile if a fresh clone has not got one, and passes every
argument through to snakemake. Use it instead of calling snakemake directly:
`module load` does not survive a new shell.

**Never run analysis steps on the login node.** `00_check_environment.sh` and
`10_fetch_reference_data.sh` are the only scripts meant to run there, because
they are short and I/O-bound.

### What a correct run produces

`bash run.sh` takes about an hour from a fresh clone (measured 2026-12-01:
58 minutes, about 45 of them the Pfam scan as a 16-core Slurm job). It ends by
printing every module's `RESULT:` line. These are the values to match; the full
table is in [`REVIEWERS.md`](REVIEWERS.md) and example files are in
[`example_output/`](example_output/).

| Module | Expected |
|---|---|
| 20 | 2,175 CDS (2,003 chr1 + 172 chr2), all unique, `RESULT: PASSED` |
| 25 | chr1 offset −1 for 2,001 genes, chr2 offset 0 for 172, one origin-spanning CDS, `RESULT: PASSED` |
| 30 | complete genome 2,817,974 bp, N50 2,586,667, GC 38.0%; deposited draft 1,342 contigs, 3,187,074 bp; `RESULT: PASSED` |
| 35 | 1,332 of 1,342 draft contigs (99.3%) align to the closed genome; `RESULT: PASSED` |
| 45 | 5/5 positive controls LRR-positive; 14/14 cluster genes F-box, 0 LRR, 0 WD40; `RESULT: PASSED` |
| 65 | F-box 14/14, LRR 0/14, WD40 0/14, matching Fig. 4; `RESULT: PASSED` |

![The identifier offset between the paper and the deposited genome](example_output/fig_identifier_crosswalk.png)

![Fig. 4 reproduced: the 14-gene F-box cluster and its domain evidence](example_output/fig_fbox_cluster_architecture.png)

`scripts/99_selftest.sh` runs every module in this repository independently into
a sandbox, including its skip path and its negative controls, and collects all
failures instead of stopping at the first. It is a development tool, not part of
the workflow.

---

## 4. How this pipeline is meant to fail

A pipeline that stops is a good outcome. A pipeline that produces a confident
wrong answer is the thing worth engineering against, so these guards exist:

| Where | Guard |
|---|---|
| 20 | Recovered CDS counts are checked against the paper's published Table 2 (2,003 + 172). A mismatch exits non-zero and stops the DAG. |
| 25 | The crosswalk is derived from coordinates, must be one-to-one, and the coordinate vectors are hashed (SHA-256) against a recorded profile. |
| 26 | A standalone re-verification of those hashes, runnable on its own. |
| 30 | Genome size, N50 and GC are checked against Table 2 (and the deposited draft against its recorded size). A mismatch exits 2. |
| 45 | All five proteins the paper itself calls LRR-bearing must come back LRR-bearing. If even one does not, the module exits 2 — an empty LRR column only means something if the search can find LRRs. |
| any | A module that skips writes a `# SKIPPED` marker as the first line of its own output. An empty file and a genuine null result must never look the same. |
| 07 | `07_check_output_contracts.py` checks that every output a rule declares is actually written by the script it runs. That mismatch has broken this pipeline three separate times. |
| 99 | The selftest feeds module 25 a corrupted coordinate table and asserts it is rejected with exit 2. |

If you can get any of these to pass something it should refuse, that is the most
useful thing you can tell us.

---

## 5. ARC notes (verified against docs.arc.vt.edu, 2026-11-12)

- Work happens in `/scratch/$USER/...`; retained results are copied to the
  project allocation. `$HOME` is **not** a working directory.
- `/scratch` has a hard **90-day** auto-delete, by file age. So **do not** use
  `rsync -t`/`-a`, `cp -p`, or `mv` when staging into scratch — they preserve
  source timestamps and can make a freshly staged file instantly eligible for
  deletion. Use plain `cp`, plain `rsync` without `-t`/`-a`, and
  `wget --no-use-server-timestamps`.
- Each cluster has its own scratch. Project storage is **not** backed up.
- Partition `normal_q`; QoS `tc_normal_base` (7 d), `tc_normal_long` (14 d),
  `tc_normal_short` (1 d, **2× usage factor**).
- Base AMD nodes: 128 cores, **243 GB usable** (not 256), selected with
  `--constraint=amd`.

See `docs/03_arc_guide.md` for job sizing and record-keeping.

---

## 6. Software

Versions are pinned to ARC site modules in `config/modules.yaml` rather than
solved by conda at install time. Nothing needs installing on TinkerCliffs:
each rule loads its own modules inside its Slurm job.

| Software | Version | Used by |
|---|---|---|
| snakemake | 8.27.0 (`snakemake/8.27.0-foss-2024a`) | the workflow |
| Python | ≥ 3.9, standard library only: the compute node's `python3` for 20, 25, 30, 40 and 45b; the Python 3.12.3 that comes with the matplotlib module for 28, 35 and 65 | all Python steps |
| HMMER | 3.4 (`HMMER/3.4-gompi-2023a`) | 45 |
| minimap2 | 2.28 (`minimap2/2.28-GCCcore-13.2.0`) | 35 |
| matplotlib | 3.9.2 (`matplotlib/3.9.2-gfbf-2024a`) | 28, 35, 65 |
| pdftotext (poppler) | system tool on TinkerCliffs, not a module; `00_check_environment.sh` reports its version | 20 |
| Pfam-A | class shared copy at `/projects/intro2gds/I2GDS2026/Team3/pfam/Pfam-A.hmm`; the release and md5 are printed at the top of the module 45 report | 45 |
| CheckM2 | optional, via conda (`workflow/envs/checkm2.yaml`) | 30 |

`config/modules.yaml` also pins tools used only by the full project
(OrthoFinder, IQ-TREE, BUSCO and others). This arm does not load them.

**Gap requiring conda or Apptainer:** CheckM2, which also needs a ~3 GB DIAMOND
database (`checkm2 database --download`, on a login node). Without it module 30
reports completeness as SKIPPED and continues; the rest of Table 2 still
reproduces. Note that the 2020 paper used **CheckM**, not CheckM2 — that
substitution is a documented published-method discrepancy, not an equivalence.

---

## 7. Documents

`docs/` carries the project's own records, each marked with a scope note where
it covers modules beyond this repository:

| File | What it is |
|---|---|
| `00_study_plan.md` | the question, the hypotheses, and what is reproduced vs. new vs. hypothesis |
| `03_arc_guide.md` | job sizing, pilot procedure, record-keeping |
| `04_qc_checklist.md` | Pass / Conditional / Fail criteria at every stage |
| `05_assumptions_register.md` | every assumption and every published-method discrepancy, numbered |
| `08_results_identifier_crosswalk.md` | the offset, how it was established, what it costs |
| `09_engineering_pitfalls.md` | the mistakes this pipeline has already made |
| `11_published_method_discrepancies.md` | where this pipeline departs from the paper, and why |
