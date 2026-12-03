# For the Thursday review team

**Repository:** `LiLabAtVT/I2GDS2026`, folder `FinalIndividualProject/Elowen_Cox`

Thank you for running this. What follows is everything you need, and what I
would most like to learn from you.

## What you are testing

Whether a stranger with a fresh clone can reproduce the published
*Neochlamydia* S13 analyses on ARC, and whether this pipeline's guards actually
stop a wrong answer from getting through. You are **not** being asked to judge
the biology.

## Before you start

1. A TinkerCliffs account with an allocation you can submit to.
2. The Yamagishi 2020 supplement PDF, `10038_2019_684_MOESM1_ESM.pdf`.
   **You do not need to download it.** A copy is in the class project folder
   on ARC, and the `cp` line in the run block below puts it where the pipeline
   expects it. It is a subscription work, so it is deliberately not in this
   repository (see `resources/manual_inputs/README.md`). Outside the class,
   fetch it from https://doi.org/10.1038/s10038-019-0684-3 (supplementary
   annotation); VT has access.
3. Nothing else. Genomes and annotations are fetched from INSDC by script 10.

## The run

```bash
git clone https://github.com/LiLabAtVT/I2GDS2026.git
cd I2GDS2026/FinalIndividualProject/Elowen_Cox
cp config/arc.example.yaml config/arc.yaml && $EDITOR config/arc.yaml
cp "/projects/intro2gds/I2GDS2026/Team3/Elowen Final Project/10038_2019_684_MOESM1_ESM.pdf" resources/manual_inputs/

bash run.sh
```

`run.sh` checks every input before it spends anything — config filled in,
supplement present, scratch writable — and reports all the problems at once if
any are missing. Then it runs the environment check, the INSDC fetch, a dry run,
the gates and the replication set, and finishes by printing the RESULT line of
every module report. `--gates-only` and `--dry-run` do what they sound like.

If you would rather drive it yourself, that script is a thin wrapper over:

```bash
bash scripts/00_check_environment.sh
bash scripts/10_fetch_reference_data.sh
bash scripts/run_workflow.sh -n replication
bash scripts/run_workflow.sh gates_only
bash scripts/run_workflow.sh replication
```

Budget about an hour of wall time. A timed run from a fresh clone on
2026-12-01 took 58 minutes for `bash run.sh`, about 45 of them the Pfam scan
(a 16-core Slurm job). The gates themselves take about a minute.

## What a correct run looks like

| Output | Expected |
|---|---|
| `20_annotation/s13_migap_features.tsv` | 2,175 CDS, 2,175 unique gene IDs, none missing, none repeated |
| `20_extraction_report.txt` | ends `RESULT: PASSED`; chr1 CDS 2,003 and chr2 CDS 172 reconcile against the paper's Table 2 |
| `25_crosswalk/crosswalk_s13_ids.tsv` | 2,175 pairs |
| `25_crosswalk_report.txt` | offset −1 across 2,001 chr1 genes, offset 0 on chr2, one CDS at the circular origin, `RESULT: PASSED` |
| `30_assembly_qc/30_assembly_qc_report.txt` | complete genome 2 sequences, 2,817,974 bp, N50 2,586,667, GC 38.0% (Table 2); deposited draft 1,342 contigs, 3,187,074 bp, GC 38.0%; `RESULT: PASSED`; completeness SKIPPED unless you install the CheckM2 database |
| `35_dotplot/35_dotplot_report.txt` + `fig_dotplot.png` | 1,332 of 1,342 draft contigs (99.3%) align to the closed genome, the draft-versus-complete redundancy of Fig. 2; `RESULT: PASSED` |
| `45_domains/45_domain_report.txt` | 5/5 positive controls detected as LRR; 14/14 cluster proteins carry an F-box; 0 carry LRR or WD40 |
| `65_cluster_figure/fig_fbox_cluster_architecture.png` | the Fig. 4 cluster architecture; report ends `RESULT: PASSED. F-box in 14/14, LRR 0/14, WD40 0/14` |

Example files to compare against, from earlier runs, are in
[`example_output/`](example_output/).

The draft's deposited size (3,187,074 bp) is 19 kb smaller than the
3,206,086 bp in the paper's Table 2. That is a known published-versus-deposited
difference (`docs/05_assumptions_register.md` D-10), so module 30 checks the
draft against the deposited value.

Any report that ends in something other than `PASSED` should say why in its own
text. If one does not, that is a bug and I want to hear about it.

## What I would most like you to do

1. **Run it from a clone, not from a copy of my working tree.** My working copy
   hides setup gaps. A missing directory broke the Slurm profile renderer once,
   and only a clone exposed it.
2. **Try to break a gate.** Point module 20 at the wrong PDF. Delete a row from
   the features table before module 25. Corrupt a coordinate. Each should refuse
   with a non-zero exit and an explanation, not continue. `scripts/99_selftest.sh`
   does some of this automatically; manual attempts are more interesting.

   Run these with `bash run.sh --no-preflight`, or step by step. `run.sh`'s
   preflight exists to save a reviewer a wasted fetch, but it refuses a missing
   or unfilled input *before* the module does — so with it on you are testing my
   wrapper rather than the gate underneath. To tamper between modules, run
   `bash run.sh --gates-only`, edit the file you want to corrupt, then
   `bash scripts/run_workflow.sh gates_only` again: the changed timestamp makes
   Snakemake re-run module 25 against your edit.
3. **Record every point where you had to guess**, improvise a path, or ask me
   something. That is a documentation defect, and it is the finding I value
   most — the December 3 rerun is the real test of whether this is reproducible
   by someone other than me.
4. **Check that a skipped step is distinguishable from a null result.** Every
   skip path should write a `# SKIPPED` marker into its own output. If you find
   an empty file that could be mistaken for "we looked and found nothing", say
   so.

## What is deliberately absent

Orthology, the HGT screen, phylogenetics, expression analysis, 16S amplicon
work, and the cross-layer integration are not in this repository. They extend
past the published paper, so there is no published answer to check them
against, and some of them are still being revised. Judging this repository on
their absence would be judging it on something it is not claiming.

## Known limitations you do not need to report

- The raw PacBio and MinION reads for S13 were never deposited, so the assembly
  cannot be validated from reads by anyone. The assembly structure is reported
  as the original authors' finding.
- CheckM2 needs a ~3 GB database that is not fetched automatically. Without it,
  module 30 reports completeness as SKIPPED and the rest of Table 2 still
  reproduces. The 2020 paper used CheckM, not CheckM2; that substitution is
  recorded in `docs/05_assumptions_register.md`.
- The annotation supplement is missing two 16S rRNA features and the chr2
  tRNAs. That is a defect of the source document, characterised in the module
  20 report, and it does not affect the crosswalk.
