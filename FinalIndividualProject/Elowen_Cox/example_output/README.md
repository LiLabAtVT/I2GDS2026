# Example output

What a correct run of this repository produces, so you can check yours
against it before, during or after running. These are **examples to match,
not inputs**: nothing in the pipeline reads this folder.

| File | Module | What to compare |
|---|---|---|
| `20_extraction_report.txt` | 20 | CDS 2,003 (chr1) + 172 (chr2) = 2,175, all unique; `RESULT: PASSED` |
| `fig_identifier_crosswalk.png` | 28 | the offset: chr1 all 2,001 comparable CDS at −1, chr2 all 172 at 0 |
| `assembly_qc_summary.tsv` | 30 | complete 2 sequences, 2,817,974 bp, N50 2,586,667, GC 38.0; draft 1,342 contigs, 3,187,074 bp, GC 38.0 |
| `fig_dotplot.png` | 35 | 2014 draft vs. closed genome; 1,332 of 1,342 draft contigs (99.3%) align |
| `45_domain_report_excerpt.txt` | 45 | 5/5 positive controls LRR-positive; 14/14 cluster genes F-box, 0 LRR, 0 WD40 |
| `fig_fbox_cluster_architecture.png`, `65_cluster_figure_report.txt` | 65 | the Fig. 4 pattern: F-box 14/14, LRR 0/14, WD40 0/14 |

## Where these came from

- Modules 20, 30, 35 and 45: a TinkerCliffs run on 2026-11-13/14 with the
  same module code as this repository. Only the parts that do not depend on
  machine paths are included; paths have been removed.
- Modules 28 and 65: re-rendered on 2026-12-03 from this repository's
  committed inputs (`config/verification/`) and the module 45 output of that
  run, with matplotlib 3.9.2 (the version pinned in `config/modules.yaml`).
- A full timed rerun from a fresh clone on 2026-12-01 reproduced the same
  module results (exit 0; 5/5 controls; 14/14 F-box, 0/14 LRR/WD40).

E-values in your 45 report may differ in the last digits if your Pfam release
differs from ours; the release used is printed at the top of the report. The
PASSED/FAILED verdicts and the counts above should not change.
