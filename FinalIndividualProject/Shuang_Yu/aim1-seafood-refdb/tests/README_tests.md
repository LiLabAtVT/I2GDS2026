# Synthetic test (verification of the in-silico PCR and curation code)

`make_synthetic_test.py` builds fake sequences with KNOWN answers:

| Case | Expected behaviour |
|---|---|
| primer sites present, correct length | kept |
| identical copy of the same amplicon | collapsed into one haplotype |
| sequence on the reverse strand | found (both strands are searched) |
| primer sites but amplicon too short (60 bp) | removed by length filter |
| crab/oyster 12S with no MiFish site | 0 amplicons (gap) |
| identical 12S amplicon given to striped bass AND summer flounder | flagged as shared; both "not resolved"; excluded from curated FASTA |
| COI primers written with concrete bases | matched by the IUPAC-degenerate primers |
| blue crab COI with forward primer only + 313 bp tail | rescued (`rescued_one_primer` = 1), kept as a new haplotype |

Run (from repo root, in a scratch copy so real data is not overwritten):

```bash
cp -r . /tmp/aim1_test && cd /tmp/aim1_test
python3 tests/make_synthetic_test.py      # overwrites data/frozen/ in the COPY
quarto render aim1_module.qmd
Rscript -e 'all.equal(read.csv("results/step_counts.csv"), read.csv("tests/expected_step_counts.csv"))'
```

`TRUE` means the code gives the known answers.
