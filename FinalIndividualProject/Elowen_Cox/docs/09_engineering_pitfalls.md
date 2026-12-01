> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# Engineering pitfalls — read this before building

This file records failures that actually happened while building this
pipeline, not hypothetical ones. Every entry cost at least one debugging
cycle, and several produced confident, wrong conclusions before being caught.
Read it before adding a module, a rule, or a script.

The companion documents are `05_assumptions_register.md` (what we assume and
why, with the discrepancies D-01…D-18) and `04_qc_checklist.md` (the gates).
This file is about *how to build*, not *what we found*.

---

## 1. The dominant failure mode is silent success

Five separate bugs in a single session shared one shape: **a step reported
success for work it had not done.** None of them crashed. Each was found only
because something downstream failed loudly, often hours later.

| what reported success | what it actually did |
|---|---|
| Snakemake job `lrr_candidate_remap` | took a skip path; searched nothing |
| `ship.sh` push step | skipped the push; ARC then ran stale code |
| `run_workflow.sh` profile render | rendered only if absent; template edits never applied |
| module 45 skip path | wrote one of two declared outputs |
| module 70 STEP 4 | printed proteome statistics for a search never invoked |
| an in-place edit script | three `.replace()` calls matched nothing; file unchanged |
| module 89's rewrite | pushed, never re-ran; Snakemake saw outputs as current and module 90 used the old parameters |
| module 08's first real run | read job IDs from retained logs; Snakemake keeps only FAILED ones, so it reported every job as failed |

A crash costs an hour. A silent success costs a cycle *and* can contaminate
results, because nobody re-examines a green run.

**The rule, and it is enforceable:**

> Anything that *can legitimately* be skipped must say so **inside its own
> declared output**, in a form a consumer can detect.
> Anything that *cannot* legitimately be skipped must **exit non-zero**.

The distinction is between a configuration choice and a broken environment.
Module 45 skipping because no Pfam-A database is configured is a choice, so it
writes `# SKIPPED` as the first line of each declared output and exits 0.
Module 70 finding no `phmmer` is a broken environment — the rule declares that
dependency — so it exits 2. Getting this backwards is how a run reports
success having searched nothing.

Never write an empty file as a skip signal. An empty table is
indistinguishable from a real null result, which is the exact confusion this
pipeline exists to prevent.

---

## 2. The login node is not the compute node

This cost three separate bugs, all from verifying on the wrong machine.

Jobs run on compute nodes. Anything checked on a login node — by hand, or in
the selftest, which loads modules itself — is checked against a machine that
does not run the work.

Three concrete traps on ARC:

**`python3` is Miniconda's.** On a compute node, `python3` resolves to
`/apps/common/software/Miniconda3/24.7.1-0/bin/python3`, which has none of the
EasyBuild packages. Any rule invoking bare `python3` without a module actually
in effect fails with `ModuleNotFoundError`, no matter what the rule declares.

**`TMPDIR` is node-local.** `mktemp` on a login node gives you
`/localscratch/<user>/…`, which does not exist on the compute node. A script
written there dies with `No such file or directory`. Anything a job must read
belongs on a shared filesystem — home or project.

**Scratch has a hard 90-day age-based deletion** and is not backed up. Never
preserve timestamps into scratch (`rsync -t`/`-a`, `cp -p`, `mv`, or `wget`
without `--no-use-server-timestamps`): an old mtime can mean immediate
deletion.

`scripts/06_check_compute_node_modules.sh` tests the pinned modules *on a
compute node*. Run it after any change to `config/modules.yaml`, and whenever
ARC rotates its software stack.

---

## 3. `module` is a shell function, and it bites in two specific ways

**Never run `module load` inside command substitution.**

```bash
err="$(module load "$name" 2>&1)"      # WRONG — load happens in a subshell
module load "$name" 2>"$ERRF"          # right — load happens in this shell
```

`module` applies its changes by `eval`-ing them into the current shell. Inside
`$(…)` it runs in a subshell, so every `PATH` and `PYTHONPATH` change is
discarded when the substitution closes. The load reports success and delivers
nothing — **a symptom identical to a broken module stack**, which sends you
looking at the site instead of at your capture.

**`module reset`, never `module purge`.** Purge drops the site and architecture
modules that make everything else *visible*, so every later load fails with
"not found" for reasons unrelated to the module you are testing. `module reset`
restores the site default set instead, which is what you actually want.

**Learn to read the two different Lmod failures, because they need opposite
fixes:**

| message | meaning | fix |
|---|---|---|
| `The following module(s) are unknown` | the name is wrong, or the stack rotated | fix the pin in `config/modules.yaml` |
| `exist but cannot be loaded as requested` | the module is there, but its toolchain branch is not active | `module reset` first |

The second one bit us. A Snakemake job inherits the master process's
environment, which has `snakemake/8.27.0-foss-2024a` loaded. On a hierarchical
stack that activates the 2024a branch and hides every other toolchain
generation, so `HMMER/3.4-gompi-2023a` could not load inside a job while
loading perfectly under a plain `srun`. A probe that does not reproduce the
job's inherited environment will not reproduce the job's failure.

**`python3 -I` ignores `PYTHONPATH`.** Isolated mode implies `-E`, and
EasyBuild modules expose packages through `PYTHONPATH`. Never use `-I` to run
a script that needs a module-provided package. It is fine for a stdlib-only
inline `-c`.

**Rules load their own modules.** `envmodules:` did not reach Slurm jobs here
(D-18). Use the `mload()` helper in the Snakefile, which initialises Lmod if
the job shell lacks `module`, loads the pinned names, and **fails loudly** if
the load does not succeed. Keep the `envmodules:` declaration too — it
documents the dependency.

---

## 4. Generated config that a pull cannot update

`workflow/profiles/arc/config.yaml` is rendered from a template and
gitignored. `run_workflow.sh` originally rendered it *only when missing*, so
any machine that had rendered once could never pick up a template change. ARC
ran for days on a profile predating `use-envmodules: true`.

**Rule:** render generated config on **every** run. Rendering is idempotent;
replace the file only when content differs, and announce loudly when it
changes. A config file that cannot be updated is worse than one that is
missing, because a missing one fails visibly.

---

## 5. Do not let a cached ref decide whether to act

`ship.sh` decided whether to push by reading `origin/main` — a remote-tracking
ref that only moves on fetch or push. When that cache disagreed with reality
it skipped the push, said "origin is current", and ARC ran stale code. The
cycle was lost to a `MissingRuleException` for a rule that existed locally.

**Rule:** if an action is idempotent and cheap, just perform it. `git push` is
a no-op when there is nothing to send and is the only thing that can
authoritatively answer "is the remote current?". Then print what you shipped
and what the remote reports, so the two can be compared rather than inferred.

---

## 6. Declared outputs and written outputs must match, both directions

Snakemake cannot route a dependency through a file it does not know about, and
it fails a rule that does not produce what it declares.

Module 45 wrote `cluster_architecture.tsv` and listed it in its own script
header, but the rule never declared it — so module 65 failed with
`MissingInputException` for a file the pipeline does produce. Declaring it
immediately exposed the mirror fault: the skip path wrote only one of the two
outputs.

**Rule:** when adding an output, declare it in the rule, produce it on *every*
code path including skips, and add a selftest assertion that it exists.

**This rule was written here and then broken again**, by its author, within
the same day: module 80's skip path wrote `counts.tsv` but not the declared
`metadata.tsv`, and the rule failed. Writing a rule down does not enforce it.

So there are now two checks instead:

- `scripts/07_check_output_contracts.py` is STATIC. It parses every rule's
  `output:` block and verifies each declared filename is named somewhere in
  the script that rule runs. Seconds, no data, no cluster. Catches a typo, a
  rename, or an output nobody implemented. Names built dynamically are
  reported as DYNAMIC rather than silently passed, so a reader knows which
  rows were actually verified.
- `99_selftest.sh` is RUNTIME. It exercises each skip path and asserts the
  declared files exist and carry their marker. This is the only thing that
  catches an output written on the main path and forgotten on the skip path.

Neither replaces the other. The static check runs first in the selftest
because it is the cheapest.

---

## 7. Quantify evidence against a chance baseline, always

The worst analytical error of the session was not a crash. The hypothesis that
Table S2's "contig number" column held contig *length* was supported with:
"every row satisfies `nuc_length < contig_value`, 30 of 30."

That is vacuous. The smallest contig value is 501 and the largest gene is
402 bp, so the inequality **cannot fail**. A fact that could not have come out
otherwise was read as a signal, and it survived because nothing forced it to
be compared against what chance would produce.

Two more from the same module:

- Recovering a locus by contig + ORF length + strand looks specific. It is
  not: roughly **one decoy contig in five** carries a qualifying ORF. An early
  version treated a sole match as an anchor and discarded genuine ones as
  ambiguous — on planted test data it threw away all three true candidates
  while admitting eight false positives from random sequence.
- When the hypothesis panel was added, the H2 test nearly adopted a fixed
  "80% of testable rows" threshold. Random sequence produced 5/10 on the
  development fixture. H2 now must also clear twice its own baseline.

**Rule:** every structural claim gets a chance baseline computed *from the
data itself*, reported next to the observation. Write the claim as a gate with
an explicit threshold, not as an assumption in your head. The contig-length
hypothesis was wrong, and it cost one ARC run instead of contaminating the
results precisely because it was written as a gate.

---

## 8. Verify control flow before citing output as evidence

Module 70's STEP 4 printed `proteome entries: 4205`, which was cited as proof
that module loading worked for HMMER. It proved nothing: `run_phmmer` is
guarded by `if n`, zero ORFs had been recovered, and the function never ran.
The line came from a branch that assumes a search happened.

**Rule:** before treating a number in a log as evidence for a claim, confirm
the code path that produced it actually exercised the thing being claimed.
Reassuring output is not evidence.

---

## 9. Scaffold resource requests are placeholders, not estimates

Rules inherited from the scaffold carried 8 CPUs / 16 GB / 4 h (module 40) and
8 CPUs / 32 GB / 4 h (module 70) for scripts that are stdlib-only Python
finishing in seconds. On a shared class allocation that idles cores.

**Rule:** measure with `seff` on a real run and set the request from the
measurement. Until a module has been piloted, say so in the rule comment.

`scripts/08_pilot_resources.py` does the measuring. Snakemake's Slurm
executor names each log by job ID, so `logs/arc_slurm/` already records every
job this pipeline has run; the script reads usage for those IDs via `seff`
(falling back to `sacct`) and prints a proposed request per rule with the
measurement behind each. **Run it on an ARC login node** — the accounting
database lives on the cluster and nowhere else — and run it before the
retention window purges those job IDs.

It proposes and does not apply. Sizing a cluster request from one observed
run is thin evidence, so the operator sees the table before `config/arc.yaml`
changes. The selftest enforces that by hashing the config around the call.

Two things it deliberately does not average in. Jobs that TIMEOUT or hit OOM
are excluded from sizing and reported separately: a job killed at its limit
shows what it was allowed, not what it needed — though it is direct evidence
the request was too *small*, the one case where the number must rise.
And rules observed once are marked `[n=1]`, because one run is an anecdote.

Modules 50 and 55 still carry unpiloted 32 CPU / 120 GB / 24 h defaults, and
module 50's panel has since shrunk from 19 species and 64,575 orthogroups to
13 and 3,077 — so that request is sized for a job that no longer exists.

---

## 10. Test with planted data before spending a cluster run

Every analytical bug above was caught locally, by constructing a synthetic
input with known answers planted in it — contigs carrying ORFs at known
offsets, nested fragments that *must* collapse onto one locus, a reference
proteome containing the planted peptides. Real HMMER was obtained in the
sandbox via `pyhmmer` to exercise the search path authentically.

The same applies to shell tooling: shimming `srun` to local `bash` ran the
compute-node probe end to end without a Slurm job, and caught an unquoted path
that would have broken for any checkout under a directory containing a space —
which the local one does.

**Rule:** a script that has only been run on real data has not been tested.
Plant known answers, verify they come back, and verify the negative control
fails.

---

## 11. Other things that cost time

Quote every path. The project directory contains a space, and an unquoted
`done < $FILE` broke on it.

**Nothing runs after `exec`.** `exec snakemake ...` replaces the shell
process, so a step appended below it never executes — and never says so.
`run_workflow.sh` ended that way, which would have made the resource-pilot
step a silent no-op indistinguishable from one that ran and found nothing.
Dropping `exec` means the exit code is no longer inherited automatically, so
it has to be captured and re-raised deliberately: `set +e`, run, save `$?`,
`set -e`, then `exit` it at the end. Both directions are worth testing — a
failing appended step must not mask a successful run, and must not turn a
failed one green.

`git` cannot delete its own lock files in a bridged folder without delete
permission; commits then fail partway and leave `.git/*.lock` behind, making
later git commands fail with `File exists`.

ENA's browser API serves INSDC only. RefSeq accessions (`NC_*`, `GCF_*`)
return HTTP 400; use the INSDC equivalent and record the crosswalk.

ENA's WGS FASTA endpoint can serve gzip under a `.fasta` name. Detect by magic
number (`1f 8b`), not by extension. An integrity gate that checks only some
files will miss it — ours checked 2 of 24.

A marker guard written as `grep -q 'MARKER'` will match its own explanatory
comment. Check value positions only. This happened twice.

---

## 12. Snakemake rule shells run under `set -euo pipefail`

Rules 28 and 45 both failed in under 40 seconds with an **empty rule log** and
no error anywhere. Python never ran; the `FATAL:` guard in the module-loading
prefix never ran either. The shell died silently between them.

Cause: `set -u`. Sourcing ARC's Lmod init under `nounset` aborts the instant
it touches an unset variable — no message, no traceback, nothing. Strict mode
is right for rule bodies and wrong for environment setup code you did not
write.

**Rule:** relax `set +eu` around module loading and other sourced site
scripts, capture the outcome in a variable, restore `set -eu`, and only then
decide whether to fail. Trace to stderr so the log shows how far it got.

**Related, and the reason this was hard to see:** a shell command written as

```
prefix; program ... > {log} 2>&1
```

redirects only `program`. Everything the prefix emits goes to the Slurm log
instead, and if the prefix dies before `program` starts, the rule log is empty
and tells you nothing. Wrap the whole command so the log captures all of it:

```
( prefix; program ... ) > {log} 2>&1
```

Use parentheses, not braces: Snakemake treats `{ }` in a shell template as
format fields.

## 13. RETRACTED -- "compute nodes have no outbound internet" was never true

**This entry used to assert that ARC compute nodes cannot reach the internet.
That claim was wrong, and the way it survived is worth more than the claim.**

The evidence was a single observation: `biosample_design` failed instantly as
a Slurm job, it fetches from NCBI, therefore compute nodes must be blocked.
Every network rule in the pipeline was made a `localrules:` rule on that
basis, and the reasoning was copied into six files.

Commit `dbe1770` later diagnosed that exact failure. Its first line reads:
*"it was not a network problem."* NCBI had returned `FieldNotFound:
BioProject` -- the BioSample database does not index BioProject accessions,
so the query was malformed from the start. The real cause was found, written
down, and fixed.

**The conclusion drawn from the failure was never revisited.** By then it had
become load-bearing architecture, and it pushed a 147-run, ~4 GB download onto
a shared login node as a single multi-hour process -- which was only caught
because a human asked why one step of an automated pipeline was a script they
had to run by hand.

**Rules, in order of how much they would have saved:**

1. When you find the real cause of a failure, go back and retract every
   conclusion you drew from the wrong one. Fixing the bug is not the whole
   job. A diagnosis that contradicts an earlier inference is the moment to
   re-examine it, and it is the moment that gets skipped.
2. An inference from one observation is a hypothesis. "It failed, and it also
   uses the network" does not establish that the network is the reason.
3. Make premises testable. `scripts/06_check_compute_node_modules.sh` now
   probes outbound connectivity from a compute node and reports any proxy
   variables, so this is checked on every probe run rather than believed.
4. Watch for a premise that is load-bearing in more places than it was ever
   tested in. This one was asserted in six files on the strength of one job.

This is the same family as pitfall 2 -- submit host and compute node differ
in ways that are invisible until something breaks -- but the failure here was
not about machines. It was about not re-opening a settled question.

**Settled, 2026-11-15, by observation rather than inference.** The ENA fetch
runs as an ordinary Slurm job and its HTTPS request to
`www.ebi.ac.uk/ena/portal/api` returned data from a compute node. **ARC
compute nodes have outbound HTTPS.** The original claim was false. Every
network step may be an ordinary job.

## 14. A report must depend on what it reports

The pipeline completed 3/3 with zero errors, and the report said module 85
had "not run" -- while module 85's own logs showed it completing for both
organisms.

`report` depended only on `figures`, and `figures` depended only on the
crosswalk. Neither waited for any analysis module, so Snakemake was free to
build the report before the work it enumerates, and did.

This is worse than a crash. A report that races the pipeline looks
authoritative and is wrong about which modules produced results -- the exact
confusion every skip marker in this project exists to prevent, reintroduced
at the last step.

**Rule:** an aggregating rule declares every output it summarises as an input.
Keep the list in one place (`ANALYSIS_OUTPUTS` in the Snakefile) so adding a
module cannot leave the report behind. Note that the aggregator's own outputs
must be excluded from that list or the DAG becomes a cycle -- which is why
`TERMINAL_OUTPUTS` is `ANALYSIS_OUTPUTS` plus the figure and report paths,
rather than one list reused everywhere.

## 19. Declare the script as an input, or your edit may never run

Snakemake's `code` rerun-trigger tracks the rule body, not scripts invoked
through `shell:`. Edit such a script, push, and Snakemake sees outputs newer
than inputs and skips the rule -- silently, reporting nothing to do.

This bit for real: module 89's treatment-selection rewrite was pushed and
never ran. Its log kept the previous run's timestamp, module 90 consumed the
earlier parameters file, and for a while I read module 90's behaviour as
evidence about code that had not executed.

The documented workaround was `--forcerun`, which depends on remembering.
The fix is structural: **declare the script as a rule input.** Its mtime then
drives the rerun like any other dependency.

```python
rule amplicon_truncation:
    input:
        script=REPO / "scripts" / "89_derive_truncation.py",
        manifest=READS / "fetch_manifest.tsv",
```

Where a rule calls helper scripts, declare those too -- module 90 invokes
91, 92 and 93, so all four are inputs.

Check timestamps on a log before drawing conclusions from it. Three separate
times this session, stale logs were read as current.

---

## 18. Snakemake deletes a failed job's outputs, including the report

Module 90 failed with `IMPORT FAILED -- see .../90_amplicon_report.txt`. The
report was not there. The local copy was from a previous day, and reading it
suggested the module had skipped for want of a design table -- which was not
remotely what happened.

Snakemake removes the declared outputs of a failed job, and that report is a
declared output. So the file written to explain a failure is deleted
*because* the job failed, and a stale copy left by an earlier successful
fetch sits in its place looking current.

Log files are not deleted.

**Rules:**

1. Anything needed to DIAGNOSE a failure goes to the log, not only to a
   declared output. Module 90 now runs external tools through a `run_tool`
   helper that captures their output and echoes the tail into the log when
   they fail.
2. Check timestamps before believing a report. Two separate hours were lost
   this session reading stale logs as current -- once for module 90's
   "qiime not on PATH", once here.
3. A results directory fetched without `--delete` accumulates stale files
   indefinitely. Freshness is not implied by presence.

---

## 17. Probe in the context that runs the work, not the one that loads it

Module 06 reported QIIME 2 as OK on a compute node. Module 90 then died
there with `qiime not on PATH` -- after a clean `load rc=0` and the module's
own banner saying "Run 'qiime' to start".

Both were right. The module provides `qiime` as a shell FUNCTION, typically
a container wrapper. Module 06 ran its probe in the shell that loaded the
module, where the function exists. Snakemake's rule prefix loads the module
and then invokes `bash script.sh` -- one level down, where shell functions
do not reach, because functions are not inherited by child processes unless
exported.

So the check and the work ran in different contexts, and only the check's
context had the tool. `python3` resolving to Miniconda3 base rather than a
QIIME 2 environment was the visible tell, and it was in the log all along.

**Rules:**

1. A probe must replicate the execution context of the thing it certifies.
   Module 06 now runs every probe BOTH in-shell and via `bash -c`, and
   reports a FAIL when they disagree -- that disagreement is the finding.
2. `export -f` anything a child shell needs. `mload()` now exports every
   function the modules defined.
3. "It loaded successfully" is not "it is usable". Exit code 0 from
   `module load` says the module file was read, nothing about what is on
   PATH afterwards.
4. When a tool is missing, print what IS present -- `type`, `command -v`,
   `CONDA_PREFIX`, the relevant PATH entries. Module 90 now does, so the
   next failure of this kind names its own cause instead of costing a run.

This is pitfall 2's family again: submit host versus compute node, loading
shell versus child shell. The machines were not the problem this time; the
nesting was.

---

## 16. A test fixture you invented tests your code against itself

The ENA fetcher was verified against five planted cases and passed all five.
It then failed on every real run, reporting `Files offered: SRR32517053` --
the accession, not a file path.

ENA returns `run_accession` as the first column whether or not you request
it, so `fields=fastq_ftp,fastq_md5` yields three columns. The parser read
`$1` and `$2` positionally. The stub returned exactly two columns, because
the same assumption wrote both the parser and the fixture. The test agreed
with the code; neither agreed with the API.

Worse, the failure was articulate. It said "ENA lists no paired FASTQ for
this run... this is a fact about the run, so retrying will not change it" --
a confident statement about the data, produced by a parsing bug.

**Rules:**

1. A fixture for an external interface must come from an OBSERVED response,
   not from what the format is assumed to be. One real call, saved, is worth
   five invented cases.
2. Parse by NAME, not position, wherever the format names its fields. Column
   order and extra columns are not promises.

   **This has now cost three separate bugs.** ENA returns `run_accession`
   whether or not you ask for it, so positional parsing read an accession as
   a file path. QIIME 2's `dada2 denoise-single` emits seven stats columns
   where `denoise-paired` emits nine, so appending both under one header put
   non-chimeric counts under `merged` — in the table meant to decide which
   read treatment becomes primary. The third was the fetch manifest's own
   project column. A tool that names its columns is telling you not to count
   them.

   Where a column genuinely does not exist for one variant, write `NA`
   rather than leaving it blank: a blank reads as a measurement that is
   missing, while `NA` says the quantity is undefined. A forward-only batch
   has no merge rate; it does not have an unknown one.
3. Vary the fixture in ways the real source might vary: the selftest now
   reorders ENA's columns, which a positional parser cannot survive.
4. Suspect a diagnosis that is both confident and convenient. "This run has
   no paired reads" explained the failure and was wrong.

---

## 15. An unasserted `.replace()` is a silent-success generator

Editing a file in place with `str.replace()` — in Python, `sed`, or anything
else that rewrites by pattern — fails **silently** when the pattern does not
match. The script exits 0, the file is written, and nothing changed.

This has now caused two separate defects in this project:

- `--panel-dir` was dropped from a rule because a `.replace()` on the
  Snakefile text matched nothing. The commit message asserted the option had
  been restored. It had not.
- Module 88's manifest gained a `project` column in its header but not in its
  data rows, because three of five substitutions in the patch script silently
  missed. Caught only by reading the output file; 89 and 90 would both have
  consumed a malformed manifest and assigned every run to one batch, pooling
  two sequencing efforts into one DADA2 error model.

The second happened **the same day** the first was catalogued, by the same
author, in a script written to apply a fix. Knowing about this failure mode
demonstrably does not prevent it.

**The rule, which is mechanical and therefore works:**

```python
assert old in s, f"substitution did not match: {old[:60]!r}"
s = s.replace(old, new)
```

Never `s = s.replace(old, new)` on its own. For `sed -i`, compare the file
hash before and after, or `grep` for the expected result and fail if absent.

**And then read the output.** The assertion catches a pattern that never
matched. It does not catch a pattern that matched the wrong thing, or a set
of edits that are individually correct and jointly inconsistent — which is
exactly what a header-only column change is. After any in-place edit to a
file that produces data, run the thing and look at what it wrote.

## 20. A glob over a work directory is not a list of what this run produced

`classify_with` in module 90 iterated `for PD in "${WORK}"/*/` — every
directory on disk — rather than the batches the run had just denoised.
`${WORK}` is never cleaned between runs.

So if module 89 refuses a project this time, that project's `rep_seqs.qza`
from last time is still sitting there. It gets classified, and its taxonomy
is exported into `taxonomy.tsv`, while `asv_table.tsv` — built from this
run's denoise loop — does not contain it. The output reads as "these ASVs
were detected but have no counts" rather than as "this is left over from a
previous run."

Found on 2026-11-16 with a stale `PRJNA1229645` directory in `${WORK}`,
left by an earlier batch-naming scheme. It had no `rep_seqs.qza`, so it was
skipped and cost nothing. That is luck, not design.

**The rule.** Iterate what the run recorded, not what the filesystem holds.
A directory listing answers "what exists", and the question was "what did I
just make". Anything in the work directory that this run did not produce is
now named in the log and ignored — not deleted, because deleting another
run's output is not this script's call.

## 21. Position is not an identifier, and the third time it corrupted a result

`asv_table.tsv` was built by appending each batch's exported feature table
to one file and keeping only the first header:

```bash
{ grep -m1 '^project' .asv.tmp || printf 'project\tasv_id\n'
  grep -v  '^project' .asv.tmp ; } > asv_table.tsv
```

Each batch exports its own sample set. PRJNA1229645's two batches share 77
samples, so they aligned with each other and the file looked right.
PRJNA1242969's batches carry 70 *different* samples, and their rows were
read under PRJNA1229645's header: every count landed under the wrong sample,
rows ran seven columns short, and not one PRJNA1242969 run accession
appeared in the table at all.

Nothing failed. The file parsed, had the expected 9,731 rows, carried
plausible counts, and passed every downstream check. It was caught only when
module 94 joined it to the biosample design and found **zero** overlap for
an entire project — and it had already produced a published-looking
Flint/Detroit abundance that was reported in conversation as a result.

**This is the third instance of one root cause.** Pitfall 15 was an
unasserted `.replace()` that dropped a column from a manifest. The
denoising-stats bug appended `denoise-single`'s seven columns under
`denoise-paired`'s nine-column header. This one merged ASV counts
positionally across batches with different sample sets. Each time the fix
was the same: map by name.

**The rule, stated as strongly as the evidence warrants.** Any time two
tables are combined, the column identity must come from the data, never from
the order. If the code does not name the thing it is reading, it is reading
whatever happens to be there. A header is data; a position is a guess.

**Why it keeps happening.** Positional code is shorter and it works on the
first case you test, because the first case is usually self-consistent. It
fails on the second source, which is exactly when nobody is looking any
more.
