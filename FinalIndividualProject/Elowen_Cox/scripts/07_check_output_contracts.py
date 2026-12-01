#!/usr/bin/env python3
# =============================================================================
# 07_check_output_contracts.py
# =============================================================================
#
# PURPOSE
#   Check that every file a Snakemake rule DECLARES as an output is actually
#   named somewhere in the script that rule runs.
#
# WHY
#   This pipeline has now hit the declared-vs-written mismatch three times:
#     - module 45 produced cluster_architecture.tsv but never declared it, so
#       module 65's DAG failed with MissingInputException
#     - module 45's skip path then wrote only one of its two declared outputs
#     - module 80's skip path wrote counts.tsv but not metadata.tsv, failing
#       the rule for a missing declared output
#
#   The rule was written down in docs/09_engineering_pitfalls.md after the
#   first two and repeated anyway. A written rule does not enforce itself. This
#   does, and it runs in seconds with no cluster and no data.
#
# WHAT IT CATCHES, AND WHAT IT DOES NOT
#   Catches: an output declared in a rule whose basename never appears in the
#   script -- a typo, a rename, or an output nobody ever implemented.
#
#   Does NOT catch: an output written on the main path but skipped on an
#   error or skip path. That is a RUNTIME property, and 99_selftest.sh is
#   where it belongs -- the selftest exercises each skip path and asserts the
#   declared files exist. Both checks are needed; neither replaces the other.
#   This limitation is stated rather than left for someone to discover.
#
# INPUTS   none; reads workflow/ and scripts/ from the repo root
# OUTPUT   a table on stdout; exit 1 if any declared output is unaccounted for
# =============================================================================

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RULE_RE = re.compile(r"^rule (\w+):", re.MULTILINE)
OUT_BLOCK = re.compile(r"\n    output:\n(.*?)(?=\n    \w+:|\nrule |\Z)", re.S)
# Either a quoted filename, or the last quoted element of a path expression.
FNAME_RE = re.compile(r'"([^"/]+\.[A-Za-z0-9]+)"')
SCRIPT_RE = re.compile(r"scripts/([0-9A-Za-z_.]+\.(?:sh|py|R))")


def main() -> int:
    problems, checked = [], 0
    rows = []
    for smk in sorted((ROOT / "workflow").rglob("*.smk")) + [ROOT / "workflow" / "Snakefile"]:
        if not smk.exists():
            continue
        text = smk.read_text()
        starts = [(m.group(1), m.start()) for m in RULE_RE.finditer(text)]
        for i, (name, pos) in enumerate(starts):
            end = starts[i + 1][1] if i + 1 < len(starts) else len(text)
            block = text[pos:end]
            om = OUT_BLOCK.search(block)
            if not om:
                continue
            declared = FNAME_RE.findall(om.group(1))
            sm = SCRIPT_RE.search(block)
            if not sm:
                continue
            script = ROOT / "scripts" / sm.group(1)
            if not script.exists():
                problems.append((name, sm.group(1), "SCRIPT MISSING"))
                continue
            body = script.read_text()
            checked += 1
            for f in declared:
                # touch() outputs and sentinels are created by Snakemake itself.
                if "touch(" in om.group(1) and f in om.group(1):
                    pass
                if f in body:
                    rows.append((name, sm.group(1), f, "ok"))
                    continue
                # A name may be built dynamically, e.g.
                # f"{project}_biosample_design.tsv". Accept a distinctive
                # suffix, but report it as DYNAMIC rather than ok: the check
                # is weaker there and a reader should know which rows it
                # actually verified.
                suffix = next((f[i:] for i in range(len(f))
                               if len(f) - i >= 12 and f[i:] in body), None)
                if suffix:
                    rows.append((name, sm.group(1), f, f"DYNAMIC (matched '{suffix}')"))
                else:
                    problems.append((name, sm.group(1), f))
                    rows.append((name, sm.group(1), f, "NOT NAMED IN SCRIPT"))
    print(f"{'rule':<26} {'script':<34} {'declared output':<34} status")
    print("-" * 104)
    for r in rows:
        print(f"{r[0]:<26} {r[1]:<34} {r[2]:<34} {r[3]}")
    print("-" * 104)
    # --- audit: script options that no rule ever passes ----------------------
    # Not a failure -- plenty of options are legitimately optional. But an
    # option a script accepts and no rule supplies is worth seeing, because
    # that is what a silently-failed edit looks like: module 55 accepted
    # --panel-dir and its rule stopped passing it, which cost a run and
    # produced a misleading "run module 50 first" diagnosis.
    unpassed = []
    for smk in sorted((ROOT / "workflow").rglob("*.smk")):
        text = smk.read_text()
        starts = [(m.group(1), m.start()) for m in RULE_RE.finditer(text)]
        for i, (name, pos) in enumerate(starts):
            end = starts[i + 1][1] if i + 1 < len(starts) else len(text)
            block = text[pos:end]
            sm = SCRIPT_RE.search(block)
            if not sm:
                continue
            script = ROOT / "scripts" / sm.group(1)
            if not script.exists():
                continue
            body = script.read_text()
            opts = set(re.findall(r'add_argument\(\s*"(--[a-z0-9-]+)"', body))
            opts |= set(re.findall(r"^\s*(--[a-z0-9-]+)\)", body, re.MULTILINE))
            for o in sorted(opts):
                if o not in block:
                    unpassed.append((name, sm.group(1), o))
    if unpassed:
        print("")
        print("Options a script accepts that its rule never passes:")
        for rule, scr, opt in unpassed:
            print(f"  {rule:<26} {scr:<34} {opt}")
        print("  (informational -- many are legitimately optional, but a")
        print("   silently-failed edit looks exactly like this)")

    # --- default-target check -------------------------------------------
    # Snakemake takes the FIRST rule in the Snakefile as the default target.
    # Adding an opt-in target above `all` silently makes it the default --
    # which is how the opt-in amplicon rule, written specifically to stop a
    # multi-hour login-node download from running on every push, briefly
    # became the thing that ran on every push. Nothing warns about this; the
    # workflow just does something else than intended.
    default_bad = False
    snakefile = Path(__file__).resolve().parent.parent / "workflow" / "Snakefile"
    if snakefile.exists():
        m = re.search(r"^rule (\w+):", snakefile.read_text(), re.M)
        first = m.group(1) if m else None
        if first != "all":
            default_bad = True
            print("")
            print(f"DEFAULT TARGET IS '{first}', NOT 'all'.")
            print("Snakemake runs the first rule in the Snakefile when given no")
            print("target. Move `rule all` back to the top; opt-in targets such")
            print("as `amplicon` must be defined BELOW it.")

    print("")
    print(f"{checked} rules checked, {len(problems)} unaccounted declared outputs")
    print(f"default target: {'all (OK)' if not default_bad else 'WRONG'}")
    if default_bad:
        return 1
    if problems:
        print("")
        print("A declared output whose name never appears in its script cannot be")
        print("produced. Snakemake will fail the rule, or -- worse -- a consumer")
        print("will fail with MissingInputException far from the cause.")
        print("")
        print("NOTE: this is a STATIC check. An output written on the main path")
        print("but omitted on a skip path passes here and still breaks at")
        print("runtime. 99_selftest.sh covers that case.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
