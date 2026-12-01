#!/usr/bin/env python3
"""
08_pilot_resources.py -- measure what jobs actually used; propose requests.

PURPOSE
    Replace the inherited Slurm resource requests in config/arc.yaml with
    numbers derived from observed runs.

WHY THIS EXISTS
    Most per-rule requests came from the project scaffold, not from watching
    anything run. `orthology` and `hgt_screen` each ask for 32 cores, 120 GB
    and 24 hours; the orthology panel has since been cut from 19 species and
    64,575 orthogroups to 13 and 3,077, so that request is sized for a job
    that no longer exists. Module 40 is the precedent: it asked for 8 CPUs and
    16 GB until someone looked, and it is stdlib Python over three EMBL
    records that finishes in seconds. It now asks for 1 CPU and 4 GB.

    Over-requesting is not the safe direction it feels like. The scheduler
    must find a slot big enough before the job can start, so an oversized
    request queues behind work that could have run immediately, and the
    allocation is billed on what is reserved rather than what is used.
    Under-requesting fails differently and worse: an OOM or walltime kill
    after hours, often leaving partial output that looks like a result.

THIS SCRIPT CHANGES NOTHING
    It writes a usage table and a PROPOSED resources block, and prints the
    reasoning. It does not edit config/arc.yaml. Sizing a cluster request
    from a single observed run is thin evidence, and the operator should see
    the measurement before the request changes.

WHERE THE NUMBERS COME FROM
    `sacct`, enumerating the account's recent jobs directly, then `seff` for
    per-job detail. Both read Slurm's accounting database, which sites purge
    on a retention window, so this is worth running sooner rather than later.

    NOT from the Slurm log directory, which was the original design and was
    wrong in a way that inverted the result. Snakemake's Slurm executor
    DELETES the log of a job that succeeded and keeps it only on failure, so
    enumerating job IDs from log filenames samples failures exclusively. The
    first real run of this script duly reported every job as FAILED and
    proposed nothing -- which read as an accounting problem and was actually
    a source that structurally cannot observe a success.

    The lesson is the one in pitfall 1: the script did not error. It produced
    a confident, well-formatted, completely unrepresentative answer.

WHAT IS EXCLUDED FROM SIZING, AND WHY IT IS STILL REPORTED
    Jobs that FAILED, TIMEOUT or hit OOM are excluded from the proposal: a
    job killed at its walltime tells you how long it was allowed to run, not
    how long it needed, and averaging that in would propose a limit built
    from a truncated observation. They are listed separately and prominently,
    because a TIMEOUT or OUT_OF_MEMORY is direct evidence the request was too
    SMALL -- the one case where the number must go up.

HEADROOM, AND WHY IT IS NOT TIGHT
    memory   peak x 1.5, floor 4 GB
    walltime elapsed x 2, floor 30 min, rounded up to a quarter hour
    cpus     observed parallelism (total CPU time / elapsed), never above
             what was allocated, floor 1

    seff reports sampled peak RSS, so a brief spike between samples is
    invisible and the true peak can exceed the reported one. The walltime
    factor is larger still because inputs grow and a node may be slower than
    the one observed. These are deliberately generous; the saving comes from
    dropping a 32-core request to 4, not from shaving a gigabyte.

    Where a rule has been observed only ONCE, the proposal is marked n=1.
    One run is an anecdote, not a distribution.

WHERE TO RUN IT
    On an ARC login node. `seff` and `sacct` read Slurm's accounting
    database, which exists on the cluster and nowhere else -- running this
    locally finds the job-id logs and no usage for them.

    The log location differs by machine, so --logs auto-detects: ARC keeps
    them in .snakemake/slurm_logs/, while ship.sh mirrors them locally into
    logs/arc_slurm/. Hard-coding either one would make the script silently
    find nothing on the other machine, which looks identical to "no jobs
    have run".

INPUTS   [--logs DIR] auto-detected if omitted
         [--seff-cmd CMD] for testing against canned accounting output
OUTPUTS  logs/08_resource_usage.tsv       one row per job, as measured
         logs/08_resource_proposal.yaml   proposed block, NOT applied
         a reasoned table on stdout

FAILURE  Exit 0 with an explanation if no job logs exist or no accounting
         tool is available -- there is nothing broken in either case.
         Exit 1 only on malformed arguments.

SOFTWARE   Python 3 standard library; seff or sacct on PATH (ARC login node).
RESOURCES  Login node, seconds.
"""

import argparse
import datetime
import math
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict

BAD_STATES = ("FAILED", "TIMEOUT", "OUT_OF_MEMORY", "CANCELLED", "NODE_FAIL")
MEM_FACTOR, TIME_FACTOR = 1.5, 2.0
MEM_FLOOR_GB, TIME_FLOOR_MIN = 4, 30


def hms_to_sec(t):
    t = t.strip()
    if not t:
        return 0
    days = 0
    if "-" in t:
        d, t = t.split("-", 1)
        days = int(d)
    parts = [float(x) for x in t.split(":")]
    while len(parts) < 3:
        parts.insert(0, 0.0)
    return days * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]


def to_gb(v):
    m = re.match(r"([\d.]+)\s*([KMGTE]?)B?", v.strip(), re.I)
    if not m:
        return 0.0
    n = float(m.group(1))
    return n * {"": 1e-9, "K": 1e-6, "M": 1e-3, "G": 1.0,
                "T": 1024.0, "E": 1048576.0}[m.group(2).upper()]


def parse_seff(text):
    out = {}
    for line in text.splitlines():
        if ":" not in line:
            continue
        k, v = line.split(":", 1)
        k, v = k.strip().lower(), v.strip()
        if k == "state":
            out["state"] = v.split()[0] if v else ""
        elif k == "cores per node":
            out["alloc_cpus"] = int(re.sub(r"\D", "", v) or 0)
        elif k == "cpu utilized":
            out["cpu_sec"] = hms_to_sec(v)
        elif k == "job wall-clock time":
            out["wall_sec"] = hms_to_sec(v)
        elif k == "memory utilized":
            out["mem_gb"] = to_gb(v)
        elif k == "memory efficiency":
            m = re.search(r"of\s+([\d.]+\s*[KMGTE]?B)", v, re.I)
            if m:
                out["alloc_mem_gb"] = to_gb(m.group(1))
    return out if "state" in out else None


def parse_sacct(text):
    """Fallback: sacct -P -n with a fixed field order."""
    main = None
    peak = 0.0
    for line in text.strip().splitlines():
        f = line.split("|")
        if len(f) < 6:
            continue
        jid, state, elapsed, alloc, totalcpu, maxrss = f[:6]
        if "." not in jid:
            main = {"state": state.split()[0],
                    "alloc_cpus": int(alloc or 0),
                    "wall_sec": hms_to_sec(elapsed),
                    "cpu_sec": hms_to_sec(totalcpu)}
        if maxrss:
            peak = max(peak, to_gb(maxrss))
    if main:
        main["mem_gb"] = peak
    return main


SACCT_NOTE = []


# Snakemake 8's Slurm executor names each job after the WORKFLOW RUN, not
# the rule: a UUID shared by every job in that invocation. Keying a proposal
# on it produces entries that match no rule in config/arc.yaml and silently
# averages unrelated rules together -- the amplicon job was pooled with the
# figures and report rules under one key.
RUN_ID_RE = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-"
                       r"[0-9a-f]{4}-[0-9a-f]{12}$", re.I)


def rule_from(name):
    """Reduce a Slurm job name to a rule name, or '' if it is not one."""
    n = (name or "").strip()
    if not n or n in ("(null)", "None", "Unknown"):
        return ""
    if RUN_ID_RE.match(n):
        return ""                      # a run id, not a rule
    if n.startswith("snakejob."):
        parts = n.split(".")
        return parts[1] if len(parts) > 2 else ""
    if n in ("bash", "sh", "batch", "extern", "interactive"):
        return ""                      # a shell, not a workflow rule
    return n


def collect_sacct(since, sacct_cmd="sacct"):
    """Enumerate recent jobs from Slurm accounting, with their rule names.

    This is the authoritative source: it sees every job, not just the ones
    whose logs were retained. Snakemake names Slurm jobs after the rule,
    sometimes as `snakejob.<rule>.<n>`; both forms are reduced to the rule.
    """
    # -u is not optional here. Without a user filter slurmdbd treats the
    # query as spanning every account and refused with "Too wide of a date
    # range in query"; scoped to one user the same window is accepted.
    user = os.environ.get("USER") or os.environ.get("LOGNAME") or ""
    # Comment is requested because JobName carries the run id under
    # Snakemake 8. Which field actually holds the rule is a question about
    # this cluster's Snakemake build, so both are read and whichever yields
    # a rule name wins, with the source reported rather than assumed.
    cmd = sacct_cmd.split() + ["-S", since, "-P", "-n", "--format",
                               "JobID,JobName,State,Comment"]
    if user:
        cmd += ["-u", user]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    except FileNotFoundError:
        SACCT_NOTE.append(f"sacct not found on PATH ({sacct_cmd})")
        return []
    except Exception as e:
        SACCT_NOTE.append(f"sacct raised {type(e).__name__}: {e}")
        return []
    out = r.stdout
    # Report WHY this produced nothing rather than silently falling back to a
    # source known to be biased. The first attempt fell back without saying
    # anything about sacct itself, which left the cause unknowable from the
    # log -- the same shape as every other silent failure in this project.
    if r.returncode != 0 or not out.strip():
        SACCT_NOTE.append(f"cmd: {' '.join(cmd)}")
        SACCT_NOTE.append(f"returncode: {r.returncode}")
        SACCT_NOTE.append(f"stderr: {(r.stderr or '').strip()[:300] or '(empty)'}")
        SACCT_NOTE.append(f"stdout bytes: {len(out)}")
    # Successful jobs have their slurm logs deleted by Snakemake, so this
    # map covers failures only -- a last resort, never the primary source.
    logmap = {}
    for cand in (".snakemake/slurm_logs", "logs/arc_slurm"):
        if os.path.isdir(cand):
            try:
                logmap = {jid: r for r, jid in collect(cand)}
            except Exception:
                logmap = {}
            break
    jobs, skipped, unresolved, sources = [], 0, 0, {}
    for line in out.strip().splitlines():
        f = line.split("|")
        if len(f) < 3 or "." in f[0]:      # skip .batch/.extern steps
            continue
        jid, name = f[0].strip(), f[1].strip()
        # Array jobs are "12345_7"; keep the array element's own id so seff
        # can resolve it. Rejecting anything non-numeric silently discarded
        # them before.
        if not jid.replace("_", "").isdigit():
            skipped += 1
            continue
        comment = f[3].strip() if len(f) > 3 else ""
        rule = rule_from(comment) or rule_from(name) or logmap.get(jid, "")
        if rule:
            src = ("Comment" if rule_from(comment) else
                   "JobName" if rule_from(name) else "slurm_logs path")
            sources[src] = sources.get(src, 0) + 1
        else:
            rule = f"UNKNOWN_RULE[{jid}]"
            unresolved += 1
        jobs.append((rule, jid))
    if sources:
        SACCT_NOTE.append("rule names resolved from: "
                          + ", ".join(f"{k} x{v}" for k, v in sorted(sources.items())))
    if unresolved:
        SACCT_NOTE.append(
            f"{unresolved} job(s) have NO recoverable rule name. Snakemake 8 "
            "names Slurm jobs after the workflow run, and neither Comment nor "
            "a retained log supplied a rule. Those appear as UNKNOWN_RULE[id] "
            "and are written to the proposal COMMENTED OUT, because a key that "
            "matches no rule would change nothing if pasted.")
    if skipped:
        SACCT_NOTE.append(f"{skipped} row(s) had an unparseable JobID")
    if out.strip() and not jobs:
        SACCT_NOTE.append("sacct returned rows but none parsed as jobs; "
                          f"first row: {out.strip().splitlines()[0][:160]}")
    return sorted(set(jobs))


def collect(logs_dir):
    """Fallback only. BIASED: Snakemake deletes the logs of successful jobs,
    so this sees failures and little else. Used when sacct is unavailable,
    and the report says so."""
    jobs = []
    for root, _dirs, files in os.walk(logs_dir):
        rule = ""
        parts = root.replace("\\", "/").split("/")
        for p in parts:
            if p.startswith("rule_"):
                rule = p[len("rule_"):]
        for fn in files:
            base = os.path.splitext(fn)[0]
            if rule and base.isdigit():
                jobs.append((rule, base))
    return sorted(set(jobs))


def fmt_walltime(minutes):
    minutes = int(math.ceil(minutes / 15.0) * 15)
    return f"{minutes // 60:02d}:{minutes % 60:02d}:00"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--logs", default="",
                    help="job-id log dir; auto-detected when omitted")
    ap.add_argument("--outdir", default="logs")
    ap.add_argument("--seff-cmd", default="")
    ap.add_argument("--since", default="",
                    help="sacct start window; default is 30 days ago as an "
                         "absolute YYYY-MM-DD, which sacct accepts "
                         "unambiguously")
    args = ap.parse_args()

    if not args.logs:
        # ARC first: that is where this is meant to run and where accounting
        # lives. The local mirror is the fallback so the script is still
        # inspectable off-cluster.
        for cand in (".snakemake/slurm_logs", "logs/arc_slurm"):
            if os.path.isdir(cand):
                args.logs = cand
                break
        else:
            args.logs = "logs/arc_slurm"

    if not args.since:
        # 14 days, not 30: slurmdbd rejects wide ranges, and a fortnight
        # covers the runs worth sizing from anyway.
        args.since = (datetime.date.today()
                      - datetime.timedelta(days=14)).isoformat()

    os.makedirs(args.outdir, exist_ok=True)
    usage_p = os.path.join(args.outdir, "08_resource_usage.tsv")
    prop_p = os.path.join(args.outdir, "08_resource_proposal.yaml")

    def bail(msg):
        print(msg)
        with open(usage_p, "w") as fh:
            fh.write(f"# {msg}\n")
            fh.write("rule\tjob_id\tstate\talloc_cpus\tcpu_sec\twall_sec\t"
                     "peak_mem_gb\talloc_mem_gb\tparallelism\n")
        with open(prop_p, "w") as fh:
            fh.write(f"# {msg}\n# No proposal generated.\n")
        return 0

    jobs = collect_sacct(args.since)
    source = "sacct (all recent jobs)"
    if not jobs:
        jobs = collect(args.logs)
        source = ("RETAINED LOGS ONLY -- BIASED TOWARD FAILURES: Snakemake "
                  "deletes the logs of successful jobs")
    if not jobs:
        return bail(f"SKIPPED: no job-id logs under {args.logs}. "
                    "Nothing has run on Slurm yet, or logs were not fetched.")

    if args.seff_cmd:
        tool, mode = args.seff_cmd, "seff"
    elif shutil.which("seff"):
        tool, mode = "seff", "seff"
    elif shutil.which("sacct"):
        tool, mode = "sacct", "sacct"
    else:
        return bail("SKIPPED: neither seff nor sacct is on PATH. Run this on "
                    "an ARC login node; accounting data lives on the cluster.")

    print("=" * 64)
    print("08_pilot_resources.py")
    print("=" * 64)
    print(f"job source      : {source}")
    print(f"window          : since {args.since}")
    if SACCT_NOTE:
        print("  sacct enumeration produced nothing:")
        for n in SACCT_NOTE:
            print(f"    {n}")
    print(f"accounting tool : {mode}")
    print(f"jobs found      : {len(jobs)}")
    print()

    rows, by_rule, bad, unresolved = [], defaultdict(list), [], []
    for rule, jid in jobs:
        if mode == "seff":
            cmd = args.seff_cmd.split() + [jid] if args.seff_cmd else ["seff", jid]
        else:
            cmd = ["sacct", "-j", jid, "-P", "-n", "--format",
                   "JobID,State,Elapsed,AllocCPUS,TotalCPU,MaxRSS"]
        try:
            out = subprocess.run(cmd, capture_output=True, text=True,
                                 timeout=60).stdout
        except Exception:
            unresolved.append((rule, jid)); continue
        rec = parse_seff(out) if mode == "seff" else parse_sacct(out)
        if not rec:
            # Accounting purged, or the ID is not ours. Not an error.
            unresolved.append((rule, jid)); continue

        wall = rec.get("wall_sec", 0) or 0
        par = (rec.get("cpu_sec", 0) / wall) if wall > 0 else 0.0
        rows.append([rule, jid, rec.get("state", ""), rec.get("alloc_cpus", 0),
                     f"{rec.get('cpu_sec', 0):.0f}", f"{wall:.0f}",
                     f"{rec.get('mem_gb', 0):.2f}",
                     f"{rec.get('alloc_mem_gb', 0):.2f}", f"{par:.2f}"])
        if rec.get("state", "") in BAD_STATES:
            bad.append((rule, jid, rec.get("state", "")))
        else:
            by_rule[rule].append((rec, par))

    with open(usage_p, "w") as fh:
        fh.write("rule\tjob_id\tstate\talloc_cpus\tcpu_sec\twall_sec\t"
                 "peak_mem_gb\talloc_mem_gb\tparallelism\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")

    if bad:
        print("JOBS EXCLUDED FROM SIZING (reported because they matter):")
        for rule, jid, st in bad:
            note = ""
            if st in ("TIMEOUT", "OUT_OF_MEMORY"):
                note = "  <-- request was too SMALL; raise it"
            print(f"  {rule:<24} {jid}  {st}{note}")
        print("  A job killed at its limit shows what it was allowed, not what")
        print("  it needed, so it cannot size a request.")
        print()
    if unresolved:
        print(f"{len(unresolved)} job id(s) returned no accounting record "
              "(usually purged by retention). Not an error.")
        print()

    if not by_rule:
        return bail("No successfully completed job had accounting data. "
                    "Nothing to propose.")

    print(f"{'rule':<24} {'n':>2}  {'current':<18} {'proposed':<18} basis")
    print("-" * 94)
    prop_lines = []
    for rule in sorted(by_rule):
        obs = by_rule[rule]
        n = len(obs)
        peak_mem = max(r.get("mem_gb", 0) for r, _ in obs)
        peak_wall = max(r.get("wall_sec", 0) for r, _ in obs)
        alloc_cpu = max(r.get("alloc_cpus", 0) for r, _ in obs)
        alloc_mem = max(r.get("alloc_mem_gb", 0) for r, _ in obs)
        par = max(p for _, p in obs)

        mem_gb = max(MEM_FLOOR_GB, int(math.ceil(peak_mem * MEM_FACTOR)))
        mins = max(TIME_FLOOR_MIN, (peak_wall / 60.0) * TIME_FACTOR)
        wall = fmt_walltime(mins)
        cpus = max(1, min(alloc_cpu or 1, int(math.ceil(par))))

        cur = f"{alloc_cpu}c/{alloc_mem:.0f}G"
        new = f"{cpus}c/{mem_gb}G/{wall}"
        basis = (f"peak {peak_mem:.1f}G, {peak_wall/60:.1f}min, "
                 f"parallelism {par:.1f}x")
        if n == 1:
            basis += "  [n=1]"
        if alloc_cpu and par < 0.5 * alloc_cpu:
            basis += "  [cores idle]"
        print(f"{rule:<24} {n:>2}  {cur:<18} {new:<18} {basis}")

        prop_lines.append(f"  {rule}:\n    cpus: {cpus}\n"
                          f"    mem_gb: {mem_gb}\n    walltime: \"{wall}\"\n"
                          f"    # measured: {basis}")

    # Entries whose rule could not be recovered are written COMMENTED OUT.
    # They are real measurements, so deleting them would hide work that ran;
    # but their key matches no rule in config/arc.yaml, so pasting one in
    # live would change nothing while looking like it had.
    usable = [l for l in prop_lines if "UNKNOWN_RULE[" not in l.split(":")[0]]
    unknown = [l for l in prop_lines if "UNKNOWN_RULE[" in l.split(":")[0]]

    with open(prop_p, "w") as fh:
        fh.write("# PROPOSED resource requests. NOT APPLIED.\n")
        fh.write("# Generated by scripts/08_pilot_resources.py from observed\n")
        fh.write("# Slurm accounting. Review, then paste into the `resources:`\n")
        fh.write("# block of config/arc.yaml. Entries marked [n=1] rest on a\n")
        fh.write("# single observed run.\n")
        fh.write(f"# headroom: memory x{MEM_FACTOR}, walltime x{TIME_FACTOR}, "
                 f"floors {MEM_FLOOR_GB}GB / {TIME_FLOOR_MIN}min\n")
        fh.write("resources:\n")
        if usable:
            fh.write("\n".join(usable) + "\n")
        else:
            fh.write("  # (none -- no job carried a recoverable rule name)\n")
        if unknown:
            fh.write("\n# NOT PASTEABLE -- rule name unrecoverable for these\n"
                     "# jobs. Snakemake 8 names Slurm jobs after the workflow\n"
                     "# run, not the rule, so the key below identifies an\n"
                     "# invocation and may pool several rules into one row.\n"
                     "# Measurements are kept; the sizing is not trustworthy.\n")
            for l in unknown:
                fh.write("\n".join("# " + x for x in l.split("\n")) + "\n")

    print()
    print(f"measured  -> {usage_p}")
    print(f"proposed  -> {prop_p}   (NOT applied to config/arc.yaml)")
    print()
    print("Nothing was changed. Review the proposal, then paste the entries")
    print("you accept into the resources: block of config/arc.yaml.")
    if unknown:
        print()
        print(f"{len(unknown)} entr(ies) are commented out: no rule name was")
        print("recoverable, so the key would match nothing if pasted.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
