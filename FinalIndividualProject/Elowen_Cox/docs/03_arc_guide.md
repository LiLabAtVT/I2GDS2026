> **Scope note.** This document was written for the full *Neochlamydia*–*Legionella* project. This repository holds only the replication arm (modules 10–45 and 65), so some entries below refer to modules that are not present here. Nothing has been edited out: an entry you cannot find in the code is in the full project, not missing from this one.

# ARC job and storage guide

Verified against docs.arc.vt.edu on 2026-11-12. Where a value is specific to
your account it is a `REQUIRED_USER_SETTING` in `config/arc.yaml`, not a guess.

## Storage

| Tier | Path | Limit | Lifespan | Use for |
|---|---|---|---|---|
| Home | `$HOME` | 640 GB | account lifetime | code, small configs. **Never** a job working directory |
| Project | `/projects/<alloc>` | 50 TB per PI | allocation lifetime | results you must keep. **Not backed up** |
| Scratch | `/scratch/$USER` | no quota | **90 days, hard** | all computation |
| Local scratch | `$TMPDIR` | node disk | job lifetime | heavy per-job I/O |
| Memory | `$TMPFS` | node RAM | job lifetime | very hot small files |

ARC documents that a full `$HOME` causes running jobs to fail and blocks Open
OnDemand login. Keep computation out of it.

### The timestamp trap

Scratch deletion is by **file age**, not by access time. The deletion queue is
rebuilt hourly and processed daily at 12:00 UTC (19:00 EST); empty directories
are removed regardless of age.

Any tool that preserves source timestamps can therefore hand you a file that is
already eligible for deletion:

| Do not | Use instead |
|---|---|
| `rsync -a`, `rsync -t` | `rsync` without `-a`/`-t` |
| `cp -p` | plain `cp` |
| `mv` (across filesystems, preserves mtime, no override) | `cp` then remove the source |
| `wget` (default) | `wget --no-use-server-timestamps` |

`10_fetch_reference_data.sh` follows this and `touch`es every download.
`00_check_environment.sh` warns at 60 days.

Each cluster has its **own** scratch. Scratch written on TinkerCliffs is not
visible from Owl or Falcon.

## Partitions and QoS (TinkerCliffs)

Partition `normal_q`. Base AMD nodes: 128 cores, **243 GB visible to Slurm**
(not 256), `DefMemPerCPU=1944 MB`. Select with `--constraint=amd`.

| QoS | Priority | Max wall | Usage factor |
|---|---|---|---|
| `tc_normal_base` | 1000 | 7 days | 1 |
| `tc_normal_long` | 500 | 14 days | 1 (fewer resources) |
| `tc_normal_short` | 1200 | 1 day | **2** |

`tc_normal_short` bills double. Use it only when turnaround is worth it.

## Piloting resource requests

Every number under `resources:` in `config/arc.example.yaml` is a guess until
you measure it. Procedure:

1. Run the rule on a reduced input (one genome, one sample) with a generous
   request.
2. Read back what it actually used:
   ```bash
   sacct -j <jobid> --format=JobID,JobName%24,Elapsed,TotalCPU,MaxRSS,MaxVMSize,ReqMem,State,ExitCode
   ```
   `MaxRSS` is the number that matters for memory.
3. Request about 1.3× `MaxRSS` and about 1.5× `Elapsed`, scaled for the full
   input.
4. Record the measurement in `logs/resource_pilots.tsv`.

Over-requesting is not free: it lowers how many of your jobs run concurrently
and it bills against the allocation.

## Record-keeping

For every run, capture: Slurm job IDs; the resource request; `sacct` usage;
loaded module versions (`module list`); the git commit of the repo; and the
`sha256` of each input from `10_fetch_manifest.tsv`. Snakemake writes per-rule
logs to `logs/`; the fetch manifest and environment report cover the rest.

## Getting an allocation

Allocations are requested by a PI through ColdFront (`coldfront.arc.vt.edu`):
create or select a project, "Request Resource Allocation", choose
"Compute (Free) (Cluster)". A PI can allocate 2,000,000 service units per month
across their projects at no cost. Your Slurm account string comes from that
allocation — find it with:

```bash
sacctmgr show assoc user=$USER format=account%30,partition%20
```

## Running

```bash
# login node only
bash scripts/00_check_environment.sh
bash scripts/10_fetch_reference_data.sh

# then submit
module load snakemake/8.27.0-foss-2024a
snakemake -n --profile workflow/profiles/arc            # dry run
snakemake    --profile workflow/profiles/arc gates_only # gates first
snakemake    --profile workflow/profiles/arc            # everything
```

Run `gates_only` before anything else. If the identifier crosswalk fails, every
downstream result would be wrong in a way that is hard to see.
