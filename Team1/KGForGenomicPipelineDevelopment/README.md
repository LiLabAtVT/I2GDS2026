# Knowledge Graph for Genomic Pipeline Development (prototype)

A small knowledge graph of bioinformatics tools and pipeline steps, built from the
highlighted passages of student pipeline plans. It lets an AI agent pull a compact,
ordered pipeline context instead of reading whole documents.

It supports the planned comparison of two kinds of agent:

| Agent | Context it gets |
|---|---|
| Publications-only | Full plan or paper text |
| Graph-assisted | The subgraph retrieved by `query.py` |

The comparison measures **token usage**, **pipeline accuracy** and **efficiency**.
This prototype covers the token side (`token_demo.py`). Measuring accuracy is in
[Next steps](#next-steps).

The prototype uses three plans:

| Plan | Pipeline |
|---|---|
| Yuwen | Bulk RNA-seq time course (chestnut blight) |
| Shuang | 16S full-length PacBio (crabmeat shelf life) |
| Orlando | 16S Illumina V3–V4 (soybean rhizosphere) |

## Pipeline

```
PlansFromI2GDS_students/*.docx|pdf + highlights.md
   └─ prepare_data.py ──> data/plans/*.txt, data/highlights.md
        └─ extract.py (Groq API) ──> data/extracted.json   (responses cached in cache/)
             └─ build_graph.py ──> data/graph.json, data/graph.graphml
                  ├─ visualize.py ──> graph.html
                  ├─ query.py "task" ──> pipeline context text
                  └─ token_demo.py "task" ──> token counts + ratio
```

## Setup

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
export GROQ_API_KEY=...       # needed only by extract.py (uncached) and exact token counts
```

The key is read from the environment only. The scripts never print, log or write
it. Don't save it inside this folder: the folder is readable by the whole group.
`.env` and `*.env` are in `.gitignore` anyway.

## How to run

| Step | Command | Output |
|---|---|---|
| 0. Prepare inputs | `.venv/bin/python prepare_data.py` | `data/plans/{Yuwen,Shuang,Orlando}.txt`, `data/highlights.md` |
| 1. Show schema | `.venv/bin/python schema.py` | Prints node and edge types |
| 2. Extract | `.venv/bin/python extract.py` | `data/extracted.json` (options: `--model`, `--plans`) |
| 3. Build graph | `.venv/bin/python build_graph.py` | `data/graph.json`, `data/graph.graphml` |
| 4. Visualize | `.venv/bin/python visualize.py` | `graph.html` (open in a browser; hover for provenance) |
| 5. Query | `.venv/bin/python query.py "time course differential expression for bulk RNA seq"` | Ordered pipeline context |
| 6. Token demo | `.venv/bin/python token_demo.py "time course differential expression for bulk RNA seq"` | Tokens for full plans vs. graph context, and the ratio |
| Offline test | `bash tests/run_offline.sh` | Runs steps 1–6 on hand-written fixtures. No API key needed. Writes only into `tests/` |

**Extraction runs:**
- Extraction makes **one API call per plan**, 3 calls in total. The model defaults to
  `openai/gpt-oss-120b` on Groq. Change it with `--model`, for example
  `--model qwen/qwen3.8-27b`.
- Output is forced to match the schema with Groq's strict JSON-schema mode. If Groq
  rejects a generation as off-schema, the call is retried up to 3 times.
- Responses are cached in `cache/<plan>-<hash>.json`, keyed on model, prompt, plan
  text and schema. Re-running costs nothing unless one of those changes. The cached
  responses from the run that produced `data/extracted.json` are included.
- `token_demo.py` counts exact tokens for the model's tokenizer. It sends each text
  with `max_completion_tokens=1`, reads `usage.prompt_tokens`, and subtracts the
  chat-template overhead. Groq has no free token-count endpoint, so each run uses a
  few thousand input tokens.
- Without a key, `token_demo.py` prints a clearly labelled chars/4 **estimate**. On
  the free tier, a run can pause for a minute or two while the SDK waits out rate
  limits.

## Peer Review Guide

### Scope

This project builds a knowledge graph of bioinformatics tools and pipeline steps
from the highlighted passages of three student pipeline plans. An AI agent can then
retrieve a short, ordered pipeline context instead of reading whole documents.

The prototype measures **token counts only**: it compares the size of the retrieved
graph context with the size of the full plan text. **Answer accuracy is not measured
yet.**

### Focus of the review

These are the two steps I most want feedback on:

| Step | Script | What it does |
|---|---|---|
| Graph build | `build_graph.py` | Merges duplicate entities across plans (same node type and normalized name, plus the `ALIASES` map) and keeps a provenance record (plan and verbatim source quote) for every node and edge |
| Query | `query.py` | Scores plans by keyword matches, picks the plan's chosen approach, orders its steps by PRECEDES edges, and prints the pipeline context |

The earlier steps (`prepare_data.py`, `extract.py`) are context. You will run them,
but they are not the focus.

### Before you start

Run these commands inside `Team1/KGForGenomicPipelineDevelopment`:

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

No API key is needed, except for uncached extraction and exact token counts. Without
a key:
- `extract.py` reads the cached responses in `cache/`.
- `token_demo.py` prints a labelled chars/4 estimate.

Offline test of every stage:

```bash
bash tests/run_offline.sh
```

### What to evaluate and how

| Area | What to check | How to check it | Pass signal |
|---|---|---|---|
| 1. Reproducibility | The project runs from a clean setup | Run the setup above, then every command in the "How to run" table in order (steps 0 to 6), then the offline test | Every command finishes and creates the files the README names |
| 2. Graph correctness | Each node and edge is supported by its source quote | Open `graph.html` in a browser. Hover over at least five nodes and edges, and compare each quoted source text with the plan text in `data/plans/` | The quote appears in the plan and supports the node or edge |
| 3. Entity merging | A tool used by two plans is one node, and different tools stay separate | In `graph.html`, hover over DADA2: its tooltip should list `Plans: Orlando, Shuang`. Shared nodes are drawn larger with a thick border. Then look for any node that wrongly combines two different things | Shared tools merged, different tools not merged |
| 4. Dropped items | What the grounding step rejected, and why | Run `.venv/bin/python extract.py`: Shuang reports `dropped 2`. Open `data/extracted.json` and read each `dropped` entry and its `reason` | The dropped items really were unsupported |
| 5. Query relevance | Retrieval returns the right plan and a sensible pipeline | Run `query.py` with the three tasks listed below, then with one task from your own project | The right plan is returned, steps are in a sensible order, and no tool is obviously wrong |
| 6. Token counts | Graph context size versus full plan size | Run `.venv/bin/python token_demo.py "time course differential expression for bulk RNA seq"` and compare line `(a')` with line `(b)` | The graph context is smaller than the matching plan text. This says nothing about accuracy |
| 7. Documentation | The README is enough on its own | Note every point where you needed help outside the README | No step needed outside help |

Tasks for area 5 (the first three are the tasks in the "First results" table below):

```bash
.venv/bin/python query.py "time course differential expression for bulk RNA seq"
.venv/bin/python query.py "16S full length PacBio amplicon taxonomy"
.venv/bin/python query.py "16S Illumina community assembly"
.venv/bin/python query.py "<a task from your own project>"
```

A task that matches no plan well enough prints `No plan in the graph is relevant
enough ... fall back to publications.` This is the intended behaviour for unrelated
tasks.

### Rating guide

Rate each area from 1 to 5 and add a short comment.

| Rating | Meaning |
|---|---|
| 1 | Does not work |
| 2 | Works only partly |
| 3 | Works with problems |
| 4 | Works, with minor issues |
| 5 | Works and is clear |

Copy this template for your feedback:

```text
Peer review: <your name>

1. Reproducibility
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

2. Graph correctness
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

3. Entity merging
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

4. Dropped items
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

5. Query relevance
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

6. Token counts
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

7. Documentation
   Rating (1 to 5):
   Evidence (command, file or node name):
   Suggested change:
   Comment:

Answers to the questions for reviewers:
```

### Questions for reviewers

1. Is keyword matching enough for retrieval in `query.py`, or should it use
   embeddings?
2. Is the validation step missing any check? The checks are the grounding rules in
   `extract.py`: verbatim evidence, tool and database names present in the passage,
   and allowed node types for each edge type.
3. Are any node or edge types missing from the schema in `schema.py`?
4. Which important relations are skipped? For example, the current graph has no
   CHOSEN_OVER edges.

### Known limitations

These are the main points from "Known limitations" below:
- **Proof of concept only.** Three plans are not enough data to evaluate the approach.
- **Token counts only.** Answer accuracy is not measured.
- **The highlights bound what the graph contains.** Yuwen's highlight names no
  pipeline steps, and Orlando's highlight gives no step order.
- **Some relations are skipped.** For example, the model created no CHOSEN_OVER
  edges.

### How to send feedback

1. Open a GitHub Issue in this repository:
   https://github.com/LiLabAtVT/I2GDS2026/issues
2. Start the title with `Peer review:`, for example `Peer review: <your name>`.
3. Paste the filled template from the rating guide into the issue body.

## Schema (`schema.py`)

### Node types

| Node type | Meaning | Example |
|---|---|---|
| Tool | Software package | DADA2, DESeq2, maSigPro, iCAMP |
| Step | Pipeline stage | remove chimeras, assign taxonomy |
| Parameter | Mode or setting of a tool or step | PacBio mode, likelihood ratio test |
| DataFormat | Data passed between steps | ASVs, null communities |
| Database | Reference database | SILVA |
| Approach | Overall strategy in a plan | Approach A – ASV-based |
| Constraint | Limitation or resource need | needs HPC, V3–V4 limits species names |

### Edge types

| Edge type | Direction |
|---|---|
| PRECEDES | Step → Step (only where the text gives an order) |
| USES | Approach → Step or Tool; Step → Tool, Database or Parameter; Tool → Database or Parameter |
| REQUIRES_INPUT / PRODUCES | Step or Tool → DataFormat |
| ALTERNATIVE_TO | Tool ↔ Tool, Approach ↔ Approach |
| CHOSEN_OVER | Approach or Tool → the one the plan rejected |
| HAS_LIMITATION | Approach, Tool or Step → Constraint |

### Provenance

Every node and edge carries a list of `{plan, passage_id, source_text, from_highlight}`.
Our code adds these fields, not the model. When duplicates are merged across plans,
each plan's provenance record is kept.

### Grounding rules

These rules are applied in `extract.py` after the model responds:
- `evidence` must be a verbatim quote. Matching ignores case, whitespace and
  dash or quote style.
- Tool, Step, Parameter, DataFormat and Database nodes must be quoted from the
  **highlighted passage**.
- Tool and Database names must also appear in the passage text.
- Approach and Constraint nodes may be quoted from the full plan. This lets
  CHOSEN_OVER point to the rejected approach. These are marked
  `from_highlight: false`.
- Edges must connect the node types allowed by `EDGE_ENDPOINTS` in `schema.py`.
  For example, PRECEDES must be Step → Step. In the current run this dropped
  "assign taxonomy PRECEDES phyloseq".
- Anything that fails a check is dropped and listed under `"dropped"` in
  `extracted.json`, so you can review it.

### Merging duplicates

`build_graph.py` merges nodes with the same type and normalized name (lowercase,
alphanumerics only), plus a small `ALIASES` map. For example, DADA2 and ASVs from
Shuang and Orlando become one node each.

## First results (openai/gpt-oss-120b, 30 Nov 2026)

**Graph:**
- 28 nodes and 26 edges.
- DADA2 is merged across Shuang and Orlando.
- 2 edges were dropped for having the wrong node types. No nodes were dropped as
  ungrounded.

**Token demo.** These are exact gpt-oss-120b token counts:

| Task | All 3 plans | Matching plan | Graph context | All / graph | Matching / graph |
|---|---|---|---|---|---|
| time course differential expression for bulk RNA seq | 5,254 | 1,196 (Yuwen) | 206 | 25.5× | 5.8× |
| 16S full length PacBio amplicon taxonomy | 5,254 | 2,183 (Shuang) | 277 | 19.0× | 7.9× |
| 16S Illumina community assembly | 5,254 | 4,057 (Orlando + Shuang) | 556 | 9.4× | 7.3× |

The fair comparison is the last column, against the matching plan. Whether the
smaller context still lets an agent build a correct pipeline has not been tested
yet. See Next steps.

## Known limitations

- **The highlights decide what the graph contains.**
  - Yuwen's highlight covers only the time-course approach (DESeq2 LRT +
    maSigPro). The graph has no QC, alignment or quantification steps for bulk
    RNA-seq, and the model created no Step nodes for this plan.
  - Orlando's highlight lists tools without an order, so it has no PRECEDES edges.
  - SILVA appears only in Shuang's highlight. It is not merged across plans, even
    though Orlando's full plan uses it.
- **The model skipped some relations the plans state.** It created no
  CHOSEN_OVER edges, so rejected approaches such as Shuang's Emu are absent. It
  also named the approaches tersely, for example "Approach 2". Better prompting or
  a stronger model could fix both. This is the kind of gap a gold set would measure.
- **Results can vary between runs.** Extraction runs at temperature 0 but may
  still differ slightly from run to run. Commit `cache/` to freeze a run.
- **One passage per plan.** Each plan's highlighted bullets are sent as a single
  passage. Orlando's bullets are fragments of one table row and need each other's
  context.
- **Retrieval is keyword-based.** It uses a small synonym map and a relevance
  floor, with no embeddings. A task phrased very differently from the plan titles
  can miss.
- **Entity merging is string-based.** It will not merge, for example, "SILVA 138"
  and "SILVA SSU r138" unless they are added to `ALIASES`.
- **Three plans is not enough data to measure accuracy.** The token ratio here is
  a demonstration, not a result.
- **The fixtures in `tests/fixtures/` were written by hand.** They exist only to
  test the code offline. They are **not** model output and must not be reported as
  extraction results.

## Next steps

1. Run `extract.py` with a key. Review the `dropped` lists and spot-check
   `extracted.json` against the highlights. Hand-label a small gold set to measure
   extraction precision and recall.
2. Add the remaining plans: Kushal, Elowen and Vinny are already in `highlights.md`.
   Then grow `ALIASES`, or add an LLM-assisted entity-resolution pass.
3. Build the agent comparison:
   - Define 5–10 pipeline tasks with reference answers (expected steps, tools and order).
   - Run both agent types, the publications-only and the graph-assisted one.
   - Log `usage.input_tokens` and `usage.output_tokens` and wall-clock time.
   - Score pipeline accuracy with step and tool overlap, order correctness, and a
     rubric judged by an expert or an LLM.
4. Improve retrieval with embeddings, or expose the graph to the agent as a tool
   (for example `get_steps(task)` or `get_alternatives(tool)`) instead of a
   pre-built text block.
5. Add standard ontologies (EDAM operations and formats, bio.tools IDs) so nodes
   link to external tool registries.
