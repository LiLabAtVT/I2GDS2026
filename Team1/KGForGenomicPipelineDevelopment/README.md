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
                  ├─ query.py "task" ──> pipeline context text  (optional --answer: LLM answer via Groq + token usage)
                  └─ token_demo.py "task" ──> token counts + ratio
```

## Setup

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

A Groq key is needed only for uncached extraction, exact token counts and
uncached `query.py --answer` runs. The repository does not contain a `.env` file. To
use your own key (free at https://console.groq.com), copy the template, replace
`your_key_here` with your key, and keep the file private:

```bash
cp .env.example .env
chmod 600 .env
# then edit .env: GROQ_API_KEY=your_key_here  ->  GROQ_API_KEY=<your key>
```

The scripts load `.env` automatically (`load_env()` in `extract.py`). A key you
`export GROQ_API_KEY=...` in your shell takes priority. The scripts never print, log
or write the key, and `.env` is in `.gitignore`, so git will not commit it. The offline
test ignores `.env`.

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

Run these commands in order inside `Team1/KGForGenomicPipelineDevelopment`. No API
key is needed: `extract.py` reads the cached responses in `cache/`, and
`token_demo.py` prints a labelled chars/4 estimate instead of exact token counts.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python prepare_data.py
.venv/bin/python extract.py
.venv/bin/python build_graph.py
.venv/bin/python visualize.py
.venv/bin/python query.py "time course differential expression for bulk RNA seq"
.venv/bin/python query.py "16S full length PacBio amplicon taxonomy"
.venv/bin/python query.py "16S Illumina community assembly"
.venv/bin/python token_demo.py "time course differential expression for bulk RNA seq"
bash tests/run_offline.sh
```

| # | Command | Why run it | What it does | Input | Output |
|---|---|---|---|---|---|
| 1 | `python3 -m venv .venv` | Isolated environment for the project | Creates a Python virtual environment | None | `.venv/` folder |
| 2 | `pip install -r requirements.txt` | Install the dependencies | Installs groq, networkx, pyvis, pydantic, python-docx and pypdf | `requirements.txt` | Packages inside `.venv/` |
| 3 | `prepare_data.py` | Recreate the inputs from the original plans | Converts the three plans to plain text and copies the highlights | `PlansFromI2GDS_students/Yuwen.pdf`, `Shuang.docx`, `Orlando.docx`, `highlights.md` | `data/plans/{Yuwen,Shuang,Orlando}.txt`, `data/highlights.md` |
| 4 | `extract.py` | Reproduce the LLM extraction without a key | Extracts nodes and edges from each plan's highlights, keeps only items supported by a verbatim quote, and drops the rest | `data/highlights.md`, `data/plans/*.txt`, cached responses in `cache/` | `data/extracted.json`; prints kept and dropped counts per plan (Shuang: `dropped 2`) |
| 5 | `build_graph.py` | Main focus: check entity merging and provenance | Builds the graph, merges duplicate entities across plans (for example DADA2), and keeps a source quote for every node and edge | `data/extracted.json` | `data/graph.json`, `data/graph.graphml`; prints node and edge counts and the merged nodes |
| 6 | `visualize.py` | Inspect the graph and its source quotes | Draws the graph, colored by node type; hovering shows the plans and source quotes | `data/graph.json` | `graph.html` (open in a browser) |
| 7 | `query.py "task"` | Main focus: check retrieval | Finds the most relevant plan for the task and prints its steps in order, with tools, limitations and evidence quotes | Task text, `data/graph.json` | Pipeline context printed to the terminal; an unrelated task prints `No plan in the graph is relevant enough ... fall back to publications.` |
| 8 | `token_demo.py "task"` | Compare context sizes | Counts tokens for all plans, the matching plan and the graph context | Task text, `data/graph.json`, `data/plans/*.txt` | Token table and ratios printed to the terminal (an estimate without a key; says nothing about accuracy) |
| 9 | `bash tests/run_offline.sh` | Test every stage offline | Runs steps 4 to 8 on hand written test fixtures | `tests/fixtures/*.json` | `tests/extracted_fixture.json`, `tests/graph.json`, `tests/graph.graphml`, `tests/graph.html`; ends with `OFFLINE SMOKE TEST PASSED` |

## Answering with an LLM

`query.py` can send the retrieved context and your task to the same Groq model that
`extract.py` uses (`openai/gpt-oss-120b` by default, `GROQ_API_KEY` from the
environment). Without these flags, `query.py` prints exactly what it printed before.

```bash
.venv/bin/python query.py "time course differential expression for bulk RNA seq" --answer
.venv/bin/python query.py "time course differential expression for bulk RNA seq" --answer --baseline
.venv/bin/python query.py "time course differential expression for bulk RNA seq" --answer --baseline --out answer.txt
```

| Command | What it prints |
|---|---|
| `--answer` | The answer under `=== GRAPH CONTEXT ===`, then one line with the prompt, completion and total tokens reported by the API |
| `--answer --baseline` | The same, plus a second answer under `=== FULL PLAN CONTEXT (<plans>) ===` that uses the full text of the matching plan(s) as context, with its own token usage line |
| `--out PATH` | Everything above, also written to `PATH` as plain text |

How it works:
- The system prompt is the `ANSWER_SYSTEM` constant at the top of `query.py`. It
  tells the model to use only the given context, to say when the context does not
  cover something, to list steps with their tools and then limitations, and to cite
  an evidence quote after each claim.
- Requests run at temperature 0. They share the key check, client and retry code in
  `extract.py` (`groq_chat`).
- `--baseline` picks the matching plan(s) with the same function as `token_demo.py`
  (`matching_plans`), so its prompt sizes are comparable with the token table below.
- Answers are cached in `cache/answer-<hash>.json`, keyed on model, system prompt and
  user message. A repeated run costs nothing and prints the stored usage numbers,
  marked as a cached API response.
- If no plan is relevant enough, the LLM is not called. The script prints the usual
  "No plan in the graph is relevant enough" message and exits normally.
- If `GROQ_API_KEY` is missing, the script prints a one line error and exits with a
  non zero code.
- `--model` changes the model. `KG_MOCK_LLM=1` returns a fixed fake answer with fake
  usage numbers, which the offline test uses.

Limitation: this step reports token usage only and does not evaluate whether either
answer is accurate.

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
