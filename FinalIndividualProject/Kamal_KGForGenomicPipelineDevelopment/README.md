# Knowledge Graph for Genomic Pipeline Development (prototype)

**[Open the interactive graph](https://sherawatkamal.github.io/pipeline-knowledge-graph/)** · ALS 5224 · Team 1

This project builds a knowledge graph (KG) of bioinformatics **tools, pipeline steps,
parameters, databases and limitations** from the highlighted passages of student pipeline
plans. An AI agent can then get a short, ordered pipeline from the graph instead of
reading whole documents.

**Contents:** [Peer Review Guide](#-peer-review-guide) · [Project reference](#project-reference) ·
[Code Guide](CODE_GUIDE.md) (every function, file by file)

---

# 🧭 Peer Review Guide

> **In short:** you start from **`data/extracted.json`** (already in this folder), run
> **`build_graph.py`** to build the graph, then run **`query.py`** to pull a pipeline out of
> it. You need **no API key**. The whole review takes about 10 minutes.

## 1. The pipeline in brief

The full pipeline has five stages. The first two read the student plans and call an LLM
(they need a Groq API key), so **we have already run them** and saved their result as
`data/extracted.json`. **Your review starts at stage ③.**

```mermaid
flowchart LR
    classDef done fill:#eeeeee,stroke:#9e9e9e,color:#555
    classDef input fill:#fff4cc,stroke:#c9a227,color:#222,stroke-width:3px
    classDef run fill:#d9f2e6,stroke:#19a979,color:#111,stroke-width:2px
    classDef out fill:#dbe9fb,stroke:#2a7de1,color:#111

    A["Student plans<br/>.docx / .pdf"]:::done --> B["① prepare_data.py<br/>plans → plain text"]:::done
    B --> C["② extract.py<br/>LLM extracts nodes & edges<br/>(needs Groq API key)"]:::done
    C --> D[["📥 data/extracted.json<br/><b>YOUR INPUT</b>"]]:::input
    D --> E["③ build_graph.py"]:::run
    E --> F[("data/graph.json<br/>data/graph.graphml")]:::out
    F --> G["④ query.py &quot;task&quot;"]:::run
    G --> H["📤 Ordered pipeline<br/>context (text)"]:::out
    F -. optional .-> I["⑤ visualize.py"]:::run
    I -.-> J["graph.html"]:::out
```

<sub>Grey = already done by us · Yellow = your starting input · Green = scripts you run · Blue = outputs you get</sub>

### What each script does

| # | Script | Purpose | Input → Output | Peer runs it? |
|---|---|---|---|---|
| ① | `prepare_data.py` | Turns the student `.docx`/`.pdf` plans and their highlighted passages into plain text | `PlansFromI2GDS_students/` → `data/plans/*.txt`, `data/highlights.md` | ❌ Already done |
| ② | `extract.py` | Sends each highlighted passage to an LLM (gpt-oss-120b on Groq), which returns typed nodes and edges. The code then **drops anything not backed by a verbatim quote** | `data/highlights.md`, `data/plans/*.txt` → `data/extracted.json` | ❌ Already done |
| — | `schema.py` | Defines the 7 node types and 7 edge types, plus which edge may connect which node types | used by the other scripts | Imported automatically |
| ③ | **`build_graph.py`** | Builds one graph from all plans. **Merges duplicates** (e.g. DADA2 from two plans becomes one node) and keeps provenance for every node and edge | `data/extracted.json` → `data/graph.json`, `data/graph.graphml` | ✅ **Yes** |
| ④ | **`query.py`** | Given a task in plain English, finds the matching plan(s) and prints the pipeline **in order**, with tools, inputs/outputs, limitations and evidence quotes | `data/graph.json` + task → text | ✅ **Yes** |
| ⑤ | `visualize.py` | Draws the graph as an interactive web page | `data/graph.json` → `graph.html` | Optional |
| — | `token_demo.py` | Compares token counts: all plans vs the matching plan vs the graph context | `data/graph.json`, `data/plans/*.txt` → token table | Optional |
| — | `tests/run_offline.sh` | Runs every stage on hand-written fixtures, with no key and no network | `tests/fixtures/*.json` → files in `tests/` | Optional |

## 2. Your input: `data/extracted.json`

This file is the saved LLM output for **3 plans** (Yuwen, Shuang, Orlando). It is a list
with one record per plan. Each record holds the passage that was read, plus the nodes and
edges the model found in it. Every node and edge carries the `evidence` quote that supports it.

```json
[
  {
    "plan": "Yuwen",
    "title": "Bulk RNA seq, chestnut blight time course (Castanea mollissima, C. dentata, F1)",
    "passage_id": "Yuwen-1",
    "passage": "Approach 2: Time-course analysis. This approach uses DESeq2 likelihood ratio tests (LRT) and maSigPro ...",
    "model": "openai/gpt-oss-120b",
    "usage": { "input_tokens": 2356, "output_tokens": 1374 },
    "nodes": [
      {
        "name": "DESeq2",
        "type": "Tool",
        "description": "Differential expression analysis tool used with likelihood ratio tests (LRT).",
        "evidence": "This approach uses DESeq2 likelihood ratio tests (LRT) and maSigPro",
        "from_highlight": true
      }
    ],
    "edges": [
      {
        "source": "Approach 2",
        "target": "DESeq2",
        "type": "USES",
        "evidence": "This approach uses DESeq2 likelihood ratio tests (LRT) and maSigPro",
        "from_highlight": true
      }
    ],
    "dropped": []
  },
  { "plan": "Shuang",  "...": "..." },
  { "plan": "Orlando", "...": "..." }
]
```

| Field | Meaning |
|---|---|
| `plan`, `title`, `passage_id` | Which student plan and which highlighted passage the record comes from |
| `passage` | The exact text the LLM read |
| `nodes[]` | Entities: `name`, `type` (Tool, Step, Parameter, DataFormat, Database, Approach, Constraint), a one-line `description`, and the verbatim `evidence` quote |
| `edges[]` | Relations between node names (`USES`, `PRECEDES`, `PRODUCES`, …), each with its own `evidence` quote |
| `from_highlight` | `true` if the quote is from the highlighted passage, `false` if it is from elsewhere in the plan |
| `dropped[]` | Anything the model returned that failed the grounding checks. It is kept so you can see what was removed (Shuang has 2) |

## 3. Setup (one time)

You need Python 3.9 or newer.

```bash
git clone https://github.com/LiLabAtVT/I2GDS2026.git
cd I2GDS2026/FinalIndividualProject/Kamal_KGForGenomicPipelineDevelopment

python3 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## 4. Step ③: build the graph

```bash
python build_graph.py
```

<sub>Defaults: `--input data/extracted.json --outdir data`. The folder already contains a
`data/graph.json` from our run. Your run overwrites it, and it should come out identical
(`git status` shows no change).</sub>

**Expected console output:**

```text
28 nodes, 26 edges
node types: {'Approach': 3, 'Constraint': 4, 'DataFormat': 2, 'Database': 1, 'Parameter': 4, 'Step': 6, 'Tool': 8}
edge types: {'HAS_LIMITATION': 4, 'PRECEDES': 5, 'PRODUCES': 1, 'REQUIRES_INPUT': 1, 'USES': 15}
merged across plans: [('DADA2', 'Tool', ['Orlando', 'Shuang'])]
wrote data/graph.json and data/graph.graphml
```

**What it produces:**

| Output file | What it is | Open it with |
|---|---|---|
| `data/graph.json` | The graph in NetworkX node-link JSON. This is what `query.py` and `visualize.py` read | Any text editor, or Python |
| `data/graph.graphml` | The same graph in GraphML | [Cytoscape](https://cytoscape.org/), [Gephi](https://gephi.org/), yEd |

This is the graph you just built:

![The knowledge graph built from data/extracted.json, grouped by plan](docs/kg_full_graph.png)

The three plans are separate except for **DADA2** (thick black border). It is merged into
one node because both Shuang and Orlando use it.

**Snippet of `data/graph.json`:** this is the merged DADA2 node, with one provenance record per plan.

```json
{
  "id": "Tool:dada2",
  "name": "DADA2",
  "type": "Tool",
  "description": "Software for amplicon sequence processing.",
  "plans": ["Orlando", "Shuang"],
  "provenance": [
    { "plan": "Shuang",  "passage_id": "Shuang-1",  "source_text": "DADA2 (PacBio mode)", "from_highlight": true },
    { "plan": "Orlando", "passage_id": "Orlando-1", "source_text": "DADA2 ASVs",          "from_highlight": true }
  ]
}
```

Edges are listed under `"links"`, for example this ordering edge in Shuang's pipeline:

```json
{
  "source": "Step:removeprimersandorientreads",
  "target": "Step:qualityfilter",
  "type": "PRECEDES",
  "plans": ["Shuang"],
  "provenance": [{ "plan": "Shuang", "passage_id": "Shuang-1",
                   "source_text": "Remove primers and orient reads, quality-filter, learn PacBio-specific error rates, ...",
                   "from_highlight": true }]
}
```

## 5. Step ④: query the graph

`query.py` takes a task written in plain English. It scores every plan against the task,
keeps the best match(es), and walks that part of the graph to print the steps **in order**.

```mermaid
flowchart LR
    T["Task<br/>'16S full length PacBio<br/>amplicon taxonomy'"] --> S["Score each plan<br/>keywords + synonyms"]
    S --> K{"Score ≥ 10?"}
    K -- yes --> W["Walk that plan's subgraph<br/>sort steps by PRECEDES<br/>attach tools, data, limits"]
    K -- no --> N["'No plan is relevant enough'<br/>→ fall back to publications"]
    W --> O["📤 Ordered pipeline<br/>+ verbatim evidence"]
```

**Try these three tasks** (one per plan), plus one that should **not** match:

```bash
python query.py "16S full length PacBio amplicon taxonomy"
python query.py "time course differential expression for bulk RNA seq"
python query.py "16S Illumina community assembly"
python query.py "single cell clustering"
```

The first task pulls out only Shuang's part of the graph (coloured below):

![Subgraph retrieved by query.py for the PacBio task](docs/kg_query_subgraph.png)

**Expected output:** `python query.py "16S full length PacBio amplicon taxonomy"`

```text
TASK: 16S full length PacBio amplicon taxonomy
PIPELINE CONTEXT FROM KNOWLEDGE GRAPH (student plans, highlighted passages only)

== Plan: Shuang -- 16S full length PacBio, crabmeat shelf life (relevance score 84)
Approach: Approach A
Pipeline steps (in order):
  1. Remove primers and orient reads; input: reads
  2. quality-filter
  3. learn PacBio-specific error rates
  4. infer exact amplicon sequence variants (ASVs); output: ASVs
  5. remove chimeras
  6. assign taxonomy -- uses: SILVA (database)
Tools/databases in this approach (not tied to a specific step):
  - DADA2 [PacBio mode]  (also used in: Orlando)
  - phyloseq
  - vegan
Evidence (verbatim from plan highlights):
  - "Remove primers and orient reads, quality-filter, learn PacBio-specific error rates, infer exact amplicon sequence variants (ASVs), remove chimeras, assign taxonomy with the naive Bayesian classifier against SILVA, then analyze in phyloseq/vegan."
  - "Approach A – ASV-based: DADA2 (PacBio mode) + SILVA, downstream in R."
```

**Expected output:** `python query.py "time course differential expression for bulk RNA seq"`

```text
== Plan: Yuwen -- Bulk RNA seq, chestnut blight time course (Castanea mollissima, C. dentata, F1) (relevance score 90)
Approach: Approach 2
Pipeline steps: none named in the highlighted text
Tools/databases in this approach (not tied to a specific step):
  - DESeq2 [likelihood ratio tests (LRT)]
  - maSigPro
Limitations / constraints:
  - unevenly spaced sampling times and limited replication (affects Approach 2)
Evidence (verbatim from plan highlights):
  - "Approach 2: Time-course analysis. This approach uses DESeq2 likelihood ratio tests (LRT) and maSigPro ..."
  - "the unevenly spaced sampling times and limited replication in some conditions may affect the reliability of temporal patterns."
```

**Expected output:** `python query.py "16S Illumina community assembly"` returns **two** plans.
Orlando's scores 55 and Shuang's scores 34. Shuang's is kept because it is within 60% of the
top score.

**Expected output:** `python query.py "single cell clustering"` matches nothing:

```text
TASK: single cell clustering
No plan in the graph is relevant enough (best score 0 < 10); fall back to publications.
```

## 6. Optional extras

```bash
python visualize.py                                                        # writes graph.html; open it in a browser
python token_demo.py "time course differential expression for bulk RNA seq" # token sizes (a chars/4 estimate without a key)
bash tests/run_offline.sh                                                  # ends with OFFLINE SMOKE TEST PASSED
```

`graph.html` is the same page as the [live graph](https://sherawatkamal.github.io/pipeline-knowledge-graph/).
Hover over any node or edge to see the plan and the exact sentence it came from. To have
an LLM answer from the graph (needs a Groq key), see [Answering with an LLM](#answering-with-an-llm).

## 7. What we would like you to check

- [ ] `build_graph.py` runs and prints **28 nodes, 26 edges**, with DADA2 merged.
- [ ] Each `query.py` task returns the right plan, and Shuang's steps come out in the
      order the plan gives.
- [ ] Pick a few nodes or edges and check the `evidence` quote against the `passage`
      in `data/extracted.json`. Does the quote really support the claim?
- [ ] Is anything **missing** that the passage clearly states? (See
      [Known limitations](#known-limitations) for gaps we already know about.)
- [ ] Is the query output something an agent could follow to build the pipeline?
- [ ] Try your own task wording. Does retrieval still find the right plan?

---

# Project reference

The sections below cover the whole project, including the stages that need an API key.
[CODE_GUIDE.md](CODE_GUIDE.md) explains every function, file by file.

The project supports a planned comparison of two kinds of agent:

| Agent | Context it gets |
|---|---|
| Publications-only | Full plan or paper text |
| Graph-assisted | The subgraph retrieved by `query.py` |

The comparison measures **token usage**, **pipeline accuracy** and **efficiency**.
This prototype covers the token side (`token_demo.py`). Measuring accuracy is in
[Next steps](#next-steps).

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
