# Code Guide

This guide explains every function in the project, file by file, in the order the
pipeline runs. For setup and run commands, see [README.md](README.md).

```
prepare_data.py → extract.py → build_graph.py → visualize.py
                                             → query.py
                                             → token_demo.py
        (schema.py defines the node and edge types used by all of them)
```

---

## `schema.py`: the vocabulary of the graph

Defines which node and edge types exist, which node types each edge may connect, and the
JSON format the LLM must return.

### Constants

| Name | Purpose |
|---|---|
| `NODE_TYPES` | The 7 node types (Tool, Step, Parameter, DataFormat, Database, Approach, Constraint) with a one-line description of each. The descriptions are sent to the LLM |
| `EDGE_TYPES` | The 7 edge types (PRECEDES, USES, REQUIRES_INPUT, PRODUCES, ALTERNATIVE_TO, CHOSEN_OVER, HAS_LIMITATION) with their meaning |
| `EDGE_ENDPOINTS` | For each edge type, the allowed source and target node types. Example: PRECEDES is only allowed from Step to Step. `extract.py` drops edges that break this |
| `STRICT_TYPES` | Node types that must be quoted from the highlighted passage itself: Tool, Step, Parameter, DataFormat, Database. Approach and Constraint may be quoted from the full plan |

### Classes (Pydantic models)

| Class | Purpose |
|---|---|
| `ExtractedNode` | One node returned by the LLM: `name`, `type`, `description`, `evidence` (a verbatim quote) |
| `ExtractedEdge` | One edge returned by the LLM: `source`, `target`, `type`, `evidence` |
| `ExtractionResult` | The full LLM answer for one plan: a list of nodes and a list of edges. Its JSON schema is what Groq enforces |
| `Provenance` | Describes a provenance record (`plan`, `passage_id`, `source_text`, `from_highlight`). It is documentation only: `build_graph.py` builds the same fields as plain dictionaries and never uses this class |

### Functions

| Function | Input | Output | What it does |
|---|---|---|---|
| `normalize(name)` | A name, e.g. `"DADA2 "` | `"dada2"` | Lowercases and keeps only letters and digits. Used as the merge key for duplicates |
| `node_id(node_type, name)` | Type and name | e.g. `"Tool:dada2"` | Builds the unique id of a node from its type and normalized name |
| `schema_prompt()` | None | Text | Writes the node and edge type descriptions as text for the LLM system prompt |

---

## `prepare_data.py`: turn the plan documents into text

| Function | Input | Output | What it does |
|---|---|---|---|
| `docx_text(path)` | A `.docx` file | Text | Reads all paragraphs, then every table row. Merged table cells repeat in python-docx, so repeated cell text is kept only once |
| `pdf_text(path)` | A `.pdf` file | Text | Extracts the text of every page with pypdf |
| `main()` | `PlansFromI2GDS_students/` (option `--src`) | `data/plans/{Yuwen,Shuang,Orlando}.txt`, `data/highlights.md` | Converts the three prototype plans listed in `PLANS` and copies `highlights.md` into `data/` |

---

## `extract.py`: LLM extraction with grounding checks

Sends each plan's highlighted passage (with the full plan as background) to Groq, receives
nodes and edges in the schema format, and keeps only what the text supports.

### Constants

| Name | Purpose |
|---|---|
| `DEFAULT_PLANS` | The three plans used: Yuwen, Shuang, Orlando |
| `CACHE` | The `cache/` folder where API responses are saved |
| `DEFAULT_MODEL` | `openai/gpt-oss-120b` on Groq (also used by `query.py`) |
| `SYSTEM` | The system prompt: the schema plus the rules (extract only from the highlight, never add tools from outside knowledge, copy evidence word for word) |

### Functions

| Function | Input | Output | What it does |
|---|---|---|---|
| `parse_highlights(path, plans)` | `data/highlights.md`, plan names | `{plan: (title, passage)}` | Splits the file at each `## Name: title` header and joins that plan's bullet points into one passage. Stops with an error if a requested plan is missing |
| `_norm_text(s)` | Text | Normalized text | Lowercases and unifies dash styles, quote styles and whitespace, so a quote still matches when only punctuation style differs |
| `ground(result, passage, plan_text)` | LLM result, passage, full plan | `(nodes, edges, dropped)` | **The anti-hallucination filter.** Keeps a node only if its evidence quote is found in the text. Tool/Step/Parameter/DataFormat/Database quotes must be in the highlight, and Tool/Database names must appear in it. Keeps an edge only if both ends were kept, its node types are allowed by `EDGE_ENDPOINTS`, and its quote is found. Everything rejected goes into `dropped` with a reason. Each kept item records `from_highlight` |
| `load_fixture(fixture_dir, plan)` | Folder, plan name | A response record | Reads a hand written test response instead of calling the API. Used only by the offline test (`--fixture`) |
| `strict_schema(schema)` | A JSON schema | A JSON schema | Adds `additionalProperties: false` and marks every field as required, as Groq's strict mode demands. Uses an inner helper `walk()` to visit every object in the schema |
| `load_env()` | The project's `.env` file (or the path in `KG_ENV_FILE`) | Variables set in `os.environ` | Reads `KEY=value` lines (such as `GROQ_API_KEY`) into the environment. A variable already exported in the shell is not overwritten. Called before every Groq use, in `groq_chat()` and `token_demo.make_counter()`. The offline test sets `KG_ENV_FILE=/dev/null` so it never uses a real key |
| `groq_chat(model, messages, retry_temperature_step, **kwargs)` | Model, chat messages, request options | A Groq response | Shared API call. Exits with a one line message if `GROQ_API_KEY` is missing or rejected. Retries up to 3 times when Groq rejects output that breaks the schema, raising the temperature by `retry_temperature_step` each time (0, 0.3, 0.6 for extraction) |
| `call_llm(model, plan, passage, plan_text)` | Model, plan, passage, full plan | `{model, usage, result}` | Builds the prompt, computes a cache key from the model, prompt, plan text and schema, and returns the cached response if present. Otherwise it calls `groq_chat()` with strict JSON output, checks the answer finished, validates it with `ExtractionResult`, and saves it to `cache/<plan>-<hash>.json` |
| `main()` | Options `--model`, `--plans`, `--highlights`, `--out`, `--fixture` | `data/extracted.json` | For each plan: get the response (API, cache or fixture), run `ground()`, print kept and dropped counts, then write all records (passage, nodes, edges, dropped items, token usage) to JSON |

---

## `build_graph.py`: build one merged graph

| Name | Input | Output | What it does |
|---|---|---|---|
| `ALIASES` | (constant) | | Hand written map of name variants to one canonical name, e.g. `"silva138"` → `"silva"`, `"asvtable"` → `"asvs"` |
| `canonical_id(node_type, name)` | Type, name | Node id | Normalizes the name, applies `ALIASES`, and builds the id. **Two mentions with the same id become one node: this is how duplicates merge** (e.g. DADA2 from Shuang and Orlando) |
| `build(records)` | Records from `extracted.json` | NetworkX `MultiDiGraph` | Adds every node (by canonical id) and edge (keyed by edge type). When a node or edge already exists, it appends a provenance record (`plan`, `passage_id`, `source_text`, `from_highlight`) instead of duplicating it. Finally stores a sorted `plans` list on every node and edge, and the plan titles on the graph |
| `to_graphml_safe(g)` | Graph | Graph copy | GraphML can only store simple values, so provenance lists become JSON strings and plan lists become comma separated strings |
| `load_graph(path)` | `data/graph.json` | Graph | Reads the saved graph back. Used by `visualize.py`, `query.py` and `token_demo.py` |
| `main()` | `--input`, `--outdir` | `data/graph.json`, `data/graph.graphml` | Builds and saves the graph, then prints node and edge counts by type and the list of nodes shared by more than one plan |
| `_count(it)` | Any list | `{item: count}` | Small counting helper for the printed summary |

---

## `visualize.py`: interactive HTML view

| Name | Input | Output | What it does |
|---|---|---|---|
| `COLORS`, `SHAPES` | (constants) | | Color and shape per node type (e.g. Tool orange, Step blue, Constraint red triangle) |
| `wrap(s, width)` | Text | Wrapped text | Breaks long lines for hover boxes |
| `provenance_text(prov)` | Provenance list | Text | Formats each record as `[plan, highlight or full plan] "quote"` |
| `main()` | `--graph`, `--out` | `graph.html` | Adds each node with its color, shape and hover text (type, plans, description, provenance). Nodes shared by several plans are larger with a thick border. Edges show their type, with dashed lines for ALTERNATIVE_TO and CHOSEN_OVER. Writes the HTML with pyvis and inserts a color legend at the top |

---

## `query.py`: retrieve pipeline context for a task

Keyword based retrieval with no embeddings, plus an optional LLM answer step.

### Constants

| Name | Purpose |
|---|---|
| `ANSWER_SYSTEM` | System prompt for `--answer`: use only the context, say when something is not covered, list steps with tools, then limitations, and cite quotes |
| `NOT_RELEVANT` | The text that marks the "no relevant plan" message, so `--answer` can skip the LLM call |
| `STOP` | Common words ignored in the task (for, the, data, pipeline, ...) |
| `SYNONYMS` | Phrase expansions, e.g. "time course" also matches "temporal"; "16s" also matches "amplicon", "asv", "taxonomy" |

### Retrieval functions

| Function | Input | Output | What it does |
|---|---|---|---|
| `norm(s)` | Text | Text | Lowercases, turns punctuation into spaces, collapses whitespace |
| `keywords(task)` | Task string | Set of terms | Splits the task into words, drops `STOP` words and single letters, and adds `SYNONYMS` for phrases found in the task |
| `node_text(d)` | Node data | Text | Joins a node's name, description and all its source quotes into one searchable string |
| `score_plans(g, terms)` | Graph, terms | `{plan: score}` | Each term in a plan's **title** adds 10 points. Each term found in a node's text adds 1 point to every plan that node belongs to |
| `neighbors(g, n, etypes, direction, plan)` | Graph, node, edge types | `[(node, edge data)]` | Nodes linked to `n` by the given edge types, outgoing or incoming. With `plan=`, only edges supported by that plan, so one plan's details never leak into another's |
| `by_type(g, nodes, t)` | Graph, nodes, type | Nodes | Keeps only the nodes of one type |
| `plan_context(g, plan)` | Graph, plan name | List of text lines | **The core of retrieval.** Picks the plan's chosen approach (one with a CHOSEN_OVER edge, otherwise every approach of the plan). Collects every node connected to it through that plan's edges. Orders the steps with a topological sort on PRECEDES edges (alphabetical when no order is given). Then writes: steps with their tools, parameters, inputs and outputs; tools not tied to a step (noting other plans that use them); alternatives; limitations; and the evidence quotes (shorter quotes contained in longer ones are dropped) |
| `retrieve(g, task, min_frac, min_score)` | Graph, task | Text | Scores the plans. If the best score is below `min_score` (10), returns a "No plan in the graph is relevant enough ... fall back to publications." message. Otherwise keeps every plan scoring at least `min_frac` (60%) of the best and joins their `plan_context()` output under a header |

### LLM answer functions (`--answer`)

| Function | Input | Output | What it does |
|---|---|---|---|
| `ask_llm(model, context, task)` | Model, context, task | `{model, answer, usage, cached}` | Puts the context and the question in one user message with `ANSWER_SYSTEM`. With `KG_MOCK_LLM=1` it returns a fixed fake answer (tests). Otherwise it returns the cached answer from `cache/answer-<hash>.json` if present, or calls `groq_chat()` at temperature 0 and caches the answer and the token usage reported by the API |
| `answer_report(args, context)` | Parsed options, graph context | Text | Asks the question with the graph context ("GRAPH CONTEXT"). With `--baseline`, also asks it with the full text of the matching plan(s) ("FULL PLAN CONTEXT"), chosen by `token_demo.matching_plans()`. Each answer is followed by its token usage line |

### Entry point

| Function | What it does |
|---|---|
| `main()` | Options: `task`, `--graph`, `--answer`, `--baseline` (requires `--answer`), `--model`, `--plans-dir`, `--out`. Prints the retrieved context, or the answer report when `--answer` is given and a plan is relevant. `--out` also writes the printed text to a file |

---

## `token_demo.py`: compare context sizes

| Function | Input | Output | What it does |
|---|---|---|---|
| `matching_plans(context, plans_dir)` | Graph context, `data/plans/` | `(all plans, matched names)` | Loads every plan text and selects the plans whose `== Plan: <name>` header appears in the context. |
| `make_counter(model)` | Model | `(count function, unit label)` | With a key: counts exact tokens by sending a text with a 1 token reply and reading `usage.prompt_tokens`, minus the fixed chat overhead (measured with an empty prompt). Without a key or network: falls back to characters divided by 4, clearly labelled as an estimate |
| `main()` | `task`, `--graph`, `--plans-dir`, `--model`, `--show-context` | Printed table | Counts tokens for (a) all plans, (a') the matching plan(s), and (b) the graph context, then prints the ratios. Says nothing about answer accuracy |

---

## `tests/run_offline.sh`: offline smoke test

Runs every stage on hand written fixtures in `tests/fixtures/` (no API key, no network) and
writes its outputs only into `tests/`. It also checks that plain
`query.py` output is unchanged, that `--out` matches the printed output, and the
`--answer` behaviour with a mocked LLM, the "no relevant plan" path, the missing key
error, and that `--baseline` requires `--answer`.
