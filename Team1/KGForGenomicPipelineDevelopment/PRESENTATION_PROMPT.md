I need you to create a PowerPoint presentation (.pptx) for a class. First read and understand the whole project below, then build the deck following the requirements at the end. Where I've marked something [PLACEHOLDER], leave it as a clearly visible placeholder for me to fill in. Don't invent results, numbers, links or features that aren't described here.

# 1. The assignment

Course: ALS 5224 / Intro to Genomic Data Science (I2GDS), Virginia Tech. Instructor: Dr. Li.

The assignment, in the instructor's words:
"Each student will give a brief 5-minute presentation introducing the biological story behind your project, your computational pipeline, with a focus on the specific portion of the pipeline that you would like your peer reviewers to execute independently. The purpose of this presentation is to set the stage for Thursday's peer review work session. You do not need to have your entire pipeline ready by Tuesday."

So the deck must:
- fit a strict 5-minute talk;
- explain the biological motivation;
- explain the computational pipeline;
- spend the most time on the part my peer reviewers will run themselves on Thursday, and tell them exactly how.

# 2. The project in one paragraph

I am building a knowledge graph (KG) of bioinformatics tools and pipeline steps, so that AI agents can construct genomic analysis pipelines. The graph is built from the pipeline plans my classmates wrote for this course. An LLM extracts tools, steps, parameters, databases, data formats, approaches and limitations from the highlighted passages of each plan, and every extracted fact keeps a verbatim quote from the plan as provenance. Given a task such as "time course differential expression for bulk RNA seq", the graph returns a short, ordered pipeline context that an agent can use instead of reading whole documents. Dr. Li's research question is: **does an agent using the graph build pipelines more cheaply and as accurately as an agent using only publications?** We compare the two on token usage, pipeline accuracy and efficiency. This prototype builds the graph and measures the token side. The accuracy comparison is future work.

# 3. The biological / scientific story

Use this to frame the motivation. Keep it concrete and genomics-focused.

- Every genomics project needs a computational pipeline: reads → QC → denoising or alignment → quantification → statistics → interpretation. Choosing the tools, their order, their parameters and their reference databases takes expert judgement, and that judgement is scattered across papers, methods sections and lab know-how.
- LLM agents can now write and run pipelines, but they usually learn methods by reading long publications. That is expensive in tokens, and an agent can also hallucinate tools or skip critical steps.
- The idea: capture the expert decisions once, as a structured graph. The graph records which tool does which step, what comes before what, what was chosen over what, and what the limitations are. Every fact traces back to the source text. An agent then retrieves only the relevant slice.
- The prototype uses three real student projects from this class as its source material. These are also good biological examples:
  1. **Yuwen: bulk RNA-seq time course of chestnut blight infection.** The plan compares Chinese chestnut (*Castanea mollissima*, resistant), American chestnut (*C. dentata*, susceptible) and their F1 hybrid. The question is how the timing and magnitude of transcriptional defense responses differ. Chosen approach: time-course analysis with DESeq2 likelihood ratio tests and maSigPro. Stated limitation: unevenly spaced sampling times and limited replication.
  2. **Shuang: full-length 16S rRNA PacBio sequencing of blue crab meat during refrigerated storage.** The question is which bacteria take over as the product spoils. Chosen approach: an ASV-based pipeline using DADA2 in PacBio mode and SILVA. The steps run in order: remove primers and orient reads → quality-filter → learn PacBio-specific error rates → infer ASVs → remove chimeras → assign taxonomy (naive Bayesian classifier against SILVA) → analyze in phyloseq/vegan.
  3. **Orlando: 16S Illumina V3–V4 sequencing of the soybean rhizosphere versus bulk soil.** This covers two Virginia field sites and six genotypes. The question is how much selection, dispersal and drift each contribute to assembling the community. Chosen approach: DADA2 ASVs, ANCOM-BC2 paired by plot, split-plot PERMANOVA, and iCAMP phylogenetic-bin null models. Limitations: it needs HPC (about 1,000 null communities per bin, about one day per site); assembly processes are inferred, not measured; and the V3–V4 region limits species-level names.
- Note the overlap: DADA2 appears in both 16S plans and becomes a single shared node in the graph. This is the point of a KG. Knowledge from different projects connects.

# 4. The computational pipeline (what I built)

These are Python scripts. They are runnable from the project folder with a `requirements.txt`: groq, networkx, pyvis, pydantic, python-docx and pypdf.

```
student plans (.docx / .pdf) + highlights.md
  └─ prepare_data.py   → plain-text plans + highlighted passages
     └─ extract.py     → LLM extraction (Groq API, model openai/gpt-oss-120b) → data/extracted.json  [responses cached]
        └─ build_graph.py → NetworkX graph, duplicates merged → graph.json + graph.graphml
           ├─ visualize.py  → interactive HTML graph (pyvis), colored by node type, hover shows provenance
           ├─ query.py "task"      → ordered pipeline context text for an agent
           └─ token_demo.py "task" → tokens: full plan text vs. graph context, and the ratio
```

**Schema (schema.py)**
- 7 node types:
  - Tool (e.g. DADA2, DESeq2, iCAMP)
  - Step (e.g. remove chimeras)
  - Parameter (e.g. PacBio mode, likelihood ratio test)
  - DataFormat (e.g. ASVs, reads)
  - Database (e.g. SILVA)
  - Approach (a plan's overall strategy)
  - Constraint (a limitation or resource need, e.g. needs HPC)
- 7 edge types:
  - PRECEDES (step → step)
  - USES
  - REQUIRES_INPUT
  - PRODUCES
  - ALTERNATIVE_TO
  - CHOSEN_OVER
  - HAS_LIMITATION
- Every node and edge carries provenance: plan name, passage id, the verbatim source quote, and whether that quote came from the highlighted passage or only from the full plan.

**Guarding against hallucination (a key design point)**
- The LLM is forced to return JSON matching the schema (strict JSON-schema mode). Off-schema outputs are retried.
- Every node must cite a verbatim quote that is actually found in the text. Tools, steps, parameters, data formats and databases must be quoted from the highlighted passage itself, so the model cannot add tools from its own knowledge. Tool and database names must literally appear in the passage.
- Edges must connect allowed node types. For example, PRECEDES must link step to step. In the real run this rule dropped two bad edges ("assign taxonomy PRECEDES phyloseq/vegan").
- Everything that is rejected is logged under "dropped" so a human can review it.
- API responses are cached, so re-running is free and reproducible.

**Retrieval (query.py)**
- Keyword matching with a small synonym map. Plan titles are weighted heavily.
- It picks the most relevant plan(s) and that plan's chosen approach, collects everything connected to the approach, orders steps by PRECEDES, then lists tools, parameters, limitations and evidence quotes.
- If nothing is relevant enough, it says so. For example, "variant calling in human exomes" returns "fall back to publications" instead of returning unrelated content.

# 5. Results so far (real run, gpt-oss-120b)

- Graph: 28 nodes and 26 edges. DADA2 is merged across Shuang and Orlando. 2 edges were dropped for type violations, and 0 nodes were dropped as ungrounded.
- Example output of `query.py "16S full length PacBio amplicon taxonomy"`:
  ```
  == Plan: Shuang -- 16S full length PacBio, crabmeat shelf life
  Approach: Approach A
  Pipeline steps (in order):
    1. Remove primers and orient reads; input: reads
    2. quality-filter
    3. learn PacBio-specific error rates
    4. infer exact amplicon sequence variants (ASVs); output: ASVs
    5. remove chimeras
    6. assign taxonomy -- uses: SILVA (database)
  Tools/databases in this approach:
    - DADA2 [PacBio mode]  (also used in: Orlando)
    - phyloseq
    - vegan
  ```
- Token comparison. These are exact counts with the gpt-oss-120b tokenizer:

| Task | All 3 plans | Matching plan only | Graph context | Matching / graph |
|---|---|---|---|---|
| time course DE for bulk RNA seq | 5,254 | 1,196 (Yuwen) | 206 | 5.8× |
| 16S full length PacBio | 5,254 | 2,183 (Shuang) | 277 | 7.9× |
| 16S Illumina community assembly | 5,254 | 4,057 (Orlando + Shuang) | 556 | 7.3× |

- Honest caveats. Put these in the deck; don't hide them:
  - Fewer tokens does not yet mean the agent builds an equally correct pipeline. Accuracy has not been measured yet.
  - The graph only knows what was highlighted. Yuwen's highlight has no QC or alignment steps, and Orlando's highlight gives no step order.
  - The model skipped some relations, such as "chosen over" alternatives.
  - Three plans is a proof of concept, not an evaluation.

# 6. What my peer reviewers will run on Thursday (the focus of the talk)

Reviewers will run the graph-building and retrieval part of the pipeline on the cached extraction. This needs **no API key**, because the cached responses are included.

```bash
# setup
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
# 1. rebuild inputs, then extraction (served from cache)
.venv/bin/python prepare_data.py
.venv/bin/python extract.py
# 2. build the graph and open the interactive view
.venv/bin/python build_graph.py
.venv/bin/python visualize.py        # open graph.html in a browser, hover nodes for provenance
# 3. query it with a task of your choice
.venv/bin/python query.py "time course differential expression for bulk RNA seq"
# (optional) offline smoke test of every stage
bash tests/run_offline.sh
```

What I want reviewers to check and report back:
1. Does everything install and run as documented? Note any error messages.
2. Pick one plan (Yuwen, Shuang or Orlando) and compare the query output with the original highlighted text. Note any missing step or tool, any wrong order, or anything that isn't in the text.
3. Try 2–3 of your own task phrasings, including your own project's area. Does retrieval pick the right plan, or correctly say "fall back to publications"?
4. In graph.html, is the provenance shown on hover enough to trust each fact?
5. Optional: suggest a node or edge type the schema is missing.

Code location: [PLACEHOLDER: GitHub repo link or shared folder path]

# 7. Next steps (for one short slide)

1. Build a small hand-labelled gold set to measure extraction precision and recall.
2. Add the remaining class plans: GWAS/genomic prediction, genome reproduction and metatranscriptomic virome. Improve entity merging, for example "SILVA 138" vs "SILVA".
3. Run the agent comparison for Dr. Li. Use 5–10 pipeline tasks with reference answers, run a publications-only agent and a graph-assisted agent, and measure tokens, time and pipeline accuracy (step and tool overlap, order, and a rubric).
4. Expose the graph to agents as a tool (for example get_steps, get_alternatives), and link nodes to standard ontologies (EDAM, bio.tools).

# 8. Deck requirements

- **Length:** 7–8 slides for a 5-minute talk, about 30–45 seconds per slide. Suggested flow (adjust if you see a better story):
  1. Title: project title, [PLACEHOLDER: my name], course, date. Suggested title: "A Knowledge Graph of Bioinformatics Pipelines for AI Agents".
  2. Why: the motivation (section 3). Pipelines need expert decisions; agents reading papers is costly and error-prone.
  3. Source material: the three student projects as biological examples. Use one compact row or card each with organism/system, data type, question and chosen tools. Show that DADA2 is shared.
  4. Pipeline: the script flow as a clean left-to-right diagram, plus the schema (7 node types, 7 edge types) in compact form.
  5. Trust: the anti-hallucination grounding rules and provenance, with one concrete example of a dropped edge.
  6. Results: the example query output (shortened) and the token table, with the caveat stated on the slide.
  7. **Thursday peer review: what you will run.** This is the most important slide; it can be split over two slides. Show the commands and the 5 review questions. Make it readable from the back of the room.
  8. Limitations and next steps, ending with the agent-comparison question.
- **Visuals:**
  - Draw the pipeline and a small example subgraph (e.g. Shuang's ordered steps with DADA2 and SILVA attached) as real diagrams with shapes and arrows, not bullet text.
  - Use the same color per node type throughout: Approach purple, Step blue, Tool orange, Parameter grey, DataFormat green, Database gold, Constraint red.
  - Add an image placeholder on the pipeline or results slide labelled "[PLACEHOLDER: screenshot of graph.html]".
- **Style:**
  - Clean and academic, with a light background.
  - At most about 5 short bullets per slide, and no paragraphs on slides.
  - Use a monospace font for commands and code, at least 14 pt.
- **Speaker notes:** on every slide, written as what I will actually say, with a target time per slide adding up to about 5:00.
- **Honesty:** present the numbers exactly as given. Don't claim accuracy improvements. Label the token results as a token-count comparison only.
- **Output:** give me a downloadable .pptx file. After the file, list the placeholders I need to fill in.
