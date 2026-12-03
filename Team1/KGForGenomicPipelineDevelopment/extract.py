"""Extract schema nodes/edges from highlighted passages with an LLM (Groq API).

One passage = one plan's highlighted section in data/highlights.md.
The full plan text is sent as context only; every node must be supported by a
verbatim quote, and Tool/Step/Parameter/DataFormat/Database nodes must be quoted
from the highlighted passage itself. Anything that fails these checks is dropped
(and listed under "dropped" in the output) instead of entering the graph.

Usage: python extract.py [--model openai/gpt-oss-120b] [--plans Yuwen Shuang Orlando]
Needs GROQ_API_KEY in the environment unless every call is cached.
"""
import argparse
import copy
import hashlib
import json
import os
import re
import sys
from pathlib import Path

from schema import EDGE_ENDPOINTS, STRICT_TYPES, ExtractionResult, normalize, schema_prompt

DEFAULT_PLANS = ["Yuwen", "Shuang", "Orlando"]
CACHE = Path("cache")
DEFAULT_MODEL = "openai/gpt-oss-120b"

SYSTEM = f"""You extract a knowledge graph of bioinformatics tools and pipeline steps from student pipeline plans.

{schema_prompt()}

Rules:
- Extract ONLY entities and relations stated in the <highlighted_passage>. The <full_plan> is context for disambiguation (e.g. which approach a fragment belongs to, or which alternative approach was rejected); do not extract tools or steps that appear only in the full plan.
- Never add tools, steps, databases or parameters from your own knowledge, even if they are standard for this kind of analysis.
- "evidence" must be copied verbatim (exact characters) from the passage, or from the full plan only for Approach/Constraint nodes and CHOSEN_OVER/ALTERNATIVE_TO edges.
- Use short canonical names (e.g. "DADA2", "SILVA", "remove chimeras"). Put tool modes like "PacBio mode" in Parameter nodes, not in the tool name.
- Emit PRECEDES edges only where the text gives an order (a sequence of steps, "then", "downstream").
- Every edge endpoint must be the exact name of a node you emitted."""


def parse_highlights(path, plans):
    """Return {plan: (title, passage_text)} for the requested plans."""
    sections = re.split(r"^## ", Path(path).read_text(), flags=re.M)[1:]
    out = {}
    for sec in sections:
        header, _, body = sec.partition("\n")
        plan, _, title = header.partition(":")
        plan, title = plan.strip(), title.strip()
        if plan in plans:
            bullets = [ln[2:].strip() for ln in body.splitlines() if ln.startswith("- ")]
            out[plan] = (title, "\n".join(bullets))
    missing = set(plans) - set(out)
    if missing:
        sys.exit(f"No highlights found for: {sorted(missing)}")
    return out


def _norm_text(s):
    s = s.lower().replace("–", "-").replace("—", "-").replace("−", "-")
    s = s.replace("‘", "'").replace("’", "'").replace("“", '"').replace("”", '"')
    return re.sub(r"\s+", " ", s).strip()


def ground(result, passage, plan_text):
    """Keep only nodes/edges whose evidence is verbatim in the source. Returns (nodes, edges, dropped)."""
    p, full = _norm_text(passage), _norm_text(plan_text)
    keep_nodes, dropped = {}, []
    for n in result.nodes:
        ev = _norm_text(n.evidence)
        in_hl = bool(ev) and ev in p
        in_plan = bool(ev) and ev in full
        name_in_hl = normalize(n.name) in normalize(passage)
        if n.type in STRICT_TYPES:
            ok = in_hl and (n.type not in ("Tool", "Database") or name_in_hl)
        else:
            ok = in_hl or in_plan
        if ok:
            keep_nodes[n.name] = dict(n.model_dump(), from_highlight=in_hl)
        else:
            dropped.append({"kind": "node", **n.model_dump(), "reason": "evidence/name not found in source text"})
    keep_edges = []
    for e in result.edges:
        ev = _norm_text(e.evidence)
        if e.source not in keep_nodes or e.target not in keep_nodes:
            dropped.append({"kind": "edge", **e.model_dump(), "reason": "endpoint not a kept node"})
        elif (keep_nodes[e.source]["type"] not in EDGE_ENDPOINTS[e.type][0]
              or keep_nodes[e.target]["type"] not in EDGE_ENDPOINTS[e.type][1]):
            dropped.append({"kind": "edge", **e.model_dump(), "reason": (
                f"{e.type} not allowed from {keep_nodes[e.source]['type']} to {keep_nodes[e.target]['type']}")})
        elif not ev or (ev not in p and ev not in full):
            dropped.append({"kind": "edge", **e.model_dump(), "reason": "evidence not found in source text"})
        else:
            keep_edges.append(dict(e.model_dump(), from_highlight=ev in p))
    return list(keep_nodes.values()), keep_edges, dropped


def load_fixture(fixture_dir, plan):
    """Hand-written stand-in for an API response, used only to test the pipeline offline."""
    rec = json.loads((Path(fixture_dir) / f"{plan}.json").read_text())
    print(f"  [FIXTURE - not model output] {fixture_dir}/{plan}.json")
    return rec


def strict_schema(schema):
    """Groq strict JSON-schema mode needs additionalProperties=false and every field required."""
    schema = copy.deepcopy(schema)

    def walk(o):
        if isinstance(o, dict):
            if o.get("type") == "object":
                o["additionalProperties"] = False
                o["required"] = list(o.get("properties", {}))
            for v in o.values():
                walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
    walk(schema)
    return schema


def load_env():
    """Read KEY=value lines from the project's .env into os.environ. A variable already exported wins.

    KG_ENV_FILE overrides the path (the offline test sets it to /dev/null so it never uses a real key).
    """
    path = Path(os.environ.get("KG_ENV_FILE", Path(__file__).with_name(".env")))
    if not path.is_file():
        return
    for line in path.read_text().splitlines():
        key, sep, value = line.strip().partition("=")
        if sep and key and not key.startswith("#"):
            os.environ.setdefault(key.removeprefix("export ").strip(), value.strip().strip("\"'"))


def groq_chat(model, messages, retry_temperature_step=0.3, **kwargs):
    """One Groq chat completion: key check, client creation and retry on schema-validation 400s.

    Shared by extract.py and query.py --answer. Attempt n runs at temperature
    n * retry_temperature_step (0, 0.3, 0.6 for extraction; pass 0 to always use 0).
    """
    load_env()
    if not os.environ.get("GROQ_API_KEY"):
        sys.exit("GROQ_API_KEY is not set. Run: export GROQ_API_KEY=...  (the key is never printed or saved)")
    import groq  # imported lazily so cached/fixture runs need no credentials

    client = groq.Groq()
    for attempt in range(3):  # Groq rejects (400) generations that break the schema; just retry
        try:
            return client.chat.completions.create(
                model=model, temperature=retry_temperature_step * attempt, messages=messages, **kwargs)
        except groq.AuthenticationError:
            sys.exit("Groq rejected the API key (401). Check GROQ_API_KEY.")
        except groq.BadRequestError as err:
            if "json_validate_failed" not in str(err) or attempt == 2:
                raise
            print(f"  [retry {attempt + 1}] output did not match schema")


def call_llm(model, plan, passage, plan_text):
    user = (
        f"<full_plan name=\"{plan}\">\n{plan_text}\n</full_plan>\n\n"
        f"<highlighted_passage plan=\"{plan}\">\n{passage}\n</highlighted_passage>\n\n"
        "Extract the nodes and edges from the highlighted passage."
    )
    key = hashlib.sha256(json.dumps([model, SYSTEM, user, ExtractionResult.model_json_schema()]).encode()).hexdigest()[:16]
    cache_file = CACHE / f"{plan}-{key}.json"
    if cache_file.exists():
        print(f"  [cache hit] {cache_file}")
        return json.loads(cache_file.read_text())

    resp = groq_chat(
        model,
        [{"role": "system", "content": SYSTEM}, {"role": "user", "content": user}],
        reasoning_effort="medium",
        max_completion_tokens=16000,
        response_format={"type": "json_schema", "json_schema": {
            "name": "extraction", "strict": True, "schema": strict_schema(ExtractionResult.model_json_schema())}},
    )
    choice = resp.choices[0]
    if choice.finish_reason != "stop":
        sys.exit(f"Extraction for {plan} incomplete (finish_reason={choice.finish_reason})")
    result = ExtractionResult.model_validate_json(choice.message.content)
    record = {
        "model": resp.model,
        "usage": {"input_tokens": resp.usage.prompt_tokens, "output_tokens": resp.usage.completion_tokens},
        "result": result.model_dump(),
    }
    CACHE.mkdir(exist_ok=True)
    cache_file.write_text(json.dumps(record, indent=2))
    print(f"  [api] {resp.usage.prompt_tokens} in / {resp.usage.completion_tokens} out tokens -> {cache_file}")
    return record


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=DEFAULT_MODEL)
    ap.add_argument("--plans", nargs="+", default=DEFAULT_PLANS)
    ap.add_argument("--highlights", default="data/highlights.md")
    ap.add_argument("--out", default="data/extracted.json")
    ap.add_argument("--fixture", help="offline test: read hand-written responses from this dir instead of the API")
    args = ap.parse_args()

    passages = parse_highlights(args.highlights, args.plans)
    out = []
    for plan, (title, passage) in passages.items():
        print(f"{plan}: extracting from {len(passage)} chars of highlights")
        plan_text = Path(f"data/plans/{plan}.txt").read_text()
        if args.fixture:
            rec = load_fixture(args.fixture, plan)
        else:
            rec = call_llm(args.model, plan, passage, plan_text)
        nodes, edges, dropped = ground(ExtractionResult(**rec["result"]), passage, plan_text)
        print(f"  kept {len(nodes)} nodes, {len(edges)} edges; dropped {len(dropped)}")
        out.append({
            "plan": plan, "title": title, "passage_id": f"{plan}-1", "passage": passage, "model": rec["model"],
            "usage": rec["usage"], "nodes": nodes, "edges": edges, "dropped": dropped,
        })
    Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
