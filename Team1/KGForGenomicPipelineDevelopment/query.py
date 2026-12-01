"""Retrieve the subgraph relevant to a task and print it as ordered pipeline context for an agent.

Retrieval (deliberately simple, no embeddings):
  1. Expand task keywords with a small synonym map.
  2. Score each plan by keyword hits in its title + its nodes' names/descriptions/evidence.
  3. Keep the best plan(s) (>= 60% of the top score) and their chosen Approach
     (an Approach with a CHOSEN_OVER edge, else any Approach of that plan).
  4. Collect everything connected to the approach through that plan's edges, order steps by PRECEDES
     (topological sort), and attach tools, parameters, data formats, limitations,
     alternatives and evidence quotes.

Usage: python query.py "time course differential expression for bulk RNA seq" [--graph data/graph.json]
"""
import argparse
import re

import warnings

warnings.filterwarnings("ignore", message="networkx backend defined more than once")  # harmless venv quirk on this cluster
import networkx as nx  # noqa: E402

from build_graph import load_graph

STOP = {"for", "the", "and", "with", "of", "a", "an", "in", "to", "on", "using", "data", "analysis", "pipeline"}
SYNONYMS = {
    "rna seq": ["rnaseq", "transcript", "expression"],
    "time course": ["temporal", "time point", "timecourse"],
    "differential expression": ["deseq2", "differential"],
    "16s": ["amplicon", "asv", "taxonomy"],
    "microbiome": ["16s", "amplicon", "community"],
    "pacbio": ["full length", "long read"],
    "illumina": ["v3v4", "v3 v4", "paired end"],
}


def norm(s):
    return re.sub(r"\s+", " ", re.sub(r"[-_/(),;:]", " ", s.lower())).strip()


def keywords(task):
    t = norm(task)
    terms = {w for w in t.split() if w not in STOP and len(w) > 1}
    for phrase, syns in SYNONYMS.items():
        if phrase in t:
            terms.add(phrase)
            terms.update(syns)
    return terms


def node_text(d):
    return norm(" ".join([d["name"], d["description"]] + [p["source_text"] for p in d["provenance"]]))


def score_plans(g, terms):
    scores = {}
    for plan, title in g.graph.get("plans", {}).items():
        scores[plan] = 10 * sum(t in norm(title) for t in terms)  # title is the strongest domain signal
    for _, d in g.nodes(data=True):
        hits = sum(t in node_text(d) for t in terms)
        for plan in d["plans"]:
            scores[plan] = scores.get(plan, 0) + hits
    return scores


def neighbors(g, n, etypes, direction="out", plan=None):
    """Neighbours over the given edge types; with plan=, only edges that plan supports."""
    edges = g.out_edges(n, data=True) if direction == "out" else g.in_edges(n, data=True)
    return [(t if direction == "out" else s, d) for s, t, d in edges
            if d["type"] in etypes and (plan is None or plan in d["plans"])]


def by_type(g, nodes, t):
    return [n for n in nodes if g.nodes[n]["type"] == t]


def plan_context(g, plan):
    approaches = [n for n, d in g.nodes(data=True) if d["type"] == "Approach" and plan in d["plans"]]
    chosen = [a for a in approaches if neighbors(g, a, {"CHOSEN_OVER"})] or approaches
    lines = []
    for a in chosen:
        ad = g.nodes[a]
        rejected = [g.nodes[x]["name"] for x, _ in neighbors(g, a, {"CHOSEN_OVER"}, plan=plan)]
        lines.append(f"Approach: {ad['name']}" + (f"  (chosen over: {'; '.join(rejected)})" if rejected else ""))

        # members = every node connected to the approach through this plan's own edges
        plan_view = nx.Graph()
        plan_view.add_edges_from((u, v) for u, v, d in g.edges(data=True) if plan in d["plans"])
        members = nx.node_connected_component(plan_view, a) - {a} if a in plan_view else set()
        # other approaches (rejected alternatives) are reported via CHOSEN_OVER, not as members
        members = {m for m in members if g.nodes[m]["type"] != "Approach"}

        steps = by_type(g, members, "Step")
        order = nx.DiGraph()
        order.add_nodes_from(steps)
        for s in steps:
            for t, d in neighbors(g, s, {"PRECEDES"}):
                if t in order:
                    order.add_edge(s, t)
        try:
            ordered = list(nx.lexicographical_topological_sort(order, key=lambda n: g.nodes[n]["name"]))
        except nx.NetworkXUnfeasible:
            ordered = steps
        has_order = order.number_of_edges() > 0
        if not ordered:
            lines.append("Pipeline steps: none named in the highlighted text")
        else:
            lines.append("Pipeline steps" + (" (in order):" if has_order else " (no order stated in the text):"))
        step_tools = set()
        for i, s in enumerate(ordered, 1):
            uses = [m for m, _ in neighbors(g, s, {"USES"}, plan=plan)]
            step_tools.update(uses)
            parts = []
            for t in by_type(g, uses, "Tool"):
                params = [g.nodes[p]["name"] for p, _ in neighbors(g, t, {"USES"}, plan=plan) if g.nodes[p]["type"] == "Parameter"]
                parts.append(g.nodes[t]["name"] + (f" [{', '.join(params)}]" if params else ""))
            parts += [g.nodes[x]["name"] + " (database)" for x in by_type(g, uses, "Database")]
            parts += [g.nodes[x]["name"] + " (parameter)" for x in by_type(g, uses, "Parameter")]
            ins = [g.nodes[x]["name"] for x, _ in neighbors(g, s, {"REQUIRES_INPUT"}, plan=plan)]
            outs = [g.nodes[x]["name"] for x, _ in neighbors(g, s, {"PRODUCES"}, plan=plan)]
            line = f"  {i}. {g.nodes[s]['name']}"
            if parts:
                line += f" -- uses: {', '.join(parts)}"
            if ins:
                line += f"; input: {', '.join(ins)}"
            if outs:
                line += f"; output: {', '.join(outs)}"
            lines.append(line)

        other_tools = [x for x in members - step_tools if g.nodes[x]["type"] in ("Tool", "Database")]
        if other_tools:
            lines.append("Tools/databases in this approach (not tied to a specific step):")
            for t in sorted(other_tools, key=lambda n: g.nodes[n]["name"]):
                td = g.nodes[t]
                params = [g.nodes[p]["name"] for p, _ in neighbors(g, t, {"USES"}, plan=plan) if g.nodes[p]["type"] == "Parameter"]
                outs = [g.nodes[x]["name"] for x, _ in neighbors(g, t, {"PRODUCES"}, plan=plan)]
                extra = (f" [{', '.join(params)}]" if params else "") + (f" -> {', '.join(outs)}" if outs else "")
                also = [p for p in td["plans"] if p != plan]
                lines.append(f"  - {td['name']}{extra}" + (f"  (also used in: {', '.join(also)})" if also else ""))

        alts = set()
        for t in members | {a}:
            for x, _ in neighbors(g, t, {"ALTERNATIVE_TO"}, plan=plan) + neighbors(g, t, {"ALTERNATIVE_TO"}, "in", plan):
                alts.add(tuple(sorted((g.nodes[t]["name"], g.nodes[x]["name"]))))
        if alts:
            lines.append("Alternatives: " + "; ".join(f"{x} <-> {y}" for x, y in sorted(alts)))

        lims = set()
        for t in members | {a}:
            for c, _ in neighbors(g, t, {"HAS_LIMITATION"}, plan=plan):
                lims.add(f"{g.nodes[c]['name']} (affects {g.nodes[t]['name']})")
        if lims:
            lines.append("Limitations / constraints:")
            lines += [f"  - {x}" for x in sorted(lims)]

        quotes = sorted({p["source_text"] for n in members | {a} for p in g.nodes[n]["provenance"]
                         if p["plan"] == plan and p["from_highlight"]}, key=len, reverse=True)
        kept = []
        for q in quotes:  # drop quotes contained in a longer one
            if not any(q in k for k in kept):
                kept.append(q)
        lines.append("Evidence (verbatim from plan highlights):")
        lines += [f'  - "{q}"' for q in kept]
    return lines


def retrieve(g, task, min_frac=0.6, min_score=10):
    terms = keywords(task)
    scores = score_plans(g, terms)
    best = max(scores.values()) if scores else 0
    if best < min_score:
        return f"TASK: {task}\nNo plan in the graph is relevant enough (best score {best} < {min_score}); fall back to publications."
    plans = [p for p, s in sorted(scores.items(), key=lambda x: -x[1]) if s >= min_frac * best]
    out = [f"TASK: {task}", "PIPELINE CONTEXT FROM KNOWLEDGE GRAPH (student plans, highlighted passages only)"]
    for p in plans:
        out += ["", f"== Plan: {p} -- {g.graph['plans'].get(p, '')} (relevance score {scores[p]})"]
        out += plan_context(g, p)
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("task")
    ap.add_argument("--graph", default="data/graph.json")
    args = ap.parse_args()
    print(retrieve(load_graph(args.graph), args.task))


if __name__ == "__main__":
    main()
