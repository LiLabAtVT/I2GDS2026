"""Build a NetworkX graph from data/extracted.json, merging duplicate entities across plans.

Merge rule: same node type + same normalized name (lowercase, alphanumerics only),
after applying the small ALIASES map. Each merged node/edge keeps one provenance
record per plan mention.

Usage: python build_graph.py [--input data/extracted.json] [--outdir data]
"""
import argparse
import json
from pathlib import Path

import warnings

warnings.filterwarnings("ignore", message="networkx backend defined more than once")  # harmless venv quirk on this cluster
import networkx as nx  # noqa: E402

from schema import node_id, normalize

# normalized name -> canonical normalized name (extend as more plans are added)
ALIASES = {
    "dada2pacbiomode": "dada2",
    "silva138": "silva",
    "silvassur138": "silva",
    "amplicesequencevariants": "asvs",
    "ampliconsequencevariants": "asvs",
    "asv": "asvs",
    "asvtable": "asvs",
    "deseq2lrt": "deseq2",
}


def canonical_id(node_type, name):
    key = normalize(name)
    return node_id(node_type, ALIASES.get(key, key))


def build(records):
    g = nx.MultiDiGraph(plans={r["plan"]: r.get("title", "") for r in records})
    for rec in records:
        name_to_id = {}
        for n in rec["nodes"]:
            nid = canonical_id(n["type"], n["name"])
            name_to_id[n["name"]] = nid
            prov = {"plan": rec["plan"], "passage_id": rec["passage_id"],
                    "source_text": n["evidence"], "from_highlight": n["from_highlight"]}
            if nid not in g:
                g.add_node(nid, name=n["name"], type=n["type"], description=n["description"], provenance=[])
            g.nodes[nid]["provenance"].append(prov)
        for e in rec["edges"]:
            s, t = name_to_id[e["source"]], name_to_id[e["target"]]
            prov = {"plan": rec["plan"], "passage_id": rec["passage_id"],
                    "source_text": e["evidence"], "from_highlight": e["from_highlight"]}
            if g.has_edge(s, t, key=e["type"]):
                g.edges[s, t, e["type"]]["provenance"].append(prov)
            else:
                g.add_edge(s, t, key=e["type"], type=e["type"], provenance=[prov])
    for _, d in g.nodes(data=True):
        d["plans"] = sorted({p["plan"] for p in d["provenance"]})
    for _, _, d in g.edges(data=True):
        d["plans"] = sorted({p["plan"] for p in d["provenance"]})
    return g


def to_graphml_safe(g):
    """GraphML only stores scalars, so lists are written as JSON / comma-joined strings."""
    h = nx.MultiDiGraph(plans=json.dumps(g.graph.get("plans", {})))
    for n, d in g.nodes(data=True):
        h.add_node(n, **{**d, "provenance": json.dumps(d["provenance"]), "plans": ",".join(d["plans"])})
    for s, t, k, d in g.edges(keys=True, data=True):
        h.add_edge(s, t, key=k, **{**d, "provenance": json.dumps(d["provenance"]), "plans": ",".join(d["plans"])})
    return h


def to_node_link(g):
    """graph.json always stores edges under "links". networkx >= 3.4 takes edges= (and 3.6+ defaults
    to "edges"); older versions have no such argument and already use "links"."""
    try:
        return nx.node_link_data(g, edges="links")
    except TypeError:
        return nx.node_link_data(g)


def load_graph(path="data/graph.json"):
    data = json.loads(Path(path).read_text())
    try:
        return nx.node_link_graph(data, directed=True, multigraph=True, edges="links")
    except TypeError:  # networkx < 3.4
        return nx.node_link_graph(data, directed=True, multigraph=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default="data/extracted.json")
    ap.add_argument("--outdir", default="data")
    args = ap.parse_args()
    g = build(json.loads(Path(args.input).read_text()))
    out = Path(args.outdir)
    (out / "graph.json").write_text(json.dumps(to_node_link(g), indent=1))
    nx.write_graphml(to_graphml_safe(g), out / "graph.graphml")

    shared = [(d["name"], d["type"], d["plans"]) for _, d in g.nodes(data=True) if len(d["plans"]) > 1]
    print(f"{g.number_of_nodes()} nodes, {g.number_of_edges()} edges")
    print("node types:", dict(sorted(_count(d["type"] for _, d in g.nodes(data=True)).items())))
    print("edge types:", dict(sorted(_count(d["type"] for _, _, d in g.edges(data=True)).items())))
    print("merged across plans:", shared or "none")
    print(f"wrote {out/'graph.json'} and {out/'graph.graphml'}")


def _count(it):
    c = {}
    for x in it:
        c[x] = c.get(x, 0) + 1
    return c


if __name__ == "__main__":
    main()
