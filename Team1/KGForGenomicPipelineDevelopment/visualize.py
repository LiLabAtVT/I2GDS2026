"""Interactive HTML view of the graph (pyvis). Nodes colored by type; hover shows provenance.

Usage: python visualize.py [--graph data/graph.json] [--out graph.html]
"""
import argparse
import textwrap

from build_graph import load_graph  # first: it silences a harmless networkx warning
from pyvis.network import Network  # noqa: E402

COLORS = {
    "Approach": "#7b4fd6", "Step": "#2a7de1", "Tool": "#e8743b", "Parameter": "#9e9e9e",
    "DataFormat": "#19a979", "Database": "#c9a227", "Constraint": "#d64550",
}
SHAPES = {"Approach": "star", "Constraint": "triangle", "Database": "database", "DataFormat": "box"}


def wrap(s, width=70):
    return "\n".join(textwrap.wrap(s, width))


def provenance_text(prov):
    lines = []
    for p in prov:
        where = "highlight" if p["from_highlight"] else "full plan (context)"
        lines.append(f"[{p['plan']}, {where}]\n\"{wrap(p['source_text'])}\"")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", default="data/graph.json")
    ap.add_argument("--out", default="graph.html")
    args = ap.parse_args()
    g = load_graph(args.graph)

    net = Network(height="850px", width="100%", directed=True, cdn_resources="remote", bgcolor="#ffffff")
    for n, d in g.nodes(data=True):
        title = f"{d['name']}  ({d['type']})\nPlans: {', '.join(d['plans'])}\n\n{wrap(d['description'])}\n\nProvenance:\n{provenance_text(d['provenance'])}"
        net.add_node(n, label=d["name"], title=title, color=COLORS[d["type"]], shape=SHAPES.get(d["type"], "dot"),
                     size=14 + 6 * len(d["plans"]), borderWidth=3 if len(d["plans"]) > 1 else 1)
    for s, t, d in g.edges(data=True):
        title = f"{d['type']}\n{provenance_text(d['provenance'])}"
        net.add_edge(s, t, label=d["type"], title=title, arrows="to", font={"size": 9, "color": "#666"},
                     dashes=d["type"] in ("ALTERNATIVE_TO", "CHOSEN_OVER"))
    net.set_options('{"physics": {"barnesHut": {"springLength": 160, "avoidOverlap": 0.3}}, '
                    '"interaction": {"hover": true, "tooltipDelay": 100}}')
    net.write_html(args.out, notebook=False)

    legend = "".join(f'<span style="margin-right:14px"><span style="display:inline-block;width:12px;height:12px;'
                     f'background:{c};border-radius:2px;margin-right:4px"></span>{t}</span>' for t, c in COLORS.items())
    header = (f'<div style="font:14px sans-serif;padding:8px 12px">{legend}<br><small>Hover a node or edge for '
              f'provenance. Thick border / larger node = shared by several plans. Dashed = alternative / chosen-over.</small></div>')
    html = open(args.out).read().replace("<body>", "<body>" + header, 1)
    open(args.out, "w").write(html)
    print(f"wrote {args.out} ({g.number_of_nodes()} nodes, {g.number_of_edges()} edges)")


if __name__ == "__main__":
    main()
