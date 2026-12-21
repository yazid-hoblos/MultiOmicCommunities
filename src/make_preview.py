"""Build docs/networks/preview.html, the network embedded in the landing page.

Takes the nodes and edges of the multi-layer consensus view, lays out each
layer separately (precomputed, so the page renders instantly without a physics
simulation) and arranges the four layers in a 2 x 2 grid. Genes keep the colour
of their multi-layer community, so the same colours recur across the layers.

Usage:
    python src/make_preview.py
"""
import json
import re
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parent.parent
SOURCE = ROOT / "docs" / "networks" / "multilayer_communities.html"
TARGET = ROOT / "docs" / "networks" / "preview.html"

LAYERS = [  # node-id suffix, title, edge colour (matches the landing page)
    ("", "Co-expression", "#c4533a"),
    ("-p", "Protein–protein interaction", "#3d6fa8"),
    ("-t", "TF co-targeting", "#c8961e"),
    ("-m", "miRNA co-targeting", "#9c4f8f"),
]
COMMUNITY_COLOURS = {  # muted, earthy versions of the original community colours
    "red": "#b9553f", "black": "#5f665a", "green": "#4f8a4b", "blue": "#2f7f8f",
    "purple": "#6c5aa8", "gray": "#a6a89a", "yellow": "#d3a032", "cyan": "#4aa3b0",
    "pink": "#d4859f", "orange": "#d9772b", "magenta": "#a44c8c",
}
BOX, GAP = 1000, 220  # size of each layer's panel and the space between panels


def load(name, text):
    return json.loads(re.search(rf"{name} = new vis\.DataSet\((\[.*?\])\);", text, re.S).group(1))


def layer_of(node_id):
    match = re.search(r"-[pmt]$", node_id)
    return match.group(0) if match else ""


def main():
    text = SOURCE.read_text()
    nodes, edges = load("nodes", text), load("edges", text)
    graph = nx.Graph()
    graph.add_nodes_from(n["id"] for n in nodes)
    graph.add_edges_from((e["from"], e["to"]) for e in edges if e["from"] != e["to"])

    position, labels = {}, []
    for index, (suffix, title, _) in enumerate(LAYERS):
        members = [n["id"] for n in nodes if layer_of(n["id"]) == suffix]
        layout = nx.forceatlas2_layout(graph.subgraph(members), max_iter=400, scaling_ratio=2.0,
                                       strong_gravity=True, gravity=0.5, seed=7)
        xs, ys = [p[0] for p in layout.values()], [p[1] for p in layout.values()]
        span = max(max(xs) - min(xs), max(ys) - min(ys))
        ox, oy = (index % 2) * (BOX + GAP), (index // 2) * (BOX + GAP)
        for node, (x, y) in layout.items():
            position[node] = (float(ox + (x - min(xs)) / span * BOX), float(oy + (y - min(ys)) / span * BOX))
        labels.append({"id": f"label{index}", "label": title, "x": ox + BOX / 2, "y": oy - 70,
                       "shape": "text", "font": {"size": 48, "color": "#5b6056", "face": "Georgia, serif"},
                       "fixed": True, "physics": False})

    out_nodes = [
        {"id": n["id"], "title": re.sub(r"-[pmt]$", "", n["id"]),
         "x": round(position[n["id"]][0], 1), "y": round(position[n["id"]][1], 1),
         "color": COMMUNITY_COLOURS.get(n["color"], "#9a9a95")}
        for n in nodes
    ] + labels
    edge_colour = {suffix: colour for suffix, _, colour in LAYERS}
    out_edges = [
        {"from": e["from"], "to": e["to"], "color": {"color": edge_colour[layer_of(e["from"])], "opacity": 0.22}}
        for e in edges if e["from"] != e["to"]
    ]

    TARGET.write_text(PAGE.replace("NODES", json.dumps(out_nodes, separators=(",", ":")))
                          .replace("EDGES", json.dumps(out_edges, separators=(",", ":"))))
    print(f"{TARGET.relative_to(ROOT)}: {len(out_nodes) - len(labels)} genes, {len(out_edges)} edges")


PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Multi-layer network preview</title>
<script src="https://cdnjs.cloudflare.com/ajax/libs/vis-network/9.1.2/dist/vis-network.min.js"></script>
<style>
  html, body { margin: 0; height: 100%; background: transparent; }
  #network { width: 100%; height: 100%; }
  div.vis-tooltip { font: 13px system-ui, sans-serif; padding: 4px 8px; border-radius: 6px; border: 1px solid #dcdccf; background: #fbfaf6; color: #1f241e; box-shadow: 0 6px 16px -10px rgba(31,36,30,.4); }
</style>
</head>
<body>
<div id="network"></div>
<script>
  const network = new vis.Network(document.getElementById("network"), {
    nodes: new vis.DataSet(NODES),
    edges: new vis.DataSet(EDGES)
  }, {
    physics: false,
    layout: { improvedLayout: false },
    nodes: { shape: "dot", size: 7, borderWidth: 1, color: { border: "#fbfaf6" } },
    edges: { width: 0.6, smooth: false, selectionWidth: 2 },
    interaction: { hover: true, tooltipDelay: 80, zoomView: false, dragView: true, hideEdgesOnDrag: true }
  });
  network.once("afterDrawing", () => network.fit({ animation: false }));
  window.addEventListener("resize", () => network.fit({ animation: false }));
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()
