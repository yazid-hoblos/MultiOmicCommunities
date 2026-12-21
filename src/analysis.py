"""Summary tables and figures for the layers and their community structure.

Writes to ``results/tables`` and ``results/figures``:

* layer_statistics.tsv   size and density of every network, before and after
                         restriction to the shared gene set
* partitions.tsv         number and size of communities per partition
* nmi.tsv                normalised mutual information between partitions
* degree_distributions.png, community_sizes.png, nmi.png

Usage:
    python src/analysis.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
from sklearn.metrics import normalized_mutual_info_score

from common import LAYER_NAMES, LAYERS, communities, read_genes, read_network, read_partition

ROOT = Path(__file__).resolve().parent.parent
DATA, RESULTS = ROOT / "data", ROOT / "results"
TABLES, FIGURES, PARTITIONS = RESULTS / "tables", RESULTS / "figures", RESULTS / "partitions"

INK, INK_2, GRID, SERIES = "#191919", "#666666", "#e6e6e6", "#257de0"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.edgecolor": INK_2, "axes.labelcolor": INK_2, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "xtick.color": INK_2, "ytick.color": INK_2, "figure.dpi": 200,
})

FULL_NETWORKS = {  # network each layer was restricted from
    "coexpression": DATA / "layers" / "coexpression.txt",  # the alpha=0.02 backbone defines the gene set
    "ppi": DATA / "raw" / "ppi.txt",
    "tf": DATA / "backbones" / "tf.txt",
    "mirna": DATA / "backbones" / "mirna.txt",
}


def simple(graph):
    graph = nx.Graph(graph)
    graph.remove_edges_from(nx.selfloop_edges(graph))
    return graph


def describe(graph):
    n, m = graph.number_of_nodes(), graph.number_of_edges()
    return n, m, 2 * m / (n * (n - 1)), 2 * m / n


def layer_partitions():
    """Final partition of each layer: the consensus partition, else a single Louvain run."""
    found = {}
    for layer in LAYERS:
        for kind in ("consensus", "initial"):
            path = PARTITIONS / f"{layer}_{kind}.txt"
            if path.exists():
                found[layer] = (read_partition(path), kind)
                break
    multilayer = PARTITIONS / "multilayer_consensus.txt"
    if multilayer.exists():
        found["multilayer"] = (read_partition(multilayer), "consensus")
    return found


def write_tsv(path, header, rows):
    with open(path, "w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(x) for x in row) + "\n")


def layer_statistics(layers):
    rows = []
    for layer in LAYERS:
        full = describe(simple(read_network(FULL_NETWORKS[layer])))
        restricted = describe(layers[layer])
        rows.append([LAYER_NAMES[layer], *full[:2], *restricted[:2], f"{restricted[2]:.4f}", f"{restricted[3]:.1f}"])
    write_tsv(TABLES / "layer_statistics.tsv",
              ["layer", "genes_before", "edges_before", "genes_layer", "edges_layer", "density", "mean_degree"], rows)


def degree_figure(layers):
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.0), sharey=True)
    for ax, layer in zip(axes, LAYERS):
        degrees = np.array(sorted(d for _, d in layers[layer].degree()))
        ccdf = 1 - np.arange(len(degrees)) / len(degrees)
        ax.loglog(degrees, ccdf, color=SERIES, linewidth=2)
        ax.set_title(LAYER_NAMES[layer], fontsize=10, color=INK, loc="left")
        ax.set_xlabel("degree k")
    axes[0].set_ylabel("P(degree ≥ k)")
    fig.suptitle("Degree distributions of the four layers (3,924 shared genes)", x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGURES / "degree_distributions.png", bbox_inches="tight")
    plt.close(fig)


def label(name):
    return "Multi-layer" if name == "multilayer" else LAYER_NAMES[name]


def partition_figure_and_table(parts):
    names = list(parts)
    rows = []
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(names) + 1.1))
    for y, name in enumerate(reversed(names)):
        partition, kind = parts[name]
        sizes = np.array([len(g) for g in communities(partition)])
        rows.append([label(name), kind, len(partition), len(sizes), sizes.max(), int(np.median(sizes)), int((sizes == 1).sum())])
        jitter = np.random.default_rng(0).uniform(-0.18, 0.18, len(sizes))
        ax.scatter(sizes, y + jitter, s=22, color=SERIES, alpha=0.75, edgecolor="white", linewidth=0.6, zorder=3)
        ax.text(sizes.max() * 1.35, y, f"{len(sizes)} communities", va="center", color=INK_2, fontsize=9)
    ax.set_xscale("log")
    ax.set_yticks(range(len(names)), [label(n) for n in reversed(names)])
    ax.set_ylim(-0.6, len(names) - 0.4)
    ax.set_xlim(right=ax.get_xlim()[1] * 4)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("community size (genes, log scale)")
    ax.set_title("Community sizes per partition", loc="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGURES / "community_sizes.png", bbox_inches="tight")
    plt.close(fig)
    write_tsv(TABLES / "partitions.tsv",
              ["partition", "type", "genes", "communities", "largest", "median_size", "singletons"], reversed(rows))


def nmi_figure_and_table(parts):
    names = list(parts)
    matrix = np.ones((len(names), len(names)))
    rows = []
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if i < j:
                pa, pb = parts[a][0], parts[b][0]
                genes = sorted(set(pa) & set(pb))
                matrix[i, j] = matrix[j, i] = normalized_mutual_info_score([pa[g] for g in genes], [pb[g] for g in genes])
                rows.append([label(a), label(b), len(genes), f"{matrix[i, j]:.3f}"])
    write_tsv(TABLES / "nmi.tsv", ["partition_a", "partition_b", "shared_genes", "nmi"], rows)

    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    image = ax.imshow(matrix, cmap="Blues", vmin=0, vmax=1)
    for i in range(len(names)):
        for j in range(len(names)):
            ax.text(j, i, f"{matrix[i, j]:.2f}", ha="center", va="center", fontsize=9,
                    color="white" if matrix[i, j] > 0.6 else INK)
    ticks = [label(n).replace(" co-targeting", "\nco-targeting").replace("Protein-protein interaction", "PPI") for n in names]
    ax.set_xticks(range(len(names)), ticks, fontsize=8)
    ax.set_yticks(range(len(names)), ticks, fontsize=8)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="NMI")
    ax.set_title("Agreement between partitions (NMI on shared genes)", loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(FIGURES / "nmi.png", bbox_inches="tight")
    plt.close(fig)


def main():
    TABLES.mkdir(parents=True, exist_ok=True)
    FIGURES.mkdir(parents=True, exist_ok=True)
    genes = set(read_genes(DATA / "layers" / "shared_genes.txt"))
    layers = {layer: simple(read_network(DATA / "layers" / f"{layer}.txt")) for layer in LAYERS}
    assert all(set(g) <= genes for g in layers.values())

    layer_statistics(layers)
    degree_figure(layers)
    parts = layer_partitions()
    partition_figure_and_table(parts)
    nmi_figure_and_table(parts)
    print("tables:", *sorted(p.name for p in TABLES.iterdir()))
    print("figures:", *sorted(p.name for p in FIGURES.iterdir()))


if __name__ == "__main__":
    main()
