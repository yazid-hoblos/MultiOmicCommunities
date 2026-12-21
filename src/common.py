"""Small I/O helpers shared by the pipeline scripts.

File formats
------------
Networks    one edge per line: ``gene_a gene_b [weight]`` (tab or space separated).
Partitions  one community per line, genes separated by spaces.
Gene lists  one gene per line.
"""
from pathlib import Path

import networkx as nx

LAYERS = ("coexpression", "ppi", "tf", "mirna")

LAYER_NAMES = {
    "coexpression": "Co-expression",
    "ppi": "Protein-protein interaction",
    "tf": "TF co-targeting",
    "mirna": "miRNA co-targeting",
}


def read_network(path):
    """Read a weighted (or unweighted, weight=1) undirected edge list."""
    graph = nx.Graph()
    with open(path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2:
                continue
            weight = float(fields[2]) if len(fields) > 2 else 1.0
            graph.add_edge(fields[0], fields[1], weight=weight)
    return graph


def write_network(graph, path):
    """Write ``gene_a gene_b weight`` lines."""
    with open(path, "w") as handle:
        for u, v, weight in graph.edges(data="weight", default=1.0):
            handle.write(f"{u} {v} {weight:g}\n")


def read_genes(path):
    with open(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def read_partition(path):
    """Return a ``{gene: community_index}`` mapping."""
    partition = {}
    with open(path) as handle:
        for index, line in enumerate(line for line in handle if line.strip()):
            for gene in line.split():
                partition[gene] = index
    return partition


def communities(partition):
    """Group a ``{node: label}`` mapping into communities, largest first."""
    groups = {}
    for node, label in partition.items():
        groups.setdefault(label, []).append(node)
    return sorted((sorted(group) for group in groups.values()), key=lambda g: (-len(g), g[0]))


def write_partition(partition, path):
    """Write one community per line, largest community first."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        for group in communities(partition):
            handle.write(" ".join(group) + "\n")
