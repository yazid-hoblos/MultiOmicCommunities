"""Consensus clustering of a network layer with the Louvain method.

Implements the consensus procedure of Lancichinetti & Fortunato, "Consensus
clustering in complex networks", Sci. Rep. 2, 336 (2012):

1. Partition the network ``n_runs`` times with Louvain (a stochastic method).
2. Build the consensus matrix ``D``: ``D_ij`` is the fraction of partitions in
   which genes ``i`` and ``j`` fall in the same community.
3. Set entries of ``D`` below ``threshold`` to zero.
4. Partition the weighted network defined by ``D`` ``n_runs`` times and repeat
   from step 2 until all partitions agree (``D`` is block-diagonal with 0/1 entries).

The same procedure, started from the four per-layer partitions instead of
Louvain runs, gives the multi-layer consensus (see ``multilayer_consensus.py``).

Usage:
    python src/consensus_clustering.py data/layers/ppi.txt --name ppi --outdir results/partitions
"""
import argparse
from collections import Counter

import community as community_louvain  # python-louvain
import networkx as nx
import numpy as np

from common import read_network, write_partition


def louvain_partitions(graph, n_runs, rng):
    """Run Louvain ``n_runs`` times with independent seeds."""
    return [
        community_louvain.best_partition(graph, weight="weight", random_state=int(rng.integers(2**31 - 1)))
        for _ in range(n_runs)
    ]


def co_occurrence(partitions, nodes):
    """Fraction of partitions in which each pair of nodes shares a community.

    Nodes missing from a partition (e.g. genes absent from a layer) never
    share a community in that partition.
    """
    index = {node: i for i, node in enumerate(nodes)}
    matrix = np.zeros((len(nodes), len(nodes)), dtype=np.float32)
    for partition in partitions:
        labels = np.full(len(nodes), -1)
        for node, label in partition.items():
            labels[index[node]] = label
        present = labels >= 0
        matrix += (labels[:, None] == labels[None, :]) & present[:, None] & present[None, :]
    np.fill_diagonal(matrix, 0)
    return matrix / len(partitions)


def matrix_to_graph(matrix, threshold):
    """Weighted graph on node indices from the thresholded consensus matrix."""
    graph = nx.Graph()
    graph.add_nodes_from(range(len(matrix)))
    for i in range(len(matrix) - 1):  # row by row, to keep memory low on dense consensus matrices
        row = matrix[i, i + 1:]
        cols = np.flatnonzero((row >= threshold) & (row > 0))
        graph.add_weighted_edges_from((i, i + 1 + int(j), float(row[j])) for j in cols)
    return graph


def _signature(partition):
    return frozenset(frozenset(group) for group in _groups(partition))


def _groups(partition):
    groups = {}
    for node, label in partition.items():
        groups.setdefault(label, set()).add(node)
    return groups.values()


def consensus(partitions, nodes, n_runs=10, threshold=0.1, seed=0, max_iter=30, verbose=True):
    """Iterate the consensus procedure from a list of starting partitions."""
    rng = np.random.default_rng(seed)
    for iteration in range(1, max_iter + 1):
        graph = matrix_to_graph(co_occurrence(partitions, nodes), threshold)
        runs = louvain_partitions(graph, n_runs, rng)
        partitions = [{nodes[i]: label for i, label in run.items()} for run in runs]
        signatures = Counter(_signature(p) for p in partitions)
        if verbose:
            sizes = sorted({len(set(p.values())) for p in partitions})
            print(f"  iteration {iteration}: {graph.number_of_edges()} consensus edges, "
                  f"{len(signatures)} distinct partition(s), communities {sizes}")
        if len(signatures) == 1:
            return partitions[0]
    most_common = signatures.most_common(1)[0][0]
    print(f"  no full agreement after {max_iter} iterations; keeping the most frequent partition")
    return next(p for p in partitions if _signature(p) == most_common)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("network", help="weighted edge list of one layer")
    parser.add_argument("--name", required=True, help="layer name used for output files")
    parser.add_argument("--outdir", default="results/partitions")
    parser.add_argument("--runs", type=int, default=10, help="Louvain runs per round (default 10)")
    parser.add_argument("--threshold", type=float, default=0.1, help="consensus threshold tau (default 0.1)")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    graph = read_network(args.network)
    nodes = sorted(graph.nodes())
    print(f"{args.name}: {graph.number_of_nodes()} genes, {graph.number_of_edges()} edges")

    rng = np.random.default_rng(args.seed)
    initial = louvain_partitions(graph, args.runs, rng)
    write_partition(initial[0], f"{args.outdir}/{args.name}_initial.txt")
    print(f"  single Louvain run: {len(set(initial[0].values()))} communities")

    final = consensus(initial, nodes, args.runs, args.threshold, seed=args.seed + 1)
    write_partition(final, f"{args.outdir}/{args.name}_consensus.txt")
    print(f"  consensus: {len(set(final.values()))} communities")


if __name__ == "__main__":
    main()
