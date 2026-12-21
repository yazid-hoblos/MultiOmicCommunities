"""Extract the backbone of a weighted network with the disparity filter.

Serrano, Boguñá & Vespignani, "Extracting the multiscale backbone of complex
weighted networks", PNAS 106 (2009).

For a node ``i`` of degree ``k`` and strength ``s``, the normalised weight of
edge ``(i, j)`` is ``p = w_ij / s``. Under the null hypothesis that the weights
of ``i`` are distributed uniformly at random, the probability of observing a
value at least this large is

    alpha_ij = (1 - p) ** (k - 1)

An edge is kept when ``alpha_ij < alpha`` for at least one of its endpoints
(nodes of degree 1 are not tested). The closed form above is equivalent to the
numerical integral ``1 - (k - 1) * integral_0^p (1 - x)^(k - 2) dx`` used in the
Gene4x pipeline (Cantini et al., 2015), from which this filter was adapted.

Usage:
    python src/disparity_filter.py NETWORK OUTPUT --alpha 0.02
"""
import argparse

import networkx as nx

from common import read_network, write_network


def disparity_backbone(graph, alpha):
    strength = dict(graph.degree(weight="weight"))
    degree = dict(graph.degree())

    def significant(node, weight):
        k = degree[node]
        return k > 1 and (1 - weight / strength[node]) ** (k - 1) < alpha

    backbone = nx.Graph()
    for u, v, weight in graph.edges(data="weight"):
        if significant(u, weight) or significant(v, weight):
            backbone.add_edge(u, v, weight=weight)
    return backbone


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("network", help="weighted edge list")
    parser.add_argument("output", help="backbone edge list to write")
    parser.add_argument("--alpha", type=float, required=True, help="significance level, e.g. 0.02")
    args = parser.parse_args()

    graph = read_network(args.network)
    backbone = disparity_backbone(graph, args.alpha)
    write_network(backbone, args.output)
    print(f"alpha={args.alpha}: kept {backbone.number_of_edges()}/{graph.number_of_edges()} edges, "
          f"{backbone.number_of_nodes()}/{graph.number_of_nodes()} nodes")


if __name__ == "__main__":
    main()
