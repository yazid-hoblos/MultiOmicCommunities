"""Global-threshold filter: keep only edges whose weight is at least ``threshold``.

This is the simple alternative to the disparity filter. On dense co-targeting
and co-expression networks it removes nodes together with links, which is why
the disparity filter was preferred.

Usage:
    python src/global_filter.py NETWORK OUTPUT --threshold 0.3
"""
import argparse

import networkx as nx

from common import read_network, write_network


def global_threshold(graph, threshold):
    kept = nx.Graph()
    kept.add_weighted_edges_from(
        (u, v, w) for u, v, w in graph.edges(data="weight") if w >= threshold
    )
    return kept


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("network", help="weighted edge list")
    parser.add_argument("output", help="filtered edge list to write")
    parser.add_argument("--threshold", type=float, required=True)
    args = parser.parse_args()

    graph = read_network(args.network)
    kept = global_threshold(graph, args.threshold)
    write_network(kept, args.output)
    print(f"threshold={args.threshold}: kept {kept.number_of_edges()}/{graph.number_of_edges()} edges, "
          f"{kept.number_of_nodes()}/{graph.number_of_nodes()} nodes")


if __name__ == "__main__":
    main()
