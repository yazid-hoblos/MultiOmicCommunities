"""Combine per-layer partitions into a multi-layer consensus partition.

The four layer partitions (co-expression, PPI, TF and miRNA co-targeting) play
the role of the starting partitions of the consensus procedure: two genes are
linked with weight equal to the fraction of layers in which they share a
community, and the resulting network is clustered until the partitions agree.
Genes absent from a layer simply contribute no co-membership for that layer.

Usage:
    python src/multilayer_consensus.py --genes data/layers/shared_genes.txt \\
        --partitions results/partitions/{coexpression,ppi,tf,mirna}_consensus.txt \\
        --output results/partitions/multilayer_consensus.txt
"""
import argparse

from common import read_genes, read_partition, write_partition
from consensus_clustering import consensus


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--genes", required=True, help="shared gene set, one gene per line")
    parser.add_argument("--partitions", nargs="+", required=True, help="one partition file per layer")
    parser.add_argument("--output", required=True)
    parser.add_argument("--runs", type=int, default=10, help="Louvain runs per round (default 10)")
    parser.add_argument("--threshold", type=float, default=0.1, help="consensus threshold tau (default 0.1)")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    genes = sorted(read_genes(args.genes))
    shared = set(genes)
    layers = []
    for path in args.partitions:
        partition = {g: c for g, c in read_partition(path).items() if g in shared}
        layers.append(partition)
        print(f"{path}: {len(set(partition.values()))} communities over {len(partition)} genes")

    final = consensus(layers, genes, args.runs, args.threshold, seed=args.seed)
    write_partition(final, args.output)
    print(f"multi-layer consensus: {len(set(final.values()))} communities over {len(final)} genes")


if __name__ == "__main__":
    main()
