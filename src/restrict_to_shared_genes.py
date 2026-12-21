"""Restrict a network to a shared gene set, so that all layers have the same nodes.

An edge is kept when both genes are in the gene set; self-loops are dropped.
Lines are copied unchanged, so the output keeps the input's format.

Usage:
    python src/restrict_to_shared_genes.py GENES NETWORK OUTPUT
"""
import argparse

from common import read_genes


def restrict(network_path, genes, output_path):
    kept = total = 0
    with open(network_path) as source, open(output_path, "w") as target:
        for line in source:
            fields = line.split()
            if len(fields) < 2:
                continue
            total += 1
            a, b = fields[0], fields[1]
            if a != b and a in genes and b in genes:
                target.write(line)
                kept += 1
    return kept, total


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("genes", help="gene list, one gene per line")
    parser.add_argument("network", help="edge list to restrict")
    parser.add_argument("output", help="restricted edge list to write")
    args = parser.parse_args()

    kept, total = restrict(args.network, set(read_genes(args.genes)), args.output)
    print(f"{args.network}: kept {kept}/{total} edges")


if __name__ == "__main__":
    main()
