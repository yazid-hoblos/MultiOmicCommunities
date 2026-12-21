#!/usr/bin/env bash
# Rebuild the layers, the per-layer partitions and the multi-layer consensus
# from the filtered backbones in data/. Results go to OUTDIR (default: output/),
# so the committed results in results/ are left untouched.
#
#   ./run_pipeline.sh [OUTDIR]
#
# Louvain is stochastic: a re-run gives partitions close to, not identical with,
# the committed ones. The miRNA layer is the slowest step (tens of minutes).
set -euo pipefail
cd "$(dirname "$0")"
OUT="${1:-output}"
mkdir -p "$OUT/layers" "$OUT/partitions"

echo "== 1. Restrict every layer to the shared gene set"
cp data/layers/coexpression.txt "$OUT/layers/coexpression.txt"   # defines the shared genes
python src/restrict_to_shared_genes.py data/layers/shared_genes.txt data/raw/ppi.txt      "$OUT/layers/ppi.txt"
python src/restrict_to_shared_genes.py data/layers/shared_genes.txt data/backbones/tf.txt    "$OUT/layers/tf.txt"
python src/restrict_to_shared_genes.py data/layers/shared_genes.txt data/backbones/mirna.txt "$OUT/layers/mirna.txt"

echo "== 2. Consensus clustering of each layer"
for layer in coexpression ppi tf mirna; do
  python src/consensus_clustering.py "$OUT/layers/$layer.txt" --name "$layer" --outdir "$OUT/partitions"
done

echo "== 3. Multi-layer consensus"
python src/multilayer_consensus.py --genes data/layers/shared_genes.txt \
  --partitions "$OUT"/partitions/{coexpression,ppi,tf,mirna}_consensus.txt \
  --output "$OUT/partitions/multilayer_consensus.txt"
