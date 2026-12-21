# MultiOmicCommunities

<p align="center">
  <a href="https://yazid-hoblos.github.io/MultiOmicCommunities/">
    <img src="docs/assets/network_preview.png" width="640" alt="The four layers of the multi-network, genes coloured by multi-layer consensus community: click to open the interactive version">
  </a>
</p>

<h3 align="center">
  <a href="https://yazid-hoblos.github.io/MultiOmicCommunities/">🔗 Explore the interactive networks →</a>
</h3>

<p align="center"><sub>Four layers of the same genes, coloured by their multi-layer consensus community. Click the image to open the interactive version.</sub></p>

Community detection in a four-layer gene multi-network that combines **co-expression**, **protein–protein interaction**, **transcription-factor co-targeting** and **miRNA co-targeting**. The goal is to find groups of genes that are linked by several kinds of regulatory and functional evidence at once.

The approach follows Cantini et al., *Detection of gene communities in multi-networks reveals cancer drivers*, [Sci. Rep. 5, 17386 (2015)](https://doi.org/10.1038/srep17386). Each layer is sparsified to its significant backbone, the layers are aligned on a shared gene set, and consensus clustering is applied within each layer and then across the layers.

## Pipeline

```mermaid
flowchart LR
    A[Co-expression] --> F[Disparity filter<br/>backbone]
    C[TF co-targeting] --> F
    D[miRNA co-targeting] --> F
    F --> G[Restrict to<br/>3,924 shared genes]
    B[Protein–protein<br/>interaction] --> G
    G --> H[Consensus clustering<br/>per layer]
    H --> I[Multi-layer<br/>consensus]
```

1. **Backbone extraction.** The co-targeting and co-expression networks are dense and weighted, which makes community detection unreliable. Each one is sparsified with the disparity filter (Serrano et al., 2009). For every node, an edge is kept if its share of that node's total weight is unlikely under a uniform null model: `α_ij = (1 − p_ij)^(k−1) < α`. The co-expression backbone uses α = 0.02.
2. **Shared gene set.** The 3,924 genes of the co-expression backbone form the common node set, and every other layer is restricted to edges between these genes.
3. **Per-layer communities.** Each layer is partitioned with Louvain using consensus clustering (Lancichinetti & Fortunato, 2012). The network is partitioned 10 times, pairs of genes are weighted by how often they share a community (entries below τ = 0.1 are dropped), and the resulting consensus network is re-partitioned until all runs agree.
4. **Multi-layer consensus.** The four layer partitions are combined with the same consensus procedure. Two genes are linked by the fraction of layers in which they share a community.

## Data

| Layer | Edge meaning | Source | Genes / edges before restriction | Genes / edges in the layer |
|---|---|---|---|---|
| Co-expression | mutual information between expression profiles of tumour samples | microarray expression data, mutual-information network (ARACNE format) | 3,924 / 32,053 | 3,924 / 32,053 |
| Protein–protein interaction | experimentally supported binding | PrePPI-derived network distributed with [Gene4x](https://github.com/lcan88/Gene4x) | 12,005 / 78,645 | 3,277 / 12,763 |
| TF co-targeting | number of shared transcription factors | ENCODE ChIP-seq TF–target interactions (Gene4x data release) | 2,548 / 146,328 | 1,025 / 27,799 |
| miRNA co-targeting | number of shared miRNAs | miRNA–target interactions found in ≥ 2 of miRTarBase, PicTar, microRNA.org, PITA and TargetScan (Gene4x data release) | 5,127 / 207,329 | 3,097 / 84,818 |

The "before" columns refer to the disparity-filter backbones in `data/backbones/` (and to the raw PPI network). The unfiltered co-expression and co-targeting networks are not included because of their size. `data/backbones/coexpression_alpha0.04.txt` is the co-expression backbone at a looser threshold (5,805 genes, 144,298 edges), kept for comparison with the α = 0.02 backbone.

## Results

| Layer | Genes | Communities | Largest community |
|---|---|---|---|
| Co-expression | 3,924 | 78 | 769 |
| Protein–protein interaction | 3,277 | 26 | 799 |
| TF co-targeting | 1,025 | 4 | 502 |
| miRNA co-targeting | 3,097 | 4 | 1,747 |

**Each layer captures a different structure.** The layer partitions barely agree with one another (normalised mutual information ≤ 0.07 for every pair). Co-expression, physical interaction and shared regulation therefore group genes in largely independent ways, which is the premise of integrating them in a multi-network.

<p align="center"><img src="results/figures/nmi.png" width="460" alt="Normalised mutual information between the four layer partitions"></p>

**Layer density shapes the communities.** The sparse co-expression and PPI layers split into about ten large communities and a tail of small ones (2–4 genes). The dense co-targeting layers (mean degree ≈ 54) collapse into four large communities. This is the resolution limit of modularity optimisation, also reported by Cantini et al. for Louvain.

<p align="center"><img src="results/figures/community_sizes.png" width="720" alt="Community sizes per layer"></p>

<p align="center"><img src="results/figures/degree_distributions.png" width="820" alt="Degree distributions of the four layers"></p>

The multi-layer consensus communities are shown in the [interactive view](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/multilayer_communities.html), where every gene is coloured by its community across the four layers.

## Interactive networks

The [project page](https://yazid-hoblos.github.io/MultiOmicCommunities/) hosts six interactive views built with pyvis/vis.js. They are samples of the full layers, small enough to explore in a browser:

| View | What it shows |
|---|---|
| [Multi-layer consensus communities](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/multilayer_communities.html) | the four layers side by side, genes coloured by multi-layer community |
| [Multi-layer network](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/multilayer.html) | each layer drawn as its own copy of the genes |
| [Four layers on one gene set](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/multilayer_overlay.html) | the edges of all layers drawn between the same genes |
| [Co-expression layer](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/coexpression.html) · [communities](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/coexpression_communities.html) | a sample of the co-expression backbone |
| [Protein–protein interaction layer](https://yazid-hoblos.github.io/MultiOmicCommunities/networks/ppi.html) | a sample of the PPI layer |

## Repository layout

```
data/
  raw/ppi.txt                  protein–protein interaction network
  backbones/                   disparity-filter backbones before restriction (tf, mirna, coexpression α = 0.04)
  layers/                      the four layers on the shared gene set, and shared_genes.txt
results/
  partitions/                  communities, one per line (<layer>_initial: one Louvain run, <layer>_consensus: consensus)
  tables/                      layer statistics, partition summaries, NMI between partitions
  figures/                     figures shown above
src/
  disparity_filter.py          backbone extraction
  global_filter.py             global weight threshold (the simpler alternative to the disparity filter)
  restrict_to_shared_genes.py  align a layer on the shared gene set
  consensus_clustering.py      Louvain consensus clustering of one layer
  multilayer_consensus.py      consensus across layer partitions
  analysis.py                  tables and figures
  make_preview.py              precomputed network preview embedded in the project page
  aracne_adj_to_edgelist.pl    convert ARACNE adjacency output to an edge list (from Gene4x)
docs/                          interactive network pages (GitHub Pages)
run_pipeline.sh                layers → per-layer partitions → multi-layer consensus
```

## Usage

```bash
pip install -r requirements.txt

# individual steps
python src/disparity_filter.py network.txt backbone.txt --alpha 0.02
python src/restrict_to_shared_genes.py data/layers/shared_genes.txt data/backbones/tf.txt tf_layer.txt
python src/consensus_clustering.py data/layers/ppi.txt --name ppi --outdir output/partitions
python src/multilayer_consensus.py --genes data/layers/shared_genes.txt \
    --partitions results/partitions/{coexpression,ppi,tf,mirna}_consensus.txt \
    --output output/multilayer_consensus.txt

# everything from the backbones onwards, written to output/
./run_pipeline.sh

# tables and figures from results/
python src/analysis.py
```

Louvain is stochastic, so a re-run gives partitions close to, but not identical with, those in `results/`.

## References

- Cantini L., Medico E., Fortunato S., Caselle M. Detection of gene communities in multi-networks reveals cancer drivers. *Sci. Rep.* 5, 17386 (2015). [doi:10.1038/srep17386](https://doi.org/10.1038/srep17386) · [Gene4x](https://github.com/lcan88/Gene4x)
- Serrano M. Á., Boguñá M., Vespignani A. Extracting the multiscale backbone of complex weighted networks. *PNAS* 106, 6483–6488 (2009).
- Lancichinetti A., Fortunato S. Consensus clustering in complex networks. *Sci. Rep.* 2, 336 (2012).
- Blondel V. D., Guillaume J.-L., Lambiotte R., Lefebvre E. Fast unfolding of communities in large networks. *J. Stat. Mech.* P10008 (2008).
