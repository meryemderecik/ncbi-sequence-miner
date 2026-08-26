# Automated NCBI Genomic Mining & Phylogenetic Pipeline

An automated Python pipeline integrating NCBI Entrez API data retrieval, pairwise sequence alignment, identity matrix computation, and phylogenetic tree reconstruction (UPGMA and Neighbor-Joining).

---

## 🧬 Pipeline Architecture & Methodology
* **Automated Data Retrieval:** Programmatically fetches target FASTA sequences and metadata from the NCBI Protein/Entrez database using `Bio.Entrez`.
* **Sequence Alignment & Similarity Matrix:** Performs pairwise global alignments via `Bio.Align.PairwiseAligner` to construct sequence identity and distance matrices.
* **Evolutionary Clustering:** Computes genetic distance ($Distance = 1.0 - \frac{\text{Identity}}{100}$) and builds phylogenetic trees using both **UPGMA** and **Neighbor-Joining (NJ)** algorithms.
* **Format Exports:** Outputs high-resolution vector plots and standard Newick (`.nwk`) phylogenetic tree files.

---

## 📊 Visualizations

### 1. Sequence Identity Heatmap
Pairwise protein sequence identity matrix across target mammalian and vertebrate taxa:

![Identity Heatmap](results/figures/01_sequence_similarity_heatmap.png)

### 2. Phylogenetic Tree Reconstruction
| UPGMA Clustering | Neighbor-Joining (NJ) Phylogeny |
| :---: | :---: |
| ![UPGMA Tree](results/figures/02_phylogenetic_tree_upgma.png) | ![NJ Tree](results/figures/03_phylogenetic_tree_nj.png) |

---

## 📂 Repository Structure

```text
ncbi-sequence-miner/
├── data/
│   ├── raw/                 <- Downloaded raw FASTA files
│   └── processed/           <- Processed sequence matrices
├── results/
│   ├── figures/             <- High-resolution heatmaps and phylogenetic trees
│   └── tables/              <- Metadata CSVs, distance matrices, and Newick trees
├── scripts/
│   ├── 01_ncbi_fetch.py
│   ├── 02_msa_and_distance.py
│   └── 03_phylogenetic_tree.py
└── README.md
