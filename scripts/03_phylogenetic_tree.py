import os
import matplotlib.pyplot as plt
import pandas as pd
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

MATRIX_CSV = os.path.join(
    "results", "tables", "02_pairwise_identity_matrix.csv"
)
OUTPUT_TREE_UPGMA_IMG = os.path.join(
    "results", "figures", "02_phylogenetic_tree_upgma.png"
)
OUTPUT_TREE_NJ_IMG = os.path.join(
    "results", "figures", "03_phylogenetic_tree_nj.png"
)
OUTPUT_NEWICK_UPGMA = os.path.join(
    "results", "tables", "03_tree_upgma.nwk"
)
OUTPUT_NEWICK_NJ = os.path.join(
    "results", "tables", "04_tree_nj.nwk"
)

# ---------------------------------------------------------
# 1. Özdeşlik Matrisini Genetik Uzaklık Matrisine Dönüştür
# ---------------------------------------------------------
df_ident = pd.read_csv(MATRIX_CSV, index_col=0)
names = list(df_ident.index)
n = len(names)

# Distance = 1 - (Identity / 100)
dist_df = 1.0 - (df_ident / 100.0)

# Biopython alt üçgen (lower-triangular) formatına çevir
matrix_lower = []
for i in range(n):
    row = [dist_df.iloc[i, j] for j in range(i + 1)]
    matrix_lower.append(row)

distance_matrix = DistanceMatrix(names=names, matrix=matrix_lower)
constructor = DistanceTreeConstructor()

# ---------------------------------------------------------
# 2. UPGMA Ağacı İnşası ve Çizimi
# ---------------------------------------------------------
print("[INFO] UPGMA filogenetik ağacı hesaplanıyor...")
tree_upgma = constructor.upgma(distance_matrix)
Phylo.write(tree_upgma, OUTPUT_NEWICK_UPGMA, "newick")

fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
Phylo.draw(
    tree_upgma,
    axes=ax,
    do_show=False,
    branch_labels=lambda c: f"{c.branch_length:.3f}" if c.branch_length else "",
)
ax.set_title(
    "Phylogenetic Tree (UPGMA Method) - Protein Sequence Distance",
    fontsize=13,
    fontweight="bold",
    pad=15,
)
ax.set_xlabel("Evolutionary Distance", fontsize=10, fontweight="bold")
plt.tight_layout()
plt.savefig(OUTPUT_TREE_UPGMA_IMG)
plt.close()
print(f"[OK] UPGMA ağaç grafiği kaydedildi: {OUTPUT_TREE_UPGMA_IMG}")

# ---------------------------------------------------------
# 3. Neighbor-Joining (NJ) Ağacı İnşası ve Çizimi
# ---------------------------------------------------------
print("[INFO] Neighbor-Joining (NJ) filogenetik ağacı hesaplanıyor...")
tree_nj = constructor.nj(distance_matrix)
Phylo.write(tree_nj, OUTPUT_NEWICK_NJ, "newick")

fig, ax = plt.subplots(figsize=(10, 6), dpi=300)
Phylo.draw(
    tree_nj,
    axes=ax,
    do_show=False,
    branch_labels=lambda c: f"{c.branch_length:.3f}" if c.branch_length else "",
)
ax.set_title(
    "Phylogenetic Tree (Neighbor-Joining Method)",
    fontsize=13,
    fontweight="bold",
    pad=15,
)
ax.set_xlabel("Evolutionary Distance", fontsize=10, fontweight="bold")
plt.tight_layout()
plt.savefig(OUTPUT_TREE_NJ_IMG)
plt.close()
print(f"[OK] Neighbor-Joining ağaç grafiği kaydedildi: {OUTPUT_TREE_NJ_IMG}")