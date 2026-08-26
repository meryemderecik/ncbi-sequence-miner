import os
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Align, SeqIO

INPUT_FASTA = os.path.join("data", "raw", "target_sequences.fasta")
OUTPUT_HEATMAP = os.path.join(
    "results", "figures", "01_sequence_similarity_heatmap.png"
)
OUTPUT_MATRIX_CSV = os.path.join(
    "results", "tables", "02_pairwise_identity_matrix.csv"
)

# ---------------------------------------------------------
# 1. FASTA Dosyasını Oku
# ---------------------------------------------------------
records = list(SeqIO.parse(INPUT_FASTA, "fasta"))
num_seqs = len(records)
print(f"[INFO] {num_seqs} protein dizisi hizalama için yüklendi.")

# Tanımlayıcı etiketleri hazırla (Örn: NP_000509.1)
labels = [rec.id for rec in records]

# ---------------------------------------------------------
# 2. Pairwise Alignment ve Benzerlik Matrisi
# ---------------------------------------------------------
aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -2
aligner.extend_gap_score = -0.5

identity_matrix = np.zeros((num_seqs, num_seqs))

print("[INFO] Çiftli dizi hizalamaları ve benzerlik skorları hesaplanıyor...")

for i in range(num_seqs):
    for j in range(num_seqs):
        if i == j:
            identity_matrix[i, j] = 100.0
        else:
            alignments = aligner.align(records[i].seq, records[j].seq)
            best_aln = alignments[0]
            # Basit özdeşlik yüzdesi hesabı
            matches = sum(
                res1 == res2
                for res1, res2 in zip(best_aln[0], best_aln[1])
                if res1 != "-" and res2 != "-"
            )
            min_len = min(len(records[i].seq), len(records[j].seq))
            ident_pct = (matches / min_len) * 100
            identity_matrix[i, j] = ident_pct

# Pandas DataFrame formatına dönüştür
df_identity = pd.DataFrame(identity_matrix, index=labels, columns=labels)
df_identity.to_csv(OUTPUT_MATRIX_CSV)
print(f"[OK] Özdeşlik matrisi kaydedildi: {OUTPUT_MATRIX_CSV}")

# ---------------------------------------------------------
# 3. Benzerlik Isı Haritası (Heatmap) Görselleştirme
# ---------------------------------------------------------
plt.figure(figsize=(10, 8), dpi=300)
sns.heatmap(
    df_identity,
    annot=True,
    fmt=".1f",
    cmap="YlGnBu",
    cbar_kws={"label": "Pairwise Sequence Identity (%)"},
    linewidths=0.5,
    square=True,
)

plt.title(
    "Pairwise Protein Sequence Identity Matrix",
    fontsize=14,
    pad=15,
    fontweight="bold",
)
plt.xlabel("Accession ID", fontsize=11, fontweight="bold")
plt.ylabel("Accession ID", fontsize=11, fontweight="bold")
plt.xticks(rotation=45, ha="right", fontsize=9)
plt.yticks(rotation=0, fontsize=9)
plt.tight_layout()

plt.savefig(OUTPUT_HEATMAP)
plt.close()

print(f"[OK] Isı haritası grafiği oluşturuldu: {OUTPUT_HEATMAP}")
print("\n--- ÖRNEK ÖZDEŞLİK SKORLARI (%) ---")
print(df_identity.iloc[:4, :4])
