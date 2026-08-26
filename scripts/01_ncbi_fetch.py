import os
import pandas as pd
from Bio import Entrez, SeqIO

# ---------------------------------------------------------
# 1. NCBI Entrez Yapılandırması
# ---------------------------------------------------------
Entrez.email = "meryemderecik@gmail.com"  # NCBI gereksinimi
Entrez.tool = "NCBISequenceMiner"

# Hedef accession listesi (Primat ve memeli HBB - Hemoglobin Beta protein dizileri)
TARGET_ACCESSIONS = [
    "NP_000509.1",  # Homo sapiens (Human)
    "NP_001099120.1",  # Pan troglodytes (Chimpanzee)
    "NP_001157958.1",  # Macaca mulatta (Rhesus macaque)
    "NP_001004376.1",  # Pongo abelii (Sumatran orangutan)
    "NP_001086050.1",  # Xenopus laevis (African clawed frog - Outgroup)
    "NP_776342.1",  # Bos taurus (Bovine)
    "NP_032246.2",  # Mus musculus (House mouse)
    "NP_001075711.1",  # Rattus norvegicus (Norway rat)
    "NP_001075210.1",  # Canis lupus familiaris (Dog)
    "NP_001075253.1",  # Felis catus (Domestic cat)
]

RAW_FASTA_PATH = os.path.join("data", "raw", "target_sequences.fasta")
METADATA_PATH = os.path.join("results", "tables", "01_sequence_metadata.csv")

print("[INFO] NCBI Entrez üzerinden protein dizileri indiriliyor...")

# ---------------------------------------------------------
# 2. Dizi Çekme ve FASTA Kaydetme
# ---------------------------------------------------------
fetched_records = []
metadata_list = []

for acc in TARGET_ACCESSIONS:
    try:
        with Entrez.efetch(
            db="protein", id=acc, rettype="fasta", retmode="text"
        ) as handle:
            seq_record = SeqIO.read(handle, "fasta")
            fetched_records.append(seq_record)

            # Metadata tablosu için özet çıkar
            metadata_list.append(
                {
                    "Accession": acc,
                    "Description": seq_record.description,
                    "Sequence_Length": len(seq_record.seq),
                    "First_10_AA": str(seq_record.seq[:10]),
                }
            )
            print(
                f"  -> {acc} basariyla indirildi ({len(seq_record.seq)} aa)."
            )
    except Exception as e:
        print(f"  [HATA] {acc} indirilemedi: {e}")

# FASTA olarak diske yaz
SeqIO.write(fetched_records, RAW_FASTA_PATH, "fasta")
print(f"\n[OK] Toplam {len(fetched_records)} dizi FASTA olarak kaydedildi: {RAW_FASTA_PATH}")

# ---------------------------------------------------------
# 3. Metadata Raporu (Pandas)
# ---------------------------------------------------------
df_meta = pd.DataFrame(metadata_list)
df_meta.to_csv(METADATA_PATH, index=False)
print(f"[OK] Dizi metadata tablosu kaydedildi: {METADATA_PATH}")
print("\n--- INDIRILEN DIZILER OZETI ---")
print(df_meta[["Accession", "Sequence_Length", "First_10_AA"]])
