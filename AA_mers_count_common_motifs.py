import pandas as pd
import re

motif_filter_df = pd.read_excel("HCV_VDJDB_common_motifs.xlsx", header=None)
motif_list = set(motif_filter_df[0].dropna().astype(str).str.strip())

full_df = pd.read_excel("Shared_Motifs_VDJdb_melanoma_HCV.xlsx")
filtered_df = full_df[full_df["Motif"].astype(str).str.strip().isin(motif_list)]

counts = {length: 0 for length in range(6, 12)}
total_sequences = 0
unique_sequences = set()

self_col = filtered_df["Self-antigen Sequences"]

for cell, motif in zip(self_col, filtered_df["Motif"]):
    if pd.isna(cell) or str(cell).strip() == "":
        continue

    seq_list = [s.strip() for s in re.split(r";\s*", str(cell)) if s.strip()]
    unique_sequences.update(seq_list)
    total_sequences += len(seq_list)

    motif_length = len(str(motif).strip())
    if 6 <= motif_length <= 11:
        counts[motif_length] += len(seq_list)

for length in range(6, 12):
    print(f"{length}-mer CDR3s: {counts[length]}")

print(f"Total CDR3 sequences counted: {total_sequences}")
print(f"Unique sequences: {len(unique_sequences)}")

