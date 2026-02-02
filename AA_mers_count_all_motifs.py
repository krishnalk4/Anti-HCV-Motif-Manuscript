import pandas as pd

df = pd.read_excel("Shared_Motifs_VDJdb_melanoma_HCV.xlsx")

counts = {length: 0 for length in range(6, 12)}
total_sequences = 0

for _, row in df.iterrows():
    motif = str(row["Motif"]).strip()
    sequences = str(row["Self-antigen Sequences"]).strip()

    if sequences == "" or sequences.lower() == "nan":
        continue

    seq_list = [s.strip() for s in sequences.split(";") if s.strip()]
    num_seqs = len(seq_list)

    motif_length = len(motif)
    if 6 <= motif_length <= 11:
        counts[motif_length] += num_seqs
        total_sequences += num_seqs

for length in range(6, 12):
    print(f"{length}-mer CDR3s: {counts[length]}")

print(f"Total CDR3 sequences counted: {total_sequences}")
