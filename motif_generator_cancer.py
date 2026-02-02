import pandas as pd
from collections import defaultdict

df = pd.read_excel("Exome_cancers_antivirals_reference_file.xlsx")

anti_viral_sequences = df["A"].dropna().tolist()
cancer_sequences_list = df["C"].dropna().tolist()
cancer_filenames_list = df["D"].dropna().tolist()

cancer_sequence_filename_map = []

for seq_list, file_list in zip(cancer_sequences_list, cancer_filenames_list):
    sequences = seq_list.split("; ")
    filenames = file_list.split("; ")

    for seq, filename in zip(sequences, filenames):
        cancer_sequence_filename_map.append((seq, filename))

def find_motifs(sequence, min_length=6, max_length=11):
    motifs = set()
    for length in range(min_length, max_length + 1):
        motifs.update(sequence[i:i+length] for i in range(len(sequence) - length + 1))
    return motifs

anti_viral_motifs = defaultdict(set)
cancer_motifs = defaultdict(list)          # keep duplicates
cancer_motif_filenames = defaultdict(list)

for seq in anti_viral_sequences:
    for motif in find_motifs(seq):
        anti_viral_motifs[motif].add(seq)

for seq, filename in cancer_sequence_filename_map:
    for motif in find_motifs(seq):
        cancer_motifs[motif].append(seq)
        cancer_motif_filenames[motif].append(filename)

shared_motifs = {
    motif: (
        anti_viral_motifs[motif],
        cancer_motifs[motif],
        cancer_motif_filenames[motif]
    )
    for motif in anti_viral_motifs if motif in cancer_motifs
}

filtered_motifs = set(shared_motifs.keys())
for motif in sorted(shared_motifs.keys(), key=len, reverse=True):
    filtered_motifs -= {
        shorter for shorter in filtered_motifs
        if shorter in motif and shorter != motif
    }

output_data = []
for motif in filtered_motifs:
    output_data.append({
        "Motif": motif,
        "Anti-viral Sequences": "; ".join(shared_motifs[motif][0]),
        "Cancer Sequences": "; ".join(shared_motifs[motif][1]),
        "Filenames": "; ".join(
            "Unknown" if pd.isna(filename) else str(filename)
            for filename in shared_motifs[motif][2]
        )
    })

output_df = pd.DataFrame(output_data)

output_df.to_excel("Shared_Motifs_Exome_SKCM_HCV.xlsx", index=False)

print("Analysis complete.")
