import pandas as pd
from collections import defaultdict

df = pd.read_excel("all_antiviral_and_selfantigen_CDR3s.xlsx")

anti_viral_sequences = df["A"].dropna().tolist()
self_antigen_sequences = df["C"].dropna().tolist()
self_epitope_genes = df["D"].dropna().tolist()

sequence_gene_map = []
for seq_list, gene_list in zip(self_antigen_sequences, self_epitope_genes):
    sequences = seq_list.split("; ")
    genes = gene_list.split("; ")
    for seq, gene in zip(sequences, genes):
        sequence_gene_map.append((seq, gene))

def find_motifs(sequence, min_length=6, max_length=11):
    motifs = set()
    for length in range(min_length, max_length + 1):
        motifs.update(sequence[i:i+length] for i in range(len(sequence) - length + 1))
    return motifs

anti_viral_motifs = defaultdict(set)
motifs = defaultdict(list)
motif_genes = defaultdict(list)

for seq in anti_viral_sequences:
    for motif in find_motifs(seq):
        anti_viral_motifs[motif].add(seq)

for seq, gene in sequence_gene_map:
    for motif in find_motifs(seq):
        motifs[motif].append(seq)
        motif_genes[motif].append(gene)

shared_motifs = {
    motif: (
        anti_viral_motifs[motif],
        motifs[motif],
        motif_genes[motif]
    )
    for motif in anti_viral_motifs
    if motif in motifs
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
        "Sequences": "; ".join(shared_motifs[motif][1]),
        "Genes": "; ".join(
            str(gene) if not pd.isna(gene) else "Unknown"
            for gene in shared_motifs[motif][2]
        )
    })

output_df = pd.DataFrame(output_data)
output_df.to_excel("Shared_Motifs_VDJdb_melanoma_HCV.xlsx", index=False)

print("Analysis complete.")
