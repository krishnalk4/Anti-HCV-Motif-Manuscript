import pandas as pd

input_file = "Shared_Motifs_VDJdb_melanoma_HCV.xlsx"
df = pd.read_excel(input_file)

all_sequences = []
self_antigen_col = df["Self-antigen Sequences"]

for cell in self_antigen_col.dropna():
    sequences = [seq.strip() for seq in cell.split(';') if seq.strip()]
    all_sequences.extend(sequences)

output_df = pd.DataFrame({"Self-antigen Sequences": all_sequences})
output_df.to_excel("ALL_sequences_VDJdb_melanoma_HCV.xlsx", index=False)

print("Total sequences (including duplicates):", len(all_sequences))
print("Unique sequences:", len(set(all_sequences)))
print("Saved to 'ALL_sequences_VDJdb_melanoma_HCV.xlsx'")
