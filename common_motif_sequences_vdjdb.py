import pandas as pd

motif_filter_df = pd.read_excel("HCV_VDJDB_common_motifs.xlsx", header=None)
motif_list = set(motif_filter_df[0].dropna().astype(str).str.strip())

full_df = pd.read_excel("Shared_Motifs_VDJdb_melanoma_HCV.xlsx")
filtered_df = full_df[full_df["Motif"].astype(str).str.strip().isin(motif_list)]

all_sequences = []
for cell in filtered_df["Self-antigen Sequences"].dropna():
    all_sequences.extend(seq.strip() for seq in cell.split(';') if seq.strip())

output_df = pd.DataFrame({"Self-antigen Sequences": all_sequences})
output_df.to_excel("common_melanoma_VDJDB_HCV.xlsx", index=False)

print("Number of motifs:", len(filtered_df))
print("Total self-antigen sequences:", len(all_sequences))
print("Unique self-antigen sequences:", len(set(all_sequences)))

