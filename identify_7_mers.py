import pandas as pd

input_file = "Shared_Motifs_VDJdb_melanoma_HCV.xlsx"
output_file = "HCV_motifs_7_mers_melanoma.xlsx"

df = pd.read_excel(input_file)

total_motifs = df["Motif"].notna().sum()

# Filter motifs that are exactly 7 amino acids long
df_7mers = df[df["Motif"].str.len() == 7][["Motif"]].copy()

count_7mers = len(df_7mers)

df_7mers.to_excel(output_file, index=False)

print(f"Total motifs in column: {total_motifs}")
print(f"Total 7-mers identified: {count_7mers}")
