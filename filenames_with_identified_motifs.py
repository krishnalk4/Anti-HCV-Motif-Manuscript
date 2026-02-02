import pandas as pd

motif_filter_df = pd.read_excel("all_HCV_motifs_7_mers_melanoma.xlsx", header=None)
motif_list = set(motif_filter_df[0].dropna().astype(str).str.strip())

motif_list.discard("Motif")

full_df = pd.read_excel("Shared_Motifs_Exome_SKCM_HCV.xlsx")

filtered_df = full_df[full_df["Motif"].astype(str).str.strip().isin(motif_list)]

all_filenames = []
filename_col = filtered_df["Filenames"]

for cell in filename_col.dropna():
    filenames = [f.strip() for f in str(cell).split(';') if f.strip()]
    all_filenames.extend(filenames)

output_df = pd.DataFrame({"Filenames": all_filenames})
output_df.to_excel("Filtered_Filenames_Exome_SKCM_HCV.xlsx", index=False)

print("Saved to 'Filtered_Filenames_Exome_SKCM_HCV.xlsx'")
