import pandas as pd

file = (
    "revision_2026_12_26/audit/GSE21034_supplementary/"
    "NIHMS271566-supplement-05.xls"
)

output_dir = "revision_2026_12_26/audit/GSE21034_supplementary/"

df = pd.read_excel(file, sheet_name="Table S1", engine="xlrd")

# The 19 metastatic sample IDs obtained from GPL10264 GEO metadata
pca_ids = [
    "PCA0182", "PCA0184", "PCA0187", "PCA0188",
    "PCA0189", "PCA0190", "PCA0193", "PCA0194",
    "PCA0199", "PCA0200", "PCA0201", "PCA0206",
    "PCA0207", "PCA0208", "PCA0209", "PCA0210",
    "PCA0211", "PCA0213", "PCA0215"
]

# Normalize identifiers
df["Sample_ID_clean"] = df["Sample ID"].astype(str).str.strip().str.upper()

print("\n===== SUPPLEMENTARY TABLE TYPE COUNTS =====")
print(df["Type"].value_counts(dropna=False).to_string())

print("\n===== ALL SUPPLEMENTARY METASTASIS RECORDS =====")
met = df[df["Type"].astype(str).str.upper().str.contains(
    "METAST", na=False
)].copy()

print(met[
    ["Sample ID", "Type", "MetSite", "MetsEvent", "SurvTime", "Event"]
].to_string(index=False))

# Match GEO PCA identifiers to supplementary Sample ID
matched = df[df["Sample_ID_clean"].isin(pca_ids)].copy()

print("\n===== PCA ID MATCH RESULTS =====")
print("GEO metastatic IDs:", len(pca_ids))
print("Matched supplementary rows:", len(matched))
print("Matched unique IDs:", matched["Sample_ID_clean"].nunique())

print(matched[
    ["Sample ID", "Type", "MetSite", "MetsEvent", "SurvTime", "Event"]
].to_string(index=False))

missing = sorted(set(pca_ids) - set(matched["Sample_ID_clean"]))

print("\n===== UNMATCHED GEO PCA IDs =====")
print(missing)

# Save full matched records
matched.drop(columns=["Sample_ID_clean"]).to_csv(
    output_dir + "GSE21034_19_metastases_supplementary_match.csv",
    index=False
)

# Save metastatic rows from Supplementary Table S1
met.drop(columns=["Sample_ID_clean"]).to_csv(
    output_dir + "GSE21034_all_supplementary_metastases.csv",
    index=False
)

print("\n===== MATCH AUDIT COMPLETE =====")
