import pandas as pd

file = (
    "revision_2026_12_26/audit/GSE21034_supplementary/"
    "NIHMS271566-supplement-05.xls"
)

df = pd.read_excel(file, sheet_name="Table S1", engine="xlrd")

met = df[df["Type"].astype(str).str.strip().str.upper() == "MET"].copy()

print("\n===== ALL 37 METASTATIC RECORDS =====")
print(met[
    ["Sample ID", "Type", "MetSite", "MetsEvent", "SurvTime", "Event"]
].to_string(index=False))

print("\n===== METASTATIC SITE COUNTS: ALL 37 =====")
print(met["MetSite"].value_counts(dropna=False).to_string())

print("\n===== DUPLICATE SAMPLE IDs =====")
print(met[met["Sample ID"].duplicated(keep=False)].to_string(index=False))

print("\n===== SUPPLEMENTARY TABLE COLUMNS =====")
print(list(df.columns))

print("\n===== POSSIBLE PATIENT IDENTIFIER COLUMNS =====")
for col in df.columns:
    if any(term in str(col).lower() for term in
           ["patient", "subject", "individual", "case", "id"]):
        print(col)

met.to_csv(
    "revision_2026_12_26/audit/GSE21034_supplementary/"
    "GSE21034_all_37_metastatic_records.csv",
    index=False
)

print("\nAudit complete.")
