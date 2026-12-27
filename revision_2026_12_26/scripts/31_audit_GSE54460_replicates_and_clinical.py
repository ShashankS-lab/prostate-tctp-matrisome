import gzip, csv
import pandas as pd
import numpy as np
from collections import Counter
from pathlib import Path

base = Path("revision_2026_12_26/external_validation/GSE54460")
path = base / "raw/GSE54460_FPKM-genes-TopHat2-106samples-12-4-13.txt.gz"

with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
    rows = list(csv.reader(f, delimiter="\t"))

internal = rows[0][2:]
external = rows[1][2:]

# Metadata rows: 3–14 (1-based); gene expression starts at row 17.
metadata = {}
for row in rows[2:14]:
    if row[0].strip():
        metadata[row[0].strip()] = row[2:]

meta = pd.DataFrame(metadata)
meta.insert(0, "internal_id", internal)
meta.insert(1, "external_id", external)

print("===== CLINICAL COMPLETENESS =====")
for col in ["BCR", "Months to BCR", "Months total F/U", "tgleason", "age"]:
    if col in meta.columns:
        values = meta[col].replace(["NA", "", "na"], np.nan)
        print(f"{col}: available={values.notna().sum()}, missing={values.isna().sum()}")
        if col == "BCR":
            print("BCR counts:", values.value_counts(dropna=False).to_dict())

print("\n===== REPEATED EXTERNAL IDS =====")
counts = Counter(external)
repeated = [x for x, n in counts.items() if n > 1]
print("Repeated IDs:", repeated)

for ext in repeated:
    idx = [i for i, x in enumerate(external) if x == ext]
    print(f"\n{ext}:")
    for i in idx:
        print(meta.iloc[i].to_dict())

# Gene expression rows start at zero-based index 16.
gene_rows = rows[16:]
gene_df = pd.DataFrame(
    [r[2:] for r in gene_rows],
    columns=internal
)
gene_df.insert(0, "SYMBOL", [r[1] for r in gene_rows])
gene_df = gene_df[gene_df["SYMBOL"].notna() & (gene_df["SYMBOL"] != "")]
gene_df = gene_df.drop_duplicates("SYMBOL").set_index("SYMBOL")
gene_df = gene_df.apply(pd.to_numeric, errors="coerce")

print("\n===== REPLICATE EXPRESSION AGREEMENT =====")
genes = ["DTL", "CTHRC1", "THBS3", "COL1A1",
         "MST1", "THBS2", "COL2A1", "CRISPLD1", "TPT1"]

for ext in repeated:
    idx = [i for i, x in enumerate(external) if x == ext]
    ids = [internal[i] for i in idx]
    print(f"\n{ext}: libraries={ids}")
    for gene in genes:
        if gene in gene_df.index:
            vals = gene_df.loc[gene, ids].astype(float).tolist()
            print(gene, vals)

meta.to_csv(base / "audit/GSE54460_sample_metadata_audit.csv", index=False)
print("\nSaved sample metadata audit.")
