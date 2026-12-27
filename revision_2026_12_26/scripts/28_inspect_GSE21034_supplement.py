import pandas as pd

file = (
    "revision_2026_12_26/audit/GSE21034_supplementary/"
    "NIHMS271566-supplement-05.xls"
)

workbook = pd.ExcelFile(file, engine="xlrd")

print("\n===== WORKSHEET NAMES =====")
print(workbook.sheet_names)

for sheet in workbook.sheet_names:
    df = pd.read_excel(file, sheet_name=sheet, engine="xlrd")

    print(f"\n===== SHEET: {sheet} =====")
    print("Dimensions:", df.shape)

    print("\nCOLUMN HEADINGS:")
    for col in df.columns:
        print(repr(col))

    print("\nFIRST 10 ROWS:")
    print(df.head(10).to_string(index=False))

    safe_name = "".join(
        c if c.isalnum() or c in "_-" else "_"
        for c in str(sheet)
    )

    output = (
        "revision_2026_12_26/audit/GSE21034_supplementary/"
        f"supp05_{safe_name}.csv"
    )
    df.to_csv(output, index=False)

print("\n===== INSPECTION COMPLETE =====")
