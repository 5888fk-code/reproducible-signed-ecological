"""Extract the published CARE case and surgery labels used in preflight."""

import csv
from pathlib import Path

from openpyxl import load_workbook


def main():
    inputs = Path(__file__).resolve().parent / "inputs"
    workbook = load_workbook(inputs / "spitzer_supptable1.xlsx", read_only=True, data_only=True)
    rows = workbook["TableS1"].values
    headers = [cell.strip() if isinstance(cell, str) else cell for cell in next(rows)]
    fields = {
        "sample_id": "Sample ID",
        "patient_id": "Patient ID",
        "visit": "Time point",
        "surgery": "Primary or recurrent",
        "center": "Tissue source",
        "platform_10x": "10x",
        "idh": "IDH mutation status",
    }
    indices = [headers.index(label) for label in fields.values()]
    with (inputs / "CARE_author_sample_table.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            if row[indices[0]]:
                writer.writerow(str(row[index] or "").strip() for index in indices)
    workbook.close()


if __name__ == "__main__":
    main()
