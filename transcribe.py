"""Transcribe every non-empty cell of Supplementary Dataset 14 (MOESM17) into one CSV.

Needs openpyxl (only for this step; the replay and checks scripts do not).
Reads  sources/41467_2022_31772_MOESM17_ESM.xlsx  (the Springer Nature supplementary file,
10.1038/s41467-022-31772-9, MOESM17) and writes  <csv>  with the columns
    sheet, row, column, cell, published
`row` counts the data rows below the header (1-based); `published` is the cell value written
with repr(float), i.e. the shortest text that round-trips, so the printed digits are kept.
"""
import csv
import sys

import openpyxl
from openpyxl.utils import get_column_letter

SRC = "sources/41467_2022_31772_MOESM17_ESM.xlsx"
OUT = sys.argv[1] if len(sys.argv) > 1 else "Nature-Communications-2022-PMC9276703-10.1038--s41467-022-31772-9-kidney-qpcr-source-data.csv"

wb = openpyxl.load_workbook(SRC, data_only=True)
n = 0
with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["sheet", "row", "column", "cell", "published"])
    for ws in wb.worksheets:
        rows = list(ws.iter_rows(values_only=True))
        header = rows[0]
        for i, r in enumerate(rows[1:], start=1):
            for j, v in enumerate(r):
                if v is None:
                    continue
                w.writerow([ws.title, i, header[j], f"{get_column_letter(j + 1)}{i + 1}", repr(float(v))])
                n += 1
print(f"{n} cells written to {OUT}")
