#!/usr/bin/env python3
"""Format the CAFE5 family table (script 46 output) as a single-sheet xlsx for the supplement.

Title row on top, header, one row per branch/direction/family, notes below the table.
Three eggNOG descriptions copied verbatim from long UniProt function text are shortened
to protein names; the source TSV is not modified.

Usage: python3 47_format_table_s4_xlsx.py [in.tsv] [out.xlsx]
Refuses to overwrite an existing output file.
"""
import csv, sys
from pathlib import Path
import openpyxl
from openpyxl.styles import Font, Alignment, Border, Side
from openpyxl.utils import get_column_letter

src = Path(sys.argv[1] if len(sys.argv) > 1 else "Table_S4_CAFE_families_v3.tsv")
out = Path(sys.argv[2] if len(sys.argv) > 2 else "Table_S4_CAFE_families_v3.xlsx")
if out.exists():
    sys.exit(f"{out} exists; not overwriting")
rows = list(csv.reader(src.open(), delimiter="\t"))
hdr, data = rows[0], rows[1:]

# eggNOG descriptions copied from long UniProt function text, shortened to protein names
DESC_SHORT = {"OG0007058": "Polyubiquitin",
              "OG0000163": "Ribosomal oxygenase 1 (NO66)",
              "OG0000213": "Inosine triphosphate pyrophosphatase"}
for r in data:
    if r[2] in DESC_SHORT:
        r[17] = DESC_SHORT[r[2]]

F = "Arial"
thin, med = Side(style="thin"), Side(style="medium")
wb = openpyxl.Workbook()
ws = wb.active
ws.title = "Table S4"
ws["A1"] = ("Supplementary Table S4. Gene families with inferred expansions or contractions on the ancestral "
            "Schistocephalus, S. solidus and S. cotti branches (family-wide P < 0.05).")
ws["A1"].font = Font(name=F, bold=True, size=11)
ws.append([])
ws.append(hdr)
H = 3
num_cols = set(range(4, 17))  # Change .. T. mul, 1-based
for j, c in enumerate(ws[H], 1):
    c.font = Font(name=F, bold=True, size=10)
    c.alignment = Alignment(horizontal="center" if j in num_cols else "left",
                            vertical="bottom", wrap_text=True)
    c.border = Border(top=med, bottom=thin)

prev = None
for r in data:
    vals = []
    for j, v in enumerate(r, 1):
        if j == 5:
            p = float(v)
            vals.append("< 0.001" if p == 0 else p)
        elif j in num_cols:
            vals.append(int(v))
        else:
            vals.append(v)
    ws.append(vals)
    i = ws.max_row
    grp = (r[0], r[1])
    for j, c in enumerate(ws[i], 1):
        c.font = Font(name=F, size=10, italic=(j == 1 and r[0] != "Schistocephalus ancestor"))
        c.alignment = Alignment(horizontal="center" if j in num_cols else "left",
                                vertical="top", wrap_text=j in (18, 19))
        if j == 5 and isinstance(c.value, float):
            c.number_format = "0.000"
        if prev is not None and grp != prev:
            c.border = Border(top=thin)
    prev = grp

last = ws.max_row
for c in ws[last]:
    c.border = Border(bottom=med, top=c.border.top)
for j, w in enumerate([24, 12, 12, 8, 11] + [7] * 11 + [14, 44, 22], 1):
    ws.column_dimensions[get_column_letter(j)].width = w

notes = [
    "Change, copy-number change on the branch inferred by CAFE5 v5.1.0 (gamma model with three rate categories "
    "and an annotation error model; eight species). Family-wide P tests rate variation across the whole tree and "
    "is not branch-specific; P < 0.001 denotes values reported as 0. No family passed FDR < 0.05 after "
    "Benjamini-Hochberg correction (Methods).",
    "Copy numbers are OrthoFinder orthogroup counts for all 11 species. D. lat, D. latus; L. int, L. intestinalis; "
    "S. pro, Sparganum proliferum (these three species were not included in CAFE5); Spir, Spirometra sp. Aus1; "
    "H. mic, H. microstoma; E. mul, E. multilocularis; E. gra, E. granulosus; T. sol, T. solium; T. mul, T. multiceps.",
    "Gene name, description and Pfam: most frequent eggNOG-mapper annotations among members from all 11 species; "
    "- , no annotation.",
]
for k, t in enumerate(notes):
    ws.cell(row=last + 2 + k, column=1, value=t).font = Font(name=F, size=9)

wb.save(out)
print(len(data), "rows ->", out)
