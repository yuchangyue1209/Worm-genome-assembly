#!/usr/bin/env python3
"""Build Supplementary Tables S5 and S7 as formatted xlsx.

S5  the 17 orthogroups present in all nine other cestodes and absent from both
    Schistocephalus annotations, with the artefact screen verdict from
    54_tier1_artefact_screen_v1.py
S7  the two-method positively selected genes from 61_two_method_psg_v1.py,
    both foregrounds, with the alignment screen flag and eggNOG annotation

Species names inside cells are italicised with openpyxl rich text, since a
whole-cell italic font would also italicise the surrounding words. Annotations
are keyed by (species, protein): both Schistocephalus annotations use g####.t1
identifiers, and keying by protein alone attributes S. cotti annotations to
S. solidus genes and the reverse.

Usage: 63_format_tables_s5_s7_xlsx.py --s5 <tier1_artefact_screen.tsv>
         --s5-ann <tier1_annotation.tsv> --psg-dir <dir from 61>
         --eggnog-dir <dir> -o <outdir>
"""
import argparse, csv, os, re, sys
from openpyxl import Workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_dnds_common import read_tsv, read_ann

ITAL = InlineFont(i=True)
SPECIES = [
    "Schistocephalus solidus", "Schistocephalus cotti", "Schistocephalus",
    "Dibothriocephalus latus", "Ligula intestinalis", "Sparganum proliferum",
    "Spirometra", "Echinococcus granulosus", "Echinococcus multilocularis",
    "Hymenolepis microstoma", "Taenia multiceps", "Taenia solium",
    "S. solidus", "S. cotti", "D. latus", "L. intestinalis", "S. proliferum",
    "E. granulosus", "E. multilocularis", "H. microstoma", "T. multiceps",
    "T. solium", "Escherichia coli",
]
PAT = re.compile("(" + "|".join(sorted((re.escape(s) for s in SPECIES),
                                       key=len, reverse=True)) + ")")

def rich(text):
    """Return the text with any species name in it italicised, or the plain
    string when it holds none (a plain string keeps the sheet smaller)."""
    parts = PAT.split(text)
    if len(parts) == 1:
        return text
    out = []
    for p in parts:
        if not p:
            continue
        out.append(TextBlock(ITAL, p) if PAT.fullmatch(p) else p)
    return CellRichText(*out)

def write_sheet(ws, title, header, rows, widths, wrap=()):
    ws.cell(row=1, column=1, value=rich(title)).font = Font(bold=True)
    for j, h in enumerate(header, 1):
        c = ws.cell(row=2, column=j, value=rich(h))
        c.font = Font(bold=True)
        c.alignment = Alignment(vertical="top", wrap_text=True)
    for i, r in enumerate(rows, 3):
        for j, v in enumerate(r, 1):
            c = ws.cell(row=i, column=j,
                        value=rich(v) if isinstance(v, str) else v)
            c.alignment = Alignment(vertical="top",
                                    wrap_text=header[j - 1] in wrap)
    for j, wdt in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = wdt
    ws.freeze_panes = "A3"

ap = argparse.ArgumentParser()
ap.add_argument("--s5"); ap.add_argument("--s5-ann")
ap.add_argument("--psg-dir"); ap.add_argument("--eggnog-dir")
ap.add_argument("-o", "--outdir", required=True)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)

if a.s5:
    scr = {r["Orthogroup"]: r for r in read_tsv(a.s5)}
    ann = {r["Orthogroup"]: r for r in read_tsv(a.s5_ann)} if a.s5_ann else {}
    hdr = ["Orthogroup", "Member proteins", "Consensus gene name or KO",
           "Description", "Same-named protein in S. solidus",
           "Same-named protein in S. cotti", "Verdict", "Notes"]
    rows = []
    for og in sorted(scr):
        s, an = scr[og], ann.get(og, {})
        verdict = {"ARTEFACT": "Clustering artefact",
                   "partial": "Partial", "candidate": "Candidate loss"}
        note = ("Same-named protein present in both Schistocephalus proteomes "
                "under a different orthogroup" if s["verdict"] == "ARTEFACT"
                else "No gene name among members; not assessable"
                if s["consensus"] == "-" else "")
        rows.append([og, int(s["members"]), s["consensus"],
                     an.get("Description", "-"), s["S_solidus"], s["S_cotti"],
                     verdict.get(s["verdict"], s["verdict"]), note])
    wb = Workbook(); ws = wb.active; ws.title = "Table S5"
    write_sheet(ws, "Supplementary Table S5. Orthogroups present in all nine "
                "other cestodes and absent from both Schistocephalus "
                "annotations.", hdr, rows,
                [14, 10, 20, 40, 30, 30, 20, 40],
                wrap=("Description", "Notes", "Same-named protein in S. solidus",
                      "Same-named protein in S. cotti"))
    p = os.path.join(a.outdir, "Table_S5_orthogroups_absent_both.xlsx")
    wb.save(p); print("S5: %d rows -> %s" % (len(rows), p))

if a.psg_dir:
    hdr = ["Orthogroup", "Foreground species", "Protein", "codeml BH",
           "aBSREL BH", "codeml omega2", "Alignment flagged", "Retained",
           "Gene name", "Description", "COG category", "KEGG ko", "PFAMs",
           "GO terms", "Preferred name source", "Notes", "Reference"]
    rows, nann = [], 0
    for sp, label in (("S_solidus", "Schistocephalus solidus"),
                      ("S_cotti", "Schistocephalus cotti")):
        psg = read_tsv(os.path.join(a.psg_dir, "psg_%s.tsv" % sp))
        keep = {r["protein"] for r in psg}
        ann = read_ann(os.path.join(a.eggnog_dir, sp + ".emapper.annotations"),
                       keep, ("Preferred_name", "Description", "COG_category",
                              "KEGG_ko", "PFAMs", "GOs"))
        for r in psg:
            f = ann.get(r["protein"], {})
            if f:
                nann += 1
            rows.append([r["Orthogroup"], label, r["protein"], r["codeml_BH"],
                         r["aBSREL_BH"], r["codeml_omega2"],
                         r["alignment_flagged"], r["retained"],
                         f.get("Preferred_name", "-"), f.get("Description", "-"),
                         f.get("COG_category", "-"), f.get("KEGG_ko", "-"),
                         f.get("PFAMs", "-"), f.get("GOs", "-"),
                         "eggNOG-mapper" if f else "not annotated",
                         "Alignment carries an unalignable stretch in the "
                         "foreground species" if r["alignment_flagged"] == "yes"
                         else "", "This study"])
    wb = Workbook(); ws = wb.active; ws.title = "Table S7"
    write_sheet(ws, "Supplementary Table S7. Genes under positive selection on "
                "the S. solidus and S. cotti branches, supported by both "
                "codeml branch-site model A and HyPhy aBSREL.", hdr, rows,
                [14, 24, 12, 11, 11, 13, 12, 10, 14, 44, 12, 22, 26, 30, 16, 40, 12],
                wrap=("Description", "KEGG ko", "PFAMs", "GO terms", "Notes"))
    p = os.path.join(a.outdir, "Table_S7_two_method_PSGs.xlsx")
    wb.save(p)
    print("S7: %d rows, %d annotated (%.0f%%) -> %s"
          % (len(rows), nann, 100.0 * nann / len(rows), p))
