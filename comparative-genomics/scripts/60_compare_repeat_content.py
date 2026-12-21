#!/usr/bin/env python3
"""Compare the two combined-library RepeatMasker summaries.

Parses the two .tbl files written by 59_combined_repeat_library.sh and reports
the figures quoted in the Genomic features section: masked fraction, size of
the non-repetitive portion, the share of the assembly-size difference that
repeats account for, and the contribution of each repeat class to that
difference.

Family-level attribution is deliberately not reported. The combined library
still holds two consensus sequences for many elements, one from each species,
and RepeatMasker assigns each hit to whichever scores best, so apparent
per-family differences of tens of megabases cancel within a class (see
57_repeat_family_summary_v1.py).
"""
import argparse, re, sys

ROWS = [("Retroelements", r"^Retroelements"), ("SINEs", r"^\s+SINEs:"),
        ("LINEs", r"^\s+LINEs:"), ("L2/CR1/Rex", r"^\s+L2/CR1/Rex"),
        ("RTE/Bov-B", r"^\s+RTE/Bov-B"), ("R2/R4/NeSL", r"^\s+R2/R4/NeSL"),
        ("L1/CIN4", r"^\s+L1/CIN4"), ("LTR elements", r"^\s+LTR elements:"),
        ("Gypsy/DIRS1", r"^\s+Gypsy/DIRS1"), ("BEL/Pao", r"^\s+BEL/Pao"),
        ("DNA transposons", r"^DNA transposons"), ("Unclassified", r"^Unclassified:"),
        ("Satellites", r"^Satellites:"), ("Simple repeats", r"^Simple repeats:"),
        ("Low complexity", r"^Low complexity:"), ("Small RNA", r"^Small RNA:")]

def parse(path):
    txt = open(path).read()
    d = {}
    m = re.search(r"total length:\s+(\d+) bp", txt)
    d["total"] = int(m.group(1))
    m = re.search(r"bases masked:\s+(\d+) bp", txt)
    d["masked"] = int(m.group(1))
    for label, pat in ROWS:
        mm = re.search(pat + r".*?(\d+)\s+bp", txt, re.M)
        d[label] = int(mm.group(1)) if mm else 0
    d["LINE unassigned"] = (d["LINEs"] - d["L2/CR1/Rex"] - d["RTE/Bov-B"]
                            - d["R2/R4/NeSL"] - d["L1/CIN4"])
    d["non-repetitive"] = d["total"] - d["masked"]
    return d

ap = argparse.ArgumentParser()
ap.add_argument("sol_tbl"); ap.add_argument("cot_tbl")
a = ap.parse_args()
sol, cot = parse(a.sol_tbl), parse(a.cot_tbl)

dt = cot["total"] - sol["total"]
dm = cot["masked"] - sol["masked"]
print("assembly size    %8.1f vs %8.1f Mb   difference %+7.2f Mb"
      % (sol["total"] / 1e6, cot["total"] / 1e6, dt / 1e6))
print("masked           %8.1f vs %8.1f Mb   difference %+7.2f Mb  (%.2f%% / %.2f%%)"
      % (sol["masked"] / 1e6, cot["masked"] / 1e6, dm / 1e6,
         100 * sol["masked"] / sol["total"], 100 * cot["masked"] / cot["total"]))
print("non-repetitive   %8.1f vs %8.1f Mb   difference %+7.2f Mb"
      % (sol["non-repetitive"] / 1e6, cot["non-repetitive"] / 1e6,
         (cot["non-repetitive"] - sol["non-repetitive"]) / 1e6))
print("repeats account for %.1f%% of the size difference" % (100 * dm / dt))
print("\n%-20s %9s %9s %9s %9s" % ("", "Ssol_Mb", "Scot_Mb", "diff_Mb", "%of_diff"))
for label in ["LINEs", "L2/CR1/Rex", "RTE/Bov-B", "LINE unassigned", "LTR elements",
              "Gypsy/DIRS1", "SINEs", "DNA transposons", "Unclassified",
              "Satellites", "Simple repeats", "Low complexity", "Small RNA"]:
    d = cot[label] - sol[label]
    lead = "  " if label in ("L2/CR1/Rex", "RTE/Bov-B", "LINE unassigned",
                             "Gypsy/DIRS1") else ""
    print("%-20s %9.2f %9.2f %+9.2f %8.0f%%"
          % (lead + label, sol[label] / 1e6, cot[label] / 1e6, d / 1e6, 100 * d / dm))
