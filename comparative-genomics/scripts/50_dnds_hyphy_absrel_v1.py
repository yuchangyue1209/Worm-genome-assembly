#!/usr/bin/env python3
"""Step 2c of the dN/dS analysis: HyPhy aBSREL (and optionally BUSTED) on the
same orthogroups as script 48, as an independent check on the codeml branch-site
calls.

For every <OG>.pep.fa / <OG>.cds.fa pair written by script 43:
  MAFFT (--auto) protein alignment -> PAL2NAL codon alignment (FASTA)
  -> for each foreground species, a copy of the pruned species tree with that
     tip labelled {Foreground}
  -> hyphy absrel --branches Foreground      (episodic diversifying selection)
  -> hyphy busted --branches Foreground      (only with --methods absrel,busted)

aBSREL reports a Holm-Bonferroni corrected P value per tested branch; this
script also applies Benjamini-Hochberg across orthogroups to the uncorrected
P values, so the threshold matches script 48.

Usage (in the dnds_paml environment):
  python3 50_dnds_hyphy_absrel_v1.py --set-dir 09_dnds/01_orthologs_v1/B4 \
      --tree species_tree.nwk --fg S_solidus,S_cotti \
      --out 09_dnds/04_hyphy_B4 --threads 16

  # only the orthogroups codeml flagged, for a quick cross-check:
  python3 50_dnds_hyphy_absrel_v1.py ... --og-list codeml_psg_ogs.txt

Writes <out>/hyphy_results.tsv and <out>/work/<OG>/. Refuses to write into an
existing output directory.
"""
import argparse, json, re, shutil, subprocess, sys
from multiprocessing import Pool
from pathlib import Path


# ---------- Newick (same conventions as script 48) ----------
def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0

    def node():
        nonlocal pos
        n = {"children": [], "name": ""}
        if s[pos] == "(":
            pos += 1
            while True:
                n["children"].append(node())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
        m = re.match(r"[^,():;]*", s[pos:])
        lab = m.group(0)
        pos += len(lab)
        if s[pos:pos + 1] == ":":
            pos += 1
            m = re.match(r"[0-9.eE+-]+", s[pos:])
            pos += len(m.group(0))
        if not n["children"]:
            n["name"] = lab.strip().strip("'\"")
        return n
    return node()


def prune(n, keep):
    if not n["children"]:
        return n if n["name"] in keep else None
    kids = [k for k in (prune(c, keep) for c in n["children"]) if k]
    if not kids:
        return None
    return kids[0] if len(kids) == 1 else {"children": kids, "name": ""}


def write_newick(n, fg=None):
    if not n["children"]:
        return n["name"] + ("{Foreground}" if n["name"] == fg else "")
    return "(" + ",".join(write_newick(c, fg) for c in n["children"]) + ")"


def tips(n):
    return [n["name"]] if not n["children"] else [t for c in n["children"] for t in tips(c)]


def fasta(p):
    out = []
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            out.append([line[1:], ""])
        elif line:
            out[-1][1] += line
    return out


def bh(ps):
    idx = sorted(range(len(ps)), key=lambda i: ps[i])
    n = len(ps)
    out = [1.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(idx), 1):
        prev = out[i] = min(prev, ps[i] * n / (n - rank + 1))
    return out


def absrel_fields(js, fg):
    """Pull the foreground branch's result out of an aBSREL JSON."""
    d = {}
    ba = js.get("branch attributes", {})
    attrs = {}
    for part in ba.values():
        if isinstance(part, dict) and fg in part and isinstance(part[fg], dict):
            attrs = part[fg]
            break
    for src, dst in (("Uncorrected P-value", "P"), ("Corrected P-value", "P_holm"),
                     ("LRT", "LRT"), ("Baseline MG94xREV omega ratio", "omega_baseline"),
                     ("Rate classes", "rate_classes")):
        if src in attrs:
            d[dst] = attrs[src]
    rd = attrs.get("Rate Distributions")
    if isinstance(rd, list) and rd:
        try:
            top = max(rd, key=lambda x: x[0])
            d["omega_max"], d["prop_omega_max"] = round(float(top[0]), 4), round(float(top[1]), 4)
        except (TypeError, ValueError, IndexError):
            pass
    tr = js.get("test results", {})
    for k in ("P-value", "p-value"):
        if k in tr:
            d["P_overall"] = tr[k]
            break
    return d


def busted_p(js):
    tr = js.get("test results", {})
    for k in ("p-value", "P-value"):
        if k in tr:
            return tr[k]
    return None


def one(args):
    og, set_dir, work, tree, fgs, nogap, methods = args
    d = work / og
    d.mkdir(parents=True)
    pep, cds = fasta(set_dir / f"{og}.pep.fa"), fasta(set_dir / f"{og}.cds.fa")
    sp = [h.split("|")[0] for h, _ in pep]
    row = {"Orthogroup": og, "Species": ",".join(sp),
           "Proteins": ",".join(h.split("|", 1)[1] for h, _ in pep)}
    with open(d / "pep.fa", "w") as f:
        for h, s in pep:
            f.write(f">{h.split('|')[0]}\n{s}\n")
    with open(d / "cds.fa", "w") as f:
        for h, s in cds:
            f.write(f">{h.split('|')[0]}\n{s}\n")
    try:
        aln = subprocess.run(["mafft", "--auto", "--quiet", "pep.fa"], cwd=d,
                             capture_output=True, text=True, check=True).stdout
        (d / "pep.aln").write_text(aln)
        cmd = ["pal2nal.pl", "pep.aln", "cds.fa", "-output", "fasta", "-codontable", "1"]
        if nogap:
            cmd.append("-nogap")
        codon = subprocess.run(cmd, cwd=d, capture_output=True, text=True, check=True).stdout
        if not codon.strip():
            row["Status"] = "pal2nal_empty"
            return row
        (d / "codon.fna").write_text(codon)
        row["Codons"] = len(fasta(d / "codon.fna")[0][1]) // 3

        pruned = prune(tree, set(sp))
        if pruned is None or sorted(tips(pruned)) != sorted(sp):
            row["Status"] = "tree_species_mismatch"
            return row
        for fg in fgs:
            if fg not in sp:
                continue
            tf = d / f"tree_{fg}.nwk"
            tf.write_text(write_newick(pruned, fg=fg) + ";\n")
            for meth in methods:
                out_json = d / f"{meth}_{fg}.json"
                r = subprocess.run(
                    ["hyphy", "CPU=1", meth, "--alignment", "codon.fna", "--tree", tf.name,
                     "--branches", "Foreground", "--output", out_json.name, "--code", "Universal"],
                    cwd=d, capture_output=True, text=True)
                if not out_json.exists():
                    (d / f"{meth}_{fg}.log").write_text(
                        f"exit {r.returncode}\n--- stdout ---\n{r.stdout[-4000:]}"
                        f"\n--- stderr ---\n{r.stderr[-4000:]}")
                    row[f"Status_{meth}_{fg}"] = "no_json"
                    continue
                try:
                    js = json.loads(out_json.read_text())
                except json.JSONDecodeError:
                    row[f"Status_{meth}_{fg}"] = "bad_json"
                    continue
                if meth == "absrel":
                    for k, v in absrel_fields(js, fg).items():
                        row[f"absrel_{k}_{fg}"] = v
                else:
                    row[f"busted_P_{fg}"] = busted_p(js)
        row["Status"] = "ok"
    except subprocess.CalledProcessError as e:
        row["Status"] = f"failed:{Path(e.cmd[0]).name}"
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set-dir", type=Path, required=True)
    ap.add_argument("--tree", type=Path, required=True, help="Newick species tree")
    ap.add_argument("--fg", default="S_solidus,S_cotti")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--methods", default="absrel", help="absrel, or absrel,busted")
    ap.add_argument("--keep-gaps", action="store_true")
    ap.add_argument("--og-list", type=Path, help="file with one orthogroup ID per line")
    ap.add_argument("--limit", type=int)
    a = ap.parse_args()
    for t in ("mafft", "pal2nal.pl", "hyphy"):
        if not shutil.which(t):
            sys.exit(f"{t} not found; activate the dnds_paml environment")
    if a.out.exists():
        sys.exit(f"{a.out} exists; choose a new --out")
    methods = [m.strip() for m in a.methods.split(",") if m.strip()]
    for m in methods:
        if m not in ("absrel", "busted"):
            sys.exit(f"unknown method {m}")
    fgs = [x for x in a.fg.split(",") if x]
    tree = parse_newick(a.tree.read_text())
    print("species tree tips:", sorted(tips(tree)))
    ogs = sorted(p.name[:-7] for p in a.set_dir.glob("*.pep.fa"))
    if a.og_list:
        want = {l.strip() for l in open(a.og_list) if l.strip()}
        missing = want - set(ogs)
        ogs = [o for o in ogs if o in want]
        print(f"--og-list: {len(ogs)} of {len(want)} found"
              + (f"; missing {sorted(missing)[:5]}" if missing else ""))
    if a.limit:
        ogs = ogs[:a.limit]
    if not ogs:
        sys.exit(f"no orthogroups selected from {a.set_dir}")
    work = a.out / "work"
    work.mkdir(parents=True)
    print(f"{len(ogs)} orthogroups, foreground {fgs}, methods {methods}, "
          f"{a.threads} threads", flush=True)

    rows = []
    with Pool(a.threads) as pool:
        for n, row in enumerate(pool.imap_unordered(
                one, [(og, a.set_dir, work, tree, fgs, not a.keep_gaps, methods) for og in ogs],
                chunksize=2), 1):
            rows.append(row)
            if n % 50 == 0:
                print(n, "done", flush=True)

    cols = ["Orthogroup", "Species", "Proteins", "Codons", "Status"]
    for fg in fgs:
        if "absrel" in methods:
            cols += [f"absrel_P_{fg}", f"absrel_FDR_{fg}", f"absrel_P_holm_{fg}", f"absrel_LRT_{fg}",
                     f"absrel_omega_max_{fg}", f"absrel_prop_omega_max_{fg}",
                     f"absrel_omega_baseline_{fg}", f"absrel_P_overall_{fg}", f"Status_absrel_{fg}"]
        if "busted" in methods:
            cols += [f"busted_P_{fg}", f"busted_FDR_{fg}", f"Status_busted_{fg}"]
    for fg in fgs:
        for meth in methods:
            key = f"absrel_P_{fg}" if meth == "absrel" else f"busted_P_{fg}"
            ok = [r for r in rows if isinstance(r.get(key), (int, float))]
            if not ok:
                continue
            fdr = f"absrel_FDR_{fg}" if meth == "absrel" else f"busted_FDR_{fg}"
            for r, q in zip(ok, bh([float(r[key]) for r in ok])):
                r[fdr] = q

    rows.sort(key=lambda r: r["Orthogroup"])
    with open(a.out / "hyphy_results.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "NA")) for c in cols) + "\n")
    print("->", a.out / "hyphy_results.tsv")

    from collections import Counter
    print("status:", dict(Counter(r["Status"] for r in rows)))
    for fg in fgs:
        for meth in methods:
            fdr = f"absrel_FDR_{fg}" if meth == "absrel" else f"busted_FDR_{fg}"
            holm = f"absrel_P_holm_{fg}"
            n_fdr = sum(1 for r in rows if isinstance(r.get(fdr), float) and r[fdr] < 0.05)
            msg = f"{fg} {meth}: {n_fdr} genes at BH FDR < 0.05"
            if meth == "absrel":
                n_holm = sum(1 for r in rows if isinstance(r.get(holm), (int, float))
                             and float(r[holm]) < 0.05)
                msg += f"; {n_holm} at the branch-level Holm P < 0.05 reported by aBSREL"
            print(msg)


if __name__ == "__main__":
    main()
