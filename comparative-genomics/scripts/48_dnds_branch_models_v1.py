#!/usr/bin/env python3
"""Step 2b of the dN/dS analysis: codeml branch and branch-site tests.

For every <OG>.pep.fa / <OG>.cds.fa pair written by script 43 (one sequence per
species), runs in a per-orthogroup working directory:

  MAFFT (--auto) protein alignment -> PAL2NAL codon alignment
  -> codeml, with the species tree pruned to the set and the foreground marked #1:

    M0          model=0 NSsites=0              one omega for the whole tree
    two-ratio   model=2 NSsites=0              separate omega on the foreground
    bsA null    model=2 NSsites=2 fix_omega=1  branch-site model A, omega2 = 1
    bsA alt     model=2 NSsites=2 fix_omega=0  branch-site model A, omega2 free

  LRTs (1 d.f. each): two-ratio vs M0 -> rapidly evolving gene (REG);
  bsA alt vs bsA null -> positive selection on the foreground (PSG), with
  Benjamini-Hochberg correction over the orthogroups tested per foreground.

The tree comes from --tree (a Newick species tree whose tips are the species
names used by script 43); it is pruned to the species present and written
without branch lengths, so codeml estimates them. No topology is hard-coded.

Usage (in the dnds_paml environment):
  python3 48_dnds_branch_models_v1.py --set-dir 09_dnds/01_orthologs_v1/B4 \
      --tree species_tree.nwk --fg S_solidus,S_cotti \
      --out 09_dnds/03_codeml_B4 --threads 16

Writes <out>/branch_site_results.tsv, <out>/psg_<fg>.tsv, <out>/reg_<fg>.tsv
and <out>/work/<OG>/. Refuses to write into an existing output directory.
"""
import argparse, math, re, shutil, subprocess, sys
from multiprocessing import Pool
from pathlib import Path

LNL = re.compile(r"lnL\(.*?\):\s*(-?\d+\.?\d*)")
BEB = re.compile(r"^\s*(\d+)\s+(\w)\s+([\d.]+)(\*{1,2})")
CTL = """seqfile = codon.phy
treefile = tree.nwk
outfile = {out}
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
clock = 0
aaDist = 0
model = {model}
NSsites = {nssites}
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = {fix_omega}
omega = {omega}
fix_alpha = 1
alpha = 0
Malpha = 0
ncatG = 3
getSE = 0
RateAncestor = 0
Small_Diff = .5e-6
cleandata = 0
fix_blength = 0
method = 0
"""
MODELS = {"M0": dict(model=0, nssites=0, fix_omega=0, omega=0.4),
          "two_ratio": dict(model=2, nssites=0, fix_omega=0, omega=0.4),
          "bsA_null": dict(model=2, nssites=2, fix_omega=1, omega=1),
          "bsA_alt": dict(model=2, nssites=2, fix_omega=0, omega=1.5)}


# ---------- Newick ----------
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
        return n["name"] + (" #1" if n["name"] == fg else "")
    return "(" + ",".join(write_newick(c, fg) for c in n["children"]) + ")"


def tips(n):
    return [n["name"]] if not n["children"] else [t for c in n["children"] for t in tips(c)]


# ---------- helpers ----------
def fasta(p):
    out = []
    for line in open(p):
        line = line.strip()
        if line.startswith(">"):
            out.append([line[1:], ""])
        elif line:
            out[-1][1] += line
    return out


def lnl_np(path):
    """Return (lnL, number of parameters) from a codeml main output file."""
    txt = Path(path).read_text()
    m = LNL.search(txt)
    if not m:
        return None, None, txt
    np_ = re.search(r"np:\s*(\d+)", txt)
    return float(m.group(1)), int(np_.group(1)) if np_ else None, txt


def chi2_sf_1df(x):
    """Upper tail of chi-square with 1 d.f.; exact, no scipy."""
    return math.erfc(math.sqrt(max(x, 0.0) / 2.0))


def bh(pvals):
    """Benjamini-Hochberg adjusted p-values, input order preserved."""
    idx = sorted(range(len(pvals)), key=lambda i: pvals[i])
    n = len(pvals)
    out = [1.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(idx), 1):
        q = min(prev, pvals[i] * n / (n - rank + 1))
        out[i] = prev = q
    return out


def run_codeml(d, name, tree_file, spec):
    """Run codeml and parse its output. Some PAML builds exit non-zero on a normal
    run, so success is judged by whether lnL could be read, not by the exit code."""
    ctl = d / f"{name}.ctl"
    ctl.write_text(CTL.format(out=name + ".out", **spec).replace(
        "treefile = tree.nwk", f"treefile = {tree_file}"))
    r = subprocess.run(["codeml", ctl.name], cwd=d, capture_output=True, text=True)
    outfile = d / f"{name}.out"
    if not outfile.exists():
        (d / f"{name}.log").write_text(
            f"exit {r.returncode}\n--- stdout ---\n{r.stdout[-4000:]}\n--- stderr ---\n{r.stderr[-4000:]}")
        return None, None, ""
    lnl, np_, txt = lnl_np(outfile)
    if lnl is None:
        (d / f"{name}.log").write_text(
            f"exit {r.returncode}\n--- stdout ---\n{r.stdout[-4000:]}\n--- stderr ---\n{r.stderr[-4000:]}")
    return lnl, np_, txt


def beb_sites(txt):
    if "Bayes Empirical Bayes" not in txt:
        return ""
    tail = txt.split("Bayes Empirical Bayes", 1)[1]
    hits = []
    for line in tail.splitlines():
        m = BEB.match(line)
        if m and float(m.group(3)) >= 0.95:
            hits.append(f"{m.group(1)}{m.group(2)}({m.group(3)})")
        if line.startswith("The grid") or line.startswith("Time used"):
            break
    return ";".join(hits[:40])


def one(args):
    og, set_dir, work, tree, fgs, nogap = args
    d = work / og
    d.mkdir(parents=True)
    pep, cds = fasta(set_dir / f"{og}.pep.fa"), fasta(set_dir / f"{og}.cds.fa")
    sp = [h.split("|")[0] for h, _ in pep]
    row = {"Orthogroup": og, "Species": ",".join(sp),
           "Proteins": ",".join(h.split("|", 1)[1] for h, _ in pep)}
    with open(d / "pep.fa", "w") as f:
        for (h, s) in pep:
            f.write(f">{h.split('|')[0]}\n{s}\n")
    with open(d / "cds.fa", "w") as f:
        for (h, s) in cds:
            f.write(f">{h.split('|')[0]}\n{s}\n")
    try:
        aln = subprocess.run(["mafft", "--auto", "--quiet", "pep.fa"], cwd=d,
                             capture_output=True, text=True, check=True).stdout
        (d / "pep.aln").write_text(aln)
        cmd = ["pal2nal.pl", "pep.aln", "cds.fa", "-output", "paml", "-codontable", "1"]
        if nogap:
            cmd.append("-nogap")
        phy = subprocess.run(cmd, cwd=d, capture_output=True, text=True, check=True).stdout
        if not phy.strip():
            row["Status"] = "pal2nal_empty"
            return row
        (d / "codon.phy").write_text(phy)
        first = phy.split("\n", 1)[0].split()
        row["Codons"] = int(first[1]) // 3 if len(first) > 1 else 0

        pruned = prune(tree, set(sp))
        if pruned is None or sorted(tips(pruned)) != sorted(sp):
            row["Status"] = "tree_species_mismatch"
            return row
        (d / "tree_plain.nwk").write_text(write_newick(pruned) + ";\n")
        l0, _, _ = run_codeml(d, "M0", "tree_plain.nwk", MODELS["M0"])
        row["lnL_M0"] = l0
        if l0 is None:
            log = d / "M0.log"
            tail = log.read_text().strip().splitlines()[-3:] if log.exists() else []
            row["Status"] = "codeml_M0_failed: " + " | ".join(t.strip() for t in tail if t.strip())
            return row
        for fg in fgs:
            if fg not in sp:
                continue
            tf = f"tree_{fg}.nwk"
            (d / tf).write_text(write_newick(pruned, fg=fg) + ";\n")
            l2, _, t2 = run_codeml(d, f"two_ratio_{fg}", tf, MODELS["two_ratio"])
            ln, _, _ = run_codeml(d, f"bsA_null_{fg}", tf, MODELS["bsA_null"])
            la, _, ta = run_codeml(d, f"bsA_alt_{fg}", tf, MODELS["bsA_alt"])
            if None in (l0, l2, ln, la):
                row[f"Status_{fg}"] = "codeml_parse_failed"
                continue
            d_reg = 2 * (l2 - l0)
            d_psg = 2 * (la - ln)
            row[f"lnL_two_ratio_{fg}"] = l2
            row[f"P_REG_{fg}"] = chi2_sf_1df(d_reg)
            row[f"lnL_bsA_null_{fg}"] = ln
            row[f"lnL_bsA_alt_{fg}"] = la
            row[f"P_PSG_{fg}"] = chi2_sf_1df(d_psg)
            row[f"BEB_{fg}"] = beb_sites(ta)
            m = re.search(r"w \(dN/dS\) for branches:\s*([\d.]+)\s+([\d.]+)", t2)
            if m:
                row[f"omega_bg_{fg}"], row[f"omega_fg_{fg}"] = m.group(1), m.group(2)
            m = re.search(r"foreground w\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", ta)
            if m:
                row[f"omega2_bsA_{fg}"] = m.group(3)
        row["Status"] = "ok"
    except subprocess.CalledProcessError as e:
        row["Status"] = f"failed:{Path(e.cmd[0]).name}"
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set-dir", type=Path, required=True)
    ap.add_argument("--tree", type=Path, required=True, help="Newick species tree")
    ap.add_argument("--fg", default="S_solidus,S_cotti", help="foreground species, comma separated")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--keep-gaps", action="store_true",
                    help="keep gap columns in the codon alignment (default: pal2nal -nogap)")
    ap.add_argument("--limit", type=int, help="run only the first N orthogroups (for a test)")
    a = ap.parse_args()
    for t in ("mafft", "pal2nal.pl", "codeml"):
        if not shutil.which(t):
            sys.exit(f"{t} not found; activate the dnds_paml environment")
    if a.out.exists():
        sys.exit(f"{a.out} exists; choose a new --out")
    fgs = [x for x in a.fg.split(",") if x]
    tree = parse_newick(a.tree.read_text())
    print("species tree tips:", sorted(tips(tree)))
    ogs = sorted(p.name[:-7] for p in a.set_dir.glob("*.pep.fa"))
    if a.limit:
        ogs = ogs[:a.limit]
    if not ogs:
        sys.exit(f"no *.pep.fa in {a.set_dir}")
    work = a.out / "work"
    work.mkdir(parents=True)
    print(f"{len(ogs)} orthogroups, foreground {fgs}, {a.threads} threads", flush=True)

    rows = []
    with Pool(a.threads) as pool:
        for n, row in enumerate(pool.imap_unordered(
                one, [(og, a.set_dir, work, tree, fgs, not a.keep_gaps) for og in ogs],
                chunksize=4), 1):
            rows.append(row)
            if n % 100 == 0:
                print(n, "done", flush=True)

    cols = ["Orthogroup", "Species", "Proteins", "Codons", "Status", "lnL_M0"]
    for fg in fgs:
        cols += [f"lnL_two_ratio_{fg}", f"omega_bg_{fg}", f"omega_fg_{fg}", f"P_REG_{fg}", f"FDR_REG_{fg}",
                 f"lnL_bsA_null_{fg}", f"lnL_bsA_alt_{fg}", f"omega2_bsA_{fg}", f"P_PSG_{fg}",
                 f"FDR_PSG_{fg}", f"BEB_{fg}", f"Status_{fg}"]
    for fg in fgs:
        for kind in ("REG", "PSG"):
            ok = [r for r in rows if r.get(f"P_{kind}_{fg}") is not None]
            if not ok:
                continue
            for r, q in zip(ok, bh([r[f"P_{kind}_{fg}"] for r in ok])):
                r[f"FDR_{kind}_{fg}"] = q

    rows.sort(key=lambda r: r["Orthogroup"])
    with open(a.out / "branch_site_results.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "NA")) for c in cols) + "\n")
    print("->", a.out / "branch_site_results.tsv")

    from collections import Counter
    print("status:", dict(Counter(r["Status"] for r in rows)))
    for fg in fgs:
        for kind, label in (("PSG", "positively selected"), ("REG", "rapidly evolving")):
            hits = sorted((r for r in rows if r.get(f"FDR_{kind}_{fg}") is not None
                           and r[f"FDR_{kind}_{fg}"] < 0.05),
                          key=lambda r: r[f"P_{kind}_{fg}"])
            raw = sum(1 for r in rows if r.get(f"P_{kind}_{fg}") is not None
                      and r[f"P_{kind}_{fg}"] < 0.05)
            print(f"{fg}: {len(hits)} {label} genes at FDR < 0.05 ({raw} at raw P < 0.05)")
            with open(a.out / f"{kind.lower()}_{fg}.tsv", "w") as fh:
                sub = [c for c in cols if not c.endswith(tuple(f"_{o}" for o in fgs if o != fg))]
                fh.write("\t".join(sub) + "\n")
                for r in hits:
                    fh.write("\t".join(str(r.get(c, "NA")) for c in sub) + "\n")


if __name__ == "__main__":
    main()
