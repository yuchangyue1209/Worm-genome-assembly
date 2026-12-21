#!/usr/bin/env bash
# Mask both Schistocephalus assemblies with one combined repeat library.
#
# The per-species RepeatModeler libraries are not interchangeable: the LTR
# structural search contributed 222 LTR consensus sequences to the S. cotti
# library, whereas for S. solidus LTR_Retriever filtering returned no results
# ("No LTRs identified through structural analysis" in the RepeatModeler log).
# Masking statistics from the per-species runs are therefore not comparable,
# and the repeat content reported in the manuscript comes from this run.
#
# The masked assemblies used for gene prediction are the per-species ones and
# are NOT replaced by this script.
set -euo pipefail

BASE=/work/cyu/Schistocephalus_comparative_genomics
OUT=$BASE/12_repeats_combined/v1
SOL_LIB=/work/cyu/annotation/ssol-annotation/results/repeats/ssol-families.fa
COT_LIB=/work/cyu/assembly/worm/scotti/repeats/01_repeatmodeler_fixed/Scotti_ragtag_nuclear-families.fa
SOL_FA=/work/shared/Ssolidus_release_v1.0_preNCBI_20260831/assembly/Ssolidus_nuclear.fa
COT_FA=/work/shared/Scotti_release_v1.0_preNCBI_20261118/assembly/Scotti_nuclear.fa

mkdir -p "$OUT"
cd "$OUT"

# Species-prefix the consensus names: both libraries use the same
# rnd-N_family-M numbering, so a plain concatenation would collide.
python3 - "$SOL_LIB" "$COT_LIB" <<'PY'
import sys
out = open("combined-families.raw.fa", "w")
n = {}
for path, tag in ((sys.argv[1], "Ssol"), (sys.argv[2], "Scot")):
    k = 0
    for line in open(path):
        if line.startswith(">"):
            k += 1
            name = line[1:].split()[0]
            if "#" in name:
                base, cls = name.split("#", 1)
                out.write(">%s_%s#%s\n" % (tag, base, cls))
            else:
                out.write(">%s_%s\n" % (tag, name))
        else:
            out.write(line)
    n[tag] = k
out.close()
print("Ssol %d + Scot %d = %d consensi" % (n["Ssol"], n["Scot"], sum(n.values())))
PY

cd-hit-est -i combined-families.raw.fa -o combined-families.fa \
  -c 0.95 -n 10 -aS 0.8 -T 8 -M 16000 -d 0 > cdhit.log 2>&1
echo "non-redundant consensi: $(grep -c '^>' combined-families.fa)"

# symlink the assemblies so that nothing is written into the frozen releases
ln -sf "$SOL_FA" Ssolidus_nuclear.fa
ln -sf "$COT_FA" Scotti_nuclear.fa
ls -lL *.fa

for G in Ssolidus_nuclear Scotti_nuclear; do
  mkdir -p "out_$G"
  RepeatMasker -pa 12 -lib combined-families.fa -dir "out_$G" -gff -xsmall "$G.fa"
done
echo ALL_DONE
