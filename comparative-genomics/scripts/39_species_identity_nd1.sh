#!/usr/bin/env bash
# Mitochondrial ND1 identity check for the sculpin-derived focal genome
# (currently labelled S_cotti in this repository).
#
# Question: does the genome sample belong to Schistocephalus cotti
# (Chubb et al. 2006; type host Cottus gobio, Finland) or to the North
# American sculpin lineage of Heins et al. 2024 (Parasitology 151:626-633)?
#
# Steps
#   1. Download reference ND1/mitogenome records from NCBI.
#   2. BLAST them against the release mitochondrial contig.
#   3. Extract focal ND1 (MITOS GFF), align with all references, trim,
#      build an IQ-TREE ML tree, and summarise group p-distances.
#
# Read-only for the release. Refuses to write into an existing OUT.
# Needs network access to eutils.ncbi.nlm.nih.gov.
# Tools: curl blastn makeblastdb seqkit bedtools mafft trimal iqtree3 python3
#   (server env: conda activate phylo)
set -Eeuo pipefail

PROJECT=${PROJECT:-/work/cyu/Schistocephalus_comparative_genomics}
COTTI_RELEASE_ROOT=${COTTI_RELEASE_ROOT:-/work/shared/Scotti_release_v1.0_preNCBI_20261118}
OUT=${OUT:-"${PROJECT}/08_species_id/nd1_identity_v1"}
THREADS=${THREADS:-4}
IQTREE=${IQTREE:-iqtree3}
FOCAL_LABEL=${FOCAL_LABEL:-Schistocephalus_BC_Cottus_asper}
TRIMAL_GT=${TRIMAL_GT:-0.8}

EUTILS=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
EFETCH="${EUTILS}/efetch.fcgi?db=nuccore&retmode=text"

# S. cotti ND1 (host Cottus gobio; MPI Ploen, unpublished, no locality),
# S. solidus and S. pungitii complete mitogenomes.
COTTI_ND1=KT326911.1,KT326912.1
MITOGENOMES=AP017669.1,MW602516.1,MW602517.1,MW602521.1
# Heins et al. 2024 ND1: OR902521-573 sculpin, 574-593 threespine,
# 594-597 ninespine stickleback hosts (Lakes Aleknagik and Iliamna, Alaska).
HEINS_FIRST=902521
HEINS_LAST=902597

for cmd in curl blastn makeblastdb seqkit bedtools mafft trimal "$IQTREE" python3; do
    command -v "$cmd" >/dev/null 2>&1 || { echo "ERROR: command not found: $cmd" >&2; exit 1; }
done

MT=$(ls "${COTTI_RELEASE_ROOT}"/*/Scotti_mitochondrial.fa 2>/dev/null | head -1 || true)
GFF=$(ls "${COTTI_RELEASE_ROOT}"/*/Scotti_mitochondrial.candidate.v1.0.gff3 2>/dev/null | head -1 || true)
for f in "$MT" "$GFF"; do
    [[ -n "$f" && -s "$f" ]] || { echo "ERROR: mitochondrial FASTA/GFF not found under ${COTTI_RELEASE_ROOT}" >&2; exit 1; }
done

if [[ -e "$OUT" ]]; then
    echo "ERROR: $OUT exists; choose a new OUT" >&2
    exit 1
fi
mkdir -p "$OUT"/{refs,blast,tree}
cd "$OUT"
exec > >(tee -a run.log) 2>&1
echo "# $(date -Is)  MT=$MT  GFF=$GFF"
sha256sum "$MT" "$GFF" > input_checksums.sha256

fetch() {  # fetch <ids> <rettype> <out>
    curl -gsSf --retry 3 "${EFETCH}&id=$1&rettype=$2" > "$3"
    [[ -s "$3" ]] || { echo "ERROR: empty download for $1" >&2; exit 1; }
}

# ---- 1. references ---------------------------------------------------------
fetch "$COTTI_ND1" fasta refs/cotti_nd1.fa
fetch "$MITOGENOMES" fasta refs/mitogenomes.fa
fetch "$MITOGENOMES" fasta_cds_na refs/mitogenomes_cds.fa
seqkit grep -nrip 'gene=(nad1|ND1)\]' refs/mitogenomes_cds.fa > refs/mitogenome_nd1.fa

HEINS_IDS=$(seq -f 'OR%.0f' "$HEINS_FIRST" "$HEINS_LAST" | paste -sd,)
fetch "$HEINS_IDS" fasta refs/heins2024_nd1.fa

# Outgroup: first Diphyllobothriidae mitogenome record with an annotated ND1 CDS
OG_IDS=$(curl -gsSf "${EUTILS}/esearch.fcgi?db=nuccore&retmax=20&term=(Spirometra[Organism]+OR+Dibothriocephalus[Organism])+AND+mitochondrion[Filter]+AND+complete[Title]" \
        | grep -oP '<Id>\K[0-9]+' || true)
: > refs/outgroup_nd1.fa
for id in $OG_IDS; do
    curl -gsSf "${EFETCH}&id=${id}&rettype=fasta_cds_na" > refs/outgroup_cds.fa || continue
    seqkit grep -nrip 'gene=(nad1|ND1)\]' refs/outgroup_cds.fa | seqkit head -n 1 > refs/outgroup_nd1.fa
    [[ -s refs/outgroup_nd1.fa ]] && break
    sleep 0.4
done

n_mg=$(grep -c '>' refs/mitogenome_nd1.fa); n_h=$(grep -c '>' refs/heins2024_nd1.fa)
n_og=$(grep -c '>' refs/outgroup_nd1.fa || true)
echo "ND1 from mitogenomes: $n_mg (expect 4); Heins: $n_h (expect 77); outgroup: $n_og (expect 1)"
[[ "$n_mg" == 4 && "$n_h" == 77 && "$n_og" == 1 ]] || { echo "ERROR: unexpected reference counts" >&2; exit 1; }

# Host metadata for the Heins sequences
for id in ${HEINS_IDS//,/ }; do
    h=$(curl -gsSf "${EFETCH}&id=${id}&rettype=gb" | grep -oP '/host="\K[^"]+' || echo NA)
    printf '%s\t%s\n' "$id" "$h"; sleep 0.4
done > refs/heins2024_hosts.tsv

# ---- 2. BLAST against the focal mitochondrial contig -------------------------
makeblastdb -in "$MT" -dbtype nucl -out blast/focal_mt >/dev/null
FMT="6 qseqid sseqid pident length qlen sstart send evalue"
cat refs/cotti_nd1.fa refs/mitogenomes.fa > blast/refs_query.fa
blastn -query blast/refs_query.fa -db blast/focal_mt -max_target_seqs 5 -max_hsps 1 \
    -outfmt "$FMT" > blast/focal_vs_refs.tsv
# -task blastn: megablast misses the ~20%-divergent stickleback-host sequences
blastn -task blastn -query refs/heins2024_nd1.fa -db blast/focal_mt -max_target_seqs 1 -max_hsps 1 \
    -outfmt "$FMT" > blast/focal_vs_heins.tsv
awk -v F="$HEINS_FIRST" '{n=substr($1,3,6)+0; g=(n<=902573)?"sculpin":(n<=902593)?"threespine":"ninespine";
     s[g]+=$3; c[g]++; if(!(g in mn)||$3<mn[g])mn[g]=$3; if($3>mx[g])mx[g]=$3}
     END{print "group\tn\tmean_pident\tmin\tmax";
         for(g in s) printf "%s\t%d\t%.2f\t%.2f\t%.2f\n",g,c[g],s[g]/c[g],mn[g],mx[g]}' \
    blast/focal_vs_heins.tsv > blast/focal_vs_heins_by_host.tsv
cat blast/focal_vs_refs.tsv blast/focal_vs_heins_by_host.tsv

# ---- 3. ND1 alignment and tree -------------------------------------------------
awk -F'\t' -v L="$FOCAL_LABEL" '$3=="gene" && tolower($9)~/(nad1|nd1)/ {print $1"\t"$4-1"\t"$5"\t"L"\t0\t"$7}' \
    "$GFF" > tree/focal_nd1.bed
[[ $(wc -l < tree/focal_nd1.bed) == 1 ]] || { echo "ERROR: expected one ND1 gene in $GFF" >&2; cat tree/focal_nd1.bed; exit 1; }
bedtools getfasta -fi "$MT" -bed tree/focal_nd1.bed -s -nameOnly | sed 's/(.)$//' > tree/focal_nd1.fa

cat tree/focal_nd1.fa refs/cotti_nd1.fa refs/mitogenome_nd1.fa refs/outgroup_nd1.fa refs/heins2024_nd1.fa \
    | seqkit replace -p '\s.+' -r '' | seqkit replace -p '^lcl\|' -r '' > tree/all_nd1.fa
seqkit stats tree/all_nd1.fa
mafft --adjustdirection --auto tree/all_nd1.fa 2>/dev/null | sed 's/^>_R_/>/' > tree/all_nd1.aln.fa
trimal -in tree/all_nd1.aln.fa -out tree/all_nd1.trim.fa -gt "$TRIMAL_GT"
seqkit stats tree/all_nd1.trim.fa
"$IQTREE" -s tree/all_nd1.trim.fa -m MFP -B 1000 -alrt 1000 -T "$THREADS" --prefix tree/nd1_tree --quiet

# Group mean uncorrected p-distances (pairwise deletion of gaps/ambiguities)
python3 - tree/all_nd1.trim.fa "$FOCAL_LABEL" > tree/group_pdistance.tsv <<'PY'
import sys, itertools, statistics
aln, focal = sys.argv[1], sys.argv[2]
seqs, name = {}, None
for line in open(aln):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    elif name:
        seqs[name].append(line.upper())
seqs = {k: "".join(v) for k, v in seqs.items()}
def group(n):
    if n == focal: return "focal_BC_C_asper"
    if n.startswith("KT32691"): return "S_cotti_C_gobio"
    if n.startswith("OR"):
        x = int(n[2:8])
        return "Heins_sculpin" if x <= 902573 else "Heins_threespine" if x <= 902593 else "Heins_ninespine"
    if "MW602516" in n: return "S_pungitii"
    if any(a in n for a in ("AP017669", "MW602517", "MW602521")): return "S_solidus"
    return "outgroup"
def p(a, b):
    sites = [(x, y) for x, y in zip(a, b) if x in "ACGT" and y in "ACGT"]
    return (sum(x != y for x, y in sites) / len(sites), len(sites)) if sites else (float("nan"), 0)
groups = {}
for n in seqs: groups.setdefault(group(n), []).append(n)
print("group_a\tgroup_b\tn_pairs\tmean_p\tmin_p\tmax_p\tmin_sites")
for ga, gb in itertools.combinations_with_replacement(sorted(groups), 2):
    vals = [p(seqs[a], seqs[b]) for a in groups[ga] for b in groups[gb] if a != b and (ga != gb or a < b)]
    if not vals: continue
    d = [v for v, _ in vals]
    print(f"{ga}\t{gb}\t{len(d)}\t{statistics.mean(d):.4f}\t{min(d):.4f}\t{max(d):.4f}\t{min(s for _, s in vals)}")
PY
grep -E 'focal_BC' tree/group_pdistance.tsv
echo "# done $(date -Is). Tree: $OUT/tree/nd1_tree.treefile"
