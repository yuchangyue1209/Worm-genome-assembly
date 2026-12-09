# cotti workflow after mitochondrial assembly

Organized from 2026-10-28; release status synchronized on 2026-11-20; ncRNA Methods documentation updated on 2026-12-03.
**The selected 9,234-gene / 11,464-isoform baseline is now published.** See
[release v1.0](../release_v1.0.md) and [ncRNA/publication details](ncrna_and_release.md).

Assembly root: `/work/cyu/assembly/worm/scotti`. Annotation root: `/work/cyu/annotation/scotti-annotation`.

These scripts were organized from commands and results supplied in the conversation. Steps without complete original commands are reconstructions, not copies of the original server scripts. No server analysis was rerun during this update.
Do not execute every numbered script in sequence: the directory includes completed experiments as well as the selected annotation workflow.

## Selected inputs

Nuclear annotation input: `final/Scotti_nuclear.mt_filtered.ragtag.provisional.fa`, containing 412 sequences and 991,317,046 bp.
This is the assembly after RagTag and before SAMBA, with four whole mitochondrial candidate sequences removed (89,757 bp). Large nuclear sequences with local mitochondrial matches were retained.

Validated HiFi reads: `reads/hifi/scotti_2.from_bam.fastq.gz`, containing 4,662,246 reads and 26,074,063,243 bp.
The older `scotti_2.fastq` is malformed and must not be used by these scripts. Whether its corruption arose during merging or transfer remains unresolved.

Mitochondrial working package: `mitochondria/08_working_release/Scotti_mt_working_v1`. Assembly length: 15,437 bp. Annotation: 12 protein-coding genes, 22 tRNAs, and 2 rRNAs. The GFF3 passed GenomeTools validation but remains a working candidate.

## Script index

|Script|Purpose and status|
|---|---|
|00_config.sh|Shared server paths; does not launch analysis|
|01_samba_hifi_experiment.sh|Reconstructed HiFi experiment using `-d asm -m 5000`; experiment completed, output not selected for annotation|
|02_compare_assemblies.py|Assembly statistics and exact sequence comparisons independent of names, order, and orientation; exports changed sequences|
|03_primary_depth_assessment.sh|Reconstructed primary-contig PAF/pbcstat assessment; assessment completed|
|04_primary_busco.sh|Reconstructed primary BUSCO command; assessment completed|
|05_map_hifi_to_samba.sh|HiFi mapping to new SAMBA output; historical experiment completed|
|06_mt_source_tracking.sh|BLAST evidence across primary, RagTag, and SAMBA assemblies|
|07_separate_reviewed_mt.py|Reconstructs reviewed RagTag-only mitochondrial separation in a new output directory|
|08_repeatmodeler.sh|Completed; do not launch a duplicate|
|09_raw_fastqc.sh|Raw RNA quality control; completed|
|10_sortmerna_pilot.sh|Reconstructed first-100,000-pair pilot; original pilot completed|
|11_run_rrna_chunks.py|Full paired screening with bounded chunks, validation, compression, checkpoints, and resume support|
|12_launch_full_rrna_filter.sh|Completed: 253 chunks; /work temporary storage|

Run shell scripts with `bash`, not `sh`. Activate the environment stated in each script first.
Directories ending in `_reconstructed` protect historical results. Scripts refuse existing output directories by default.
The comparison and separation Python scripts require Biopython. The full RNA filtering script requires Python's standard library and an installed SortMeRNA executable.

Comparison example, on the server in the genome_assembly environment:

```bash
python3 02_compare_assemblies.py /work/cyu/assembly/worm/scotti/qc/comparison_reconstructed \
 before=/work/cyu/assembly/worm/scotti/raw/scotti_2_ragtag_500min_direct.fasta \
 new=/work/cyu/assembly/worm/scotti/scaffolding/samba_hifi_asm_m5000/input.fa.scaffolds.fa
```

## RNA screening and storage failure

Kyle identified the raw input as uncleaned paired RNA-seq: 505,478,106 reads per mate, 101 bp each.
Quality and adapter checks passed. GC, duplication, and overrepresented-sequence results warranted investigation; most overrepresented sequences matched solidus nuclear rRNA. High duplication alone is not a reason to deduplicate RNA-seq.

Reference: `results/rnaseq_qc/02_overrepresented_check/solidus_nuclear_rrna.fa`, containing 761 solidus annotation intervals. This cross-species reference cannot guarantee complete removal of cotti rRNA or distinguish host-derived rRNA.

Pilot validation confirmed mate identities and conservation of all 100,000 input pairs:

- rRNA-associated output: 74,077 pairs (74.08%).
- Retained output: 25,923 pairs (25.92%).

The 73.48% in the SortMeRNA log is a per-read hit rate. With `--paired_in`, a hit in either mate sends both mates to the rRNA-associated output. Retained reads should not be described as pure mRNA.

Reading `/scratch/cyu` and writing a temporary file both failed with EIO. Free space reported by df does not establish that the filesystem is usable. An administrator should investigate; these scripts do not attempt filesystem repairs.
The first failed launch left two empty output directories. Their emptiness was confirmed; the next supplied command removes only those empty directories with rmdir before launching the /work version. The full run subsequently completed successfully; see current_status.md.

The full script validates the original pilot, then filters sequential chunks without changing raw inputs. It deletes only its own successful chunk's temporary directory after validating and compressing the outputs. Failed chunks are retained.
It requires at least 100 GiB free before each chunk. Outputs go to `data/rnaseq/rrna_screened_v1/{rrna,non_rrna}`. Logs, counts, input records, and mate file lists go to `results/rnaseq_qc/05_sortmerna_full`.

Resume requires matching configuration: retain the two-million-pair chunk size rather than reverting to the ten-million default. Failed chunks with compressed outputs but no checkpoint require manual review; the script will not overwrite them.

## Subsequent scripts and current status

|Script|Purpose and status|
|---|---|
|13_repeatmasker.sh|Completed softmasking; 72.13% masked|
|14_filtered_fastqc_first_chunk.sh|First retained-chunk QC supplied; completion not reported|
|15_star_reference_and_index.sh|Completed nuclear-plus-mt index; omits sjdbOverhang at annotation-free indexing|
|16_star_rna_alignment.sh|Completed two-pass STAR mapping with sjdbOverhang 100 and XS tags|
|17_nuclear_bam.sh|Completed mt exclusion; 412 nuclear references and ptg000291l retained|
|18_braker3_etp_corrected.sh|Completed historical retry2 launch; do not rerun|
|18a_braker_initial_setup.sh|Historical initial configuration/protein copy; already done, do not repeat|
|18b_braker3_check_completed.sh|Read-only completion and raw-count check for the successful retry2 run|

The earlier command included sjdbOverhang during annotation-free indexing and failed. Script 15 records the corrected successful method. RNA mapping uses the unmasked nuclear-plus-mt reference; BRAKER uses only the softmasked nuclear FASTA and nuclear BAM.
The BRAKER dependency check initially failed because its selected Python could not import Bio. The active BRAKER environment itself has Biopython 1.88. PATH shadowing by stringtie_env is the leading explanation; the corrected launch prioritizes braker3_annotation/bin and checks Bio after setting PATH. Retry2 subsequently completed successfully; see current_status.md.

See [current_status.md](current_status.md) for completed results, exact server paths, and the ptg000291l investigation. See [execution_record.md](execution_record.md) for earlier assembly decisions.

## Post-BRAKER scripts (updated 2026-11-04)

All scripts and comments are English. These reconstruct commands/results already discussed; updating local files does not run server jobs.

|Script|Purpose/status|
|---|---|
|19_protein_qc_and_longest.py|Completed protein QC and longest-isoform selection; requires a new --out directory|
|20_busco_proteins.sh|Completed raw10, longest10, and longest12 evaluations; existing BUSCO runs are protected|
|21_busco_comparison_and_stop_audit.py|Completed odb10 comparison and authoritative Miniprot stop audit; requires new --out|
|22_candidate_region_mapping.sh|Completed base-level mapping of previously extracted candidate regions; -c is essential|
|23_swissprot_diamond.sh|Completed all-isoform search using the solidus Swiss-Prot database|
|24_protein_support_audit.py|Completed short/long/X support audit; requires a new --out|
|25_eggnog_mapper.sh|Completed original search; corrected installed CLI uses -i/-m; retained-ID evidence is integrated|
|26_interproscan_pending.sh|Historical template; the original 11,471-protein search completed and retained-ID evidence is integrated|
|32_build_scotti_te_review.py|Builds a non-destructive TE evidence table from RepeatMasker context and functional evidence|
|33_verify_scotti_te_review_fixture.py|Synthetic regression test for interval arithmetic and review-tier classification|
|34_review_scotti_te_first30.py|Creates the documented first-30 manual-review packet and decision summaries|
|35_build_scotti_te_next84_packet.py|Creates the next packet: 14 unresolved first-pass candidates plus 70 remaining candidates|
|36_finalize_scotti_te_case_review.py|Summarizes all 100 reviewed cases and optionally builds the 9,202-protein TE-exclusion sensitivity set|

Example QC reconstruction in a new output directory:
```bash
python3 19_protein_qc_and_longest.py --out /work/cyu/annotation/scotti-annotation/results/annotation_qc/longest_reconstructed
```
Script 20 expects the original documented longest-protein path, not this reconstruction path. Existing completed results should be reviewed rather than rerun.
The candidate extraction, overlap, and regional RNA scripts originally supplied inline are summarized in candidate_review.md; they are not falsely represented as fully recovered server scripts here.

The primary-genome and cotti protein BUSCO comparison uses odb10 (954 groups). Comparison with the documented solidus final release uses odb12 (672 groups). Percentages from different lineages must not be treated as a change in annotation quality.

The current `filtered7` candidate contains 9,234 genes/primary proteins and
11,464 isoforms. TE screening is review-only: 8,975 primary proteins have no
screening signal, 126 have repeat context only, 33 require generic-domain
review, 70 require functional-candidate review, 29 are priority functional
reviews, and one is a host-context review. No gene or protein sequence was
removed by the screening scripts. The completed case review classifies 32 as
strong TE-associated candidates, 21 as cellular/shared-domain cases to retain,
and 47 as unresolved and retained. Script 36 can create a reversible
9,202-protein sensitivity FASTA that omits only the 32 primary proteins; it is
not a final non-TE annotation and does not modify the GFF3, CDS, genome, or
source protein files. Protein BUSCO odb12 is unchanged after exclusion:
C:73.5%[S:72.5%,D:1.0%],F:9.8%,M:16.7%,n:672.

## ncRNA, snapshot and publication scripts

These are the later scripts actually supplied for the successful server work,
including the corrected mitochondrial locus count and verified `--resume`.
Helper modules retain their original basenames so Python imports remain valid.

| Directory / entry point | Recorded outcome |
|---|---|
| `scripts/ncrna/build_scotti_trna_candidate.py` | 344 corrected high-confidence precursor tRNA loci |
| `scripts/ncrna/build_scotti_ncrna_candidate.py` | 3,337 Rfam candidates plus the 344 tRNA loci; GFF3 passed |
| `scripts/ncrna/audit_scotti_ncrna_repeat_context.py` | All 3,681 retained; TE/Small-RNA/other context separated |
| `scripts/release/freeze_scotti_working_snapshot.py` | 63 files frozen and checked; baseline 9,234 / sensitivity 9,202; zero BUSCO group-status changes |
| `scripts/release/publish_scotti_shared_release.py` | Published v1.0 baseline to `/work/shared`; source files preserved |
| `scripts/ncrna/verify_*_fixture.py`, `scripts/release/verify_*_fixture.py` | Local synthetic checks, not new biological analyses |

The shared package was published successfully on 20 November 2026. The
9,202-record sensitivity set is provenance only. Do not rerun completed
builders against their existing directories. See the record for source paths,
the `--breakdown` tRNA correction and mitochondrial `gene`/`ncRNA_gene` check.

## ncRNA Methods update (2026-12-03)

See [filtering interpretation](ncrna_and_release.md#filtering-interpretation-and-methods-update-2026-12-03)
and [Methods text](Methods_ncRNA.txt). The existing builders retain their original
selection rules. The new `scripts/ncrna/collect_scotti_ncrna_methods.py` reads completed
outputs to recover category counts and historical version evidence.

On the server, after copying the new collector into this script directory:

```bash
python3 scripts/ncrna/collect_scotti_ncrna_methods.py \
  --root /work/cyu/annotation/scotti-annotation \
  --out /work/cyu/annotation/scotti-annotation/results/ncrna_v1/07_methods_evidence_20261203
```

Run from this post-mt directory, or use the collector's absolute path. The output
must be new. `verify_methods_fixture.py` exercises synthetic data only. The collector
has not yet been reported as run against the real server outputs. Direct upload
from the assistant was blocked by SSH authentication; no server update is claimed.
