# S. cotti BRAKER3: successful historical run

The successful run started on 2026-10-31 at 02:12:56; final outputs were
reported at 10:15. The log contains `BRAKER RUN FINISHED`.

## Scripts

- [Initial setup](post-mt/scripts/18a_braker_initial_setup.sh): independent AUGUSTUS configuration and copied protein evidence. Already completed.
- [Successful retry2 launch](post-mt/scripts/18_braker3_etp_corrected.sh): historical ETP launch with 32 threads. Refuses an existing run directory or training species.
- [Read-only completion check](post-mt/scripts/18b_braker3_check_completed.sh): checks files, completion marker and raw feature/FASTA record counts. Does not rerun training.

From the server repository checkout:

```bash
conda activate braker3_annotation
bash scotti/post-mt/scripts/18b_braker3_check_completed.sh
```

## Inputs and configuration

| Item | Successful configuration |
|---|---|
| Run directory | `/work/cyu/annotation/scotti-annotation/results/braker3_etp_v1_retry2` |
| Genome | `/work/cyu/assembly/worm/scotti/repeats/02_repeatmasker/Scotti_nuclear.mt_filtered.ragtag.provisional.fa.masked` |
| RNA evidence | `/work/cyu/annotation/scotti-annotation/results/star/02_rna_alignment/Scotti_nuclear.rnaseq.bam` |
| Protein input | `/work/cyu/annotation/scotti-annotation/results/braker3_etp_v1/input.proteins.fa` |
| Protein source | `/work/cyu/annotation/ssol-annotation/results/evidence/braker_proteins.filtered.fa` (128,216 records) |
| AUGUSTUS config | `/work/cyu/annotation/scotti-annotation/config/augustus_scotti_v1` |
| Training species | `scotti_cyu_etp_v1` |
| GeneMark | `/work/cyu/annotation/software/GeneMark-ETP/bin` |

BRAKER used RNA and protein evidence together (ETP mode), softmasking and
GFF3 output. The nuclear BAM retained 412 references including `ptg000291l`
and excluded `Scotti_mt`. The historical XS audit reported tags on all
26,379,328 spliced alignment records.

The corrected PATH prioritizes `braker3_annotation/bin` before
`stringtie_env/bin`. Biopython 1.88 was verified in the BRAKER environment;
StringTie 2.1.7 came from `stringtie_env`. Initial and retry1 runs failed at
the Bio import check. PATH shadowing is the leading diagnosis, not a
confirmed captured interpreter path. Preserve those failed logs.

## Outputs versus selected release

Raw outputs: `braker.gff3`, `braker.gtf`, `braker.aa`, `braker.codingseq`.
They contain 9,241 genes, 11,471 mRNAs/proteins and 85,079 exon/CDS records.
The later filtered7 review removed seven short models, yielding 9,234 genes
and 11,464 protein isoforms. That baseline was published to
`/work/shared/Scotti_release_v1.0_preNCBI_20261118`.

Do not substitute release counts into historical raw-run checks. These
scripts record the successful configuration; they do not establish an exact
historical package lock or repeat the completed analysis.
