# Uniform eleven-species secretome and MEROPS record

Updated 2026-12-07 from user-reported server completion and ID audits.
Server run: `/work/cyu/Schistocephalus_comparative_genomics/06_secretome/_uniform11_run_v1`.
All eleven species completed; promotion has not been reported. This local update
neither runs predictions nor changes server outputs. Runtime script identity on
the server has not been rechecked against this local copy.

## Code

- `scripts/run_secretome_uniform11_v1.py`: uniform prediction/integration runner;
  default preflight, `--run` only for a new directory. Requires adjacent
  `05c_eggnog_scotti_alliso_uniform_v1.py` for input validation helpers.
- `scripts/test_run_secretome_uniform11_v1.py`: 16 synthetic pipeline tests.
- `scripts/audit_secretome_merops_summary.py`: audit existing annotations and
  export explicit counts outside the completed run; no prediction rerun.

Classical candidates are SignalP-positive with no beta barrel and no TM helix
starting after residue 40. SignalP excludes proteins shorter than 10 aa.
MEROPS retains E-value <=1e-5 and alignment length / subject length >=50%,
selecting one best retained hit per query. This coverage is not query coverage.
Homology labels are not experimental activity validation; legacy filenames
containing `confirmed` do not imply experimental confirmation.

## Reported counts

| Species | Input proteins | Classical | Protease | Inhibitor | Classified total | Unclassified | All MEROPS hits |
|---|---:|---:|---:|---:|---:|---:|---:|
| S_solidus | 9796 | 674 | 59 | 59 | 118 | 0 | 118 |
| S_cotti | 9234 | 468 | 53 | 41 | 94 | 0 | 94 |
| L_intestinalis | 27256 | 407 | 55 | 14 | 69 | 0 | 69 |
| D_latus | 19930 | 473 | 31 | 20 | 51 | 0 | 51 |
| Spirometra_Aus1 | 11064 | 639 | 74 | 50 | 124 | 0 | 124 |
| S_proliferum | 28993 | 865 | 104 | 103 | 207 | 1 | 208 |
| E_multilocularis | 10656 | 467 | 32 | 45 | 77 | 0 | 77 |
| H_microstoma | 10139 | 499 | 28 | 44 | 72 | 0 | 72 |
| E_granulosus | 9985 | 437 | 35 | 43 | 78 | 0 | 78 |
| T_solium | 11854 | 402 | 31 | 34 | 65 | 0 | 65 |
| T_multiceps | 12502 | 471 | 26 | 34 | 60 | 0 | 60 |

The reported audit found zero repeated species/protein IDs and zero category
overlaps. All species had zero Missing_DeepTMHMM2 in the summary.
SignalP exclusions below 10 aa: S_solidus 2, L_intestinalis 6,
E_multilocularis 1; all others zero.

The existing `Total` column counts classified proteins only. Future runner
outputs use `Classified_total` and add `All_MEROPS_hits`; historical tables and
COMPLETE.json checksums must not be edited in place.

S_proliferum BHF77238.1 remains Unclassified: MER0001767, X52.001, family SPE,
reference description penicillin-binding protein 2 (Neisseria flavescens).
Identity 47.917%, alignment 144 aa, E=1.88e-34, subject coverage 95.36%.
This hit alone establishes neither bacterial contamination nor enzyme activity.
E_multilocularis includes 1,464 CDS proteins without gene Parent: its 10,656
inputs are not a verified one-per-gene representative set. Low protein BUSCO
completeness in Ligula and D. latus limits biological interpretation of counts.

## Audit an existing run without rerunning predictions

From the server repository checkout:

```bash
ROOT=/work/cyu/Schistocephalus_comparative_genomics
python3 comparative-genomics/scripts/audit_secretome_merops_summary.py \
  --run "$ROOT/06_secretome/_uniform11_run_v1" \
  --out "$ROOT/03_qc/secretome_uniform11_merops_audit_v1"
```

The audit also checks MEROPS IDs against each classical-secretome ID list.
That additional membership check remains to be run on the server. Existing
output directories are refused. No promotion or Git push was performed here.
