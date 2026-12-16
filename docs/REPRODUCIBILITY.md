# Reproducing the submitted analyses

Start with the [repository checks](../README.md) and [software](../environment/README.md). The [map](FIGURE_TABLE_MAP.tsv) uses the final figure numbers. Older folder names reflect the order before figures were combined. The [manifest](RELEASE_MANIFEST.tsv) covers all released files except itself. Source versions identify the script archive, not a license to share inputs.

## What has been tested

**SMOKE_TEST_PASSED** covers parsing and selected numerical checks. **FULL_REPRODUCED** in the map applies only to the specified outputs and starting inputs. **NOT_RUN** identifies paths not rerun for release. **BLOCKED** identifies steps requiring additional files or permissions. The complete study from raw samples is not reproducible from this checkout alone.

1. With Python 3.12, run `python -B workflow/verify.py` to validate the file list and compile Python sources. Run `Rscript --vanilla environment/check.R` to parse the R files and list package versions.
2. For the numerical run in the main README provide the exact submitted reviewer archive. The wrapper checks its SHA-256 and the five review scripts before starting in a temporary directory. It will not overwrite a report. This wrapper and the package checker are release utilities. The statistical implementations are archived sources.
3. Inspect the resulting JSON. The two sets of 15 external spatial edges are compared with the fixed reference. The OCT null uses 1,000 new draws from the frozen matrices with seed 2026082407. The other primary null uses archived draws. FFPE uses an archived summary. Adjusted correlations in Figure 5d are calculated from edge tables. Their intervals and nulls use stored draws. Figure 6g and Supplementary Figure 3 have additional independent checks. The GLASS check uses the submitted summaries and permutations.
4. The separate [data guide](../data/README.md) describes access to the inputs for additional runs. The reviewer archive is not a substitute for controlled raw data or the complete local analysis tree.

## Reruns with authorized local snapshots

Work in a new private copy of `scripts/` for each task. All commands below are relative to that copy unless otherwise stated. Never point a script at the only copy of a frozen result. Several original scripts expect populated source directories, write in place or enforce freeze markers. Do not bypass their checks. Preserve subdirectory names, sample order, package versions and the seeds in the two 00_config/random_seeds.yml files. Additional seeds are specified inline. Times below are approximate wall times from one Windows run with prepared inputs.

### Discovery and transfer

In `GBM_Paper2_BiologicalDirections_Trajectory_MRI`, the R/02 through R/06 scripts describe the sequence from the archived 33-patient backbone to directions, matched controls, spatial scores and spatial nulls. The earlier historical functions and configuration are included for provenance. They do not constitute a stand-alone retraining pipeline. Some earlier helper files including 00_environment.R are external to this snapshot. Use the original frozen orientation and basis.

For the tested geometry step place discovery_mechanism_scores.rds in 06_discovery_spatial_reproducibility. In an empty output workspace retaining R/00_shared.R and 00_config, run:

```powershell
New-Item -ItemType Directory -Path 13_nulls,07_discovery_coupling_geometry,logs,15_tables -Force
Rscript --vanilla R/07_coupling_geometry.R
```

Seven TSV files including the consensus matrix matched the frozen outputs byte for byte (about 6 s). Retain the original signs. R/08 and R/09 implement the trajectory and its null. For transfer the numbered sources 12, 14 and 16 use the frozen discovery files, independent manifests and platform inputs. Use their original freeze prerequisites. The full transfer and early figure builds were not rerun.

### Cell origin and conditional geometry

Follow the cell origin, regional aggregation and decomposition paths in the map. The conditional scripts use existing cohorts, the original frozen scoring transformation, composition references, adjustment and matched directions, in that order. The adjusted spatial analysis and the decomposition of original member RNA are different estimands.

In P2_COSIR_Composition_Closure_20261119 restore inputs/regional_lineage_expression_mass.tsv and the reference tables under results. Create the manifests directory. From the private scripts root run:

```sh
python -B P2_COSIR_Composition_Closure_20261119/scripts/reproduce_from_shared_table.py
```

Check manifests/shared_data_reproduction_checks.json. Eight matrix checks passed (about 1 s). Original cellular extraction and the full conditional bootstrap were not repeated.

### Paired samples and GLASS

Under 17_longitudinal_validation the numbered R sources cover frozen input checks, metadata, coverage, paired aggregation, the common-direction test, sign flips, omissions and independent validation. Preserve the five-pair discovery result separately from external direction summaries. The geometry_constraint_test.R source compares paired changes with fixed relationships. The two diagnostic subgroups are nested in the original cohort.

For the subgroup rerun use the GLASS directory. Restore each of the 15 files named in the inputs vector of analysis.R under inputs/. Copy longitudinal_utils.R and geometry_constraint_test.R from the longitudinal module and its random_seeds.yml. The two matrix paths refer to the analysis and figure exports respectively. Keep the original file names for changes, labels and reference draws. Run from GLASS:

```powershell
New-Item -ItemType Directory -Path result
Rscript --vanilla analysis.R result
```

The selection table, two summaries and two draw tables matched the reference bytes (about 53 s). input_paths.tsv documents local routing and will vary. No diagnosis was reassigned.

### CARE, scoring controls and plots

The CARE bridge precedes within-center covariance estimation. For the tested step restore `patient_deltas.tsv` in both `no_known_GLASS_overlap` and `all_first_recurrences` under Paper2_CARE_Validation_20261110/results/raw_bridge_first_recurrence. Supply the discovery consensus matrix in 07_discovery_coupling_geometry and the anchored directions under 02_freeze in the spatial module. Restore the eight archived input TSVs in Paper2_ScoreStructure_Audit_20261110/inputs. From the private scripts root:

```powershell
$env:OPENBLAS_NUM_THREADS="1"
$env:MKL_NUM_THREADS="1"
$env:OMP_NUM_THREADS="1"
Rscript --vanilla Paper2_CARE_Validation_20261110/06_care_tissue_covariance.R
python -B Paper2_ScoreStructure_Audit_20261110/01_score_structure_audit.py
Rscript --vanilla Paper2_ScoreStructure_Audit_20261110/02_independent_verification.R
python -B Paper2_ScoreStructure_Audit_20261110/03_report_and_plot.py
```

The 21 covariance tables matched in about 48 s. The scoring analysis, independent checks and plot took about 32 s. The provenance file listing local paths is machine dependent. The other 63 TSVs and Supplementary Figure 3 matched the originals.

For the following plots restore the original table and artwork layout used by the builders, including the archived frozen reference, individual changes, compatibility metrics, null summaries, composition and adjusted edge tables. These commands assume the archived working tree with relative paths specified by the scripts. They do not obtain inputs from the network.

```sh
python -B Figures5_7_VisualRedesign_20261119/scripts/figure5.py
python -B Figure6_7_NoDendrogram_20261119/scripts/build_merged.py
python -B Figure6_7_NoDendrogram_20261119/scripts/build_context.py
```

The resulting Figure5.png, Figure6_7_Merged.png and Figure6_7_Context.png matched the approved PNGs of Figures 5, 6 and Supplementary Figure 4 (about 8, 10 and 6 s). PDF metadata may vary. The earlier layout scripts require local artwork, fonts and original authorized section keys. Supply P2_SAMPLE_1 through P2_SAMPLE_4, P2_RANKED_SECTION and P2_SECTION_LABEL from the corresponding private selection records where referenced. PDFTOPPM can specify the local renderer. These steps do not reconstruct the approved artwork from scratch.

Survival prediction, clinical deployment, MRI modeling and causal communication inference are outside the submitted analyses. No new fits or parameter searches are part of the release checks.
