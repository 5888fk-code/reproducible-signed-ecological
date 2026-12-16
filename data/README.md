# Source records and local inputs

[Source records](sources.tsv) lists accessions, persistent links and the specific intended inputs. Use the source repositories' own access processes. Keep data in a private work directory outside the checkout. Do not post case keys, original matrices, stage-level profiles or combined linkage tables.

## Retrieval

For GEO, inspect the Series pages first. Obtain the deposited supplementary matrices, coordinates and sample metadata for the specified platform. For example, this optional command downloads a public series to a local work directory. It has not been run as part of release validation. Check file sizes before downloading.

```r
if (!requireNamespace("GEOquery", quietly=TRUE)) BiocManager::install("GEOquery")
dir.create("incoming", showWarnings=FALSE)
GEOquery::getGEOSuppFiles("GSE194329", baseDir="incoming")
```

- Discovery uses GSE235672, GSE237183, GSE242352 and two samples from GSE270355 identified in the article. Maintain the archived patient and section relationship and exclude duplicate records. The historical frozen representation covers 33 patients, 41 sections and 201 genes. Do not substitute a later refit.
- External transfer uses GSE194329 and GSE318562. Keep OCT separate from FFPE. Use section-level counts with gene symbols, matching coordinates and the original patient grouping. The conditional analysis requires the original section manifest and matched count, feature and barcode order.
- For cell attribution, retrieve processed counts and author annotations for E-MTAB-17183 from BioStudies. Preserve donor, anatomical site, cell type and malignant or host assignment. Match symbols to the frozen original program members. Aggregate capture and regional expression before decomposition. Normalized RNA contributions are not counts of cells.
- GSE254145 supplies paired spatial samples. Keep patient, stage and area-of-interest keys. GSE339484 supplies eligible matched bulk profiles. The GSE174554 analysis is restricted by the archived metadata and coverage rules. The limited or negative tests remain in the longitudinal source.
- CARE uses processed GSE274546 10x nuclear count matrices and the published sample map listed in the source records. Follow provider instructions for any additional approvals. Keep the primary 42 pairs separate from the nested 52-pair sensitivity analysis. For the covariance script, each cohort directory requires patient_deltas.tsv with patient_id, center and the six named program columns. Linkage, pair audits, annotation checkpoints and pseudobulk objects are not distributed. Additional exploratory inputs are listed under Figshare and Zenodo.
- GLASS requires authorized access to the [Synapse project](https://www.synapse.org/Synapse:syn17038081) under its current file-level conditions. Sign in, review the applicable terms and request access from the provider where required. The same-named record syn71730743 has not been confirmed as the exact historical file version. Do not assume that the current download matches the archived matrix.

## Input layout

In a private copy of the spatial module, restore data/03_backbone, 01_manifests, 02_freeze and the appropriate data subdirectories from the historical snapshot. The 17_longitudinal_validation subdirectory uses 03_GSE254145_spatial_discovery/raw_download and 06_GLASS_bulk_validation. The latter needs expression/transcript_count_matrix_all_samples.tsv.gz and clinical/{clinical_surgeries.csv,clinical_cases.csv,biospecimen_aliquots.csv}. The transcript-to-symbol mapping ENST_to_SYMBOL_biomart.rds belongs in 14_validation_C_GLASS. Retain IDH-wildtype primary and first-recurrence pairs. Only the sensitivity subsets use recorded primary pathology and grade. Use the exact same patient key on both sides of each join.

The review ZIP contains GLASS_INPUT_PROVENANCE.tsv. After extracting it privately, run the original checker from that extracted root with your own authorized files:

```sh
python verify_glass_inputs.py --expression ../expression/transcript_count_matrix_all_samples.tsv.gz --clinical-dir ../clinical --mapping ../ENST_to_SYMBOL_biomart.rds
```

Missing or re-exported inputs can fail exact byte comparisons. Access to the reference records does not provide the original processing snapshot automatically. See [execution notes](../docs/REPRODUCIBILITY.md) for the tested intermediate-data routes.
