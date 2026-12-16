# A reproducible signed ecological geometry across heterogeneous glioblastoma recurrence

**Manuscript under submission**

We asked whether changes between primary and recurrent tumors can differ across patients while remaining compatible with the same positive and negative relationships among six spatial transcriptional programs. This release corresponds to the submitted six-figure manuscript, including the archived GLASS subgroup sensitivity analyses.

## What can be checked

- With this repository alone, verify file hashes and parse the analysis code.
- With the original **Reviewer Data and Code** ZIP available through the submission system, run the offline checks for Figures 4, 5d and 6g, Supplementary Figure 3 and the GLASS subgroup summaries. The archive is supplied separately. No patient files are hosted here.
- With authorized frozen intermediate inputs, run the original spatial, longitudinal, cellular and covariance analyses in separate work directories. The [execution guide](docs/REPRODUCIBILITY.md) identifies tested starting points, limitations and expected outputs. The full raw-data workflow has not been rerun for this release.

## Quick start

Use Python 3.12 and R 4.5.3. Run these commands from a clean checkout. A Windows environment was used for validation.

```sh
python -B workflow/verify.py
Rscript --vanilla environment/check.R
```

For numerical verification, first install the [pinned check dependencies](environment/requirements.txt) in a clean environment. Supply the original ZIP outside this directory and choose a new report path.

```sh
python -m pip install -r environment/requirements.txt
python -B workflow/verify.py --archive ../Paper2_Reviewer_Data_and_Code.zip --rscript Rscript --report ../verification.json
```

The check rejects altered archives. Its assertions distinguish recalculated quantities from frozen summaries. The repository does not include a patient-level dataset, fitted model, figure artwork, or a manuscript file.

## Navigation

- [Figure and table index](docs/FIGURE_TABLE_MAP.tsv)
- [Data sources and access](data/README.md) and [source records](data/sources.tsv)
- [Reproduction instructions](docs/REPRODUCIBILITY.md) and [software](environment/README.md)
- [File checksums and provenance](docs/RELEASE_MANIFEST.tsv)

Data access is governed by each provider. For access questions during review, contact the corresponding authors through the submission system. No open-source redistribution license is granted by this release.
