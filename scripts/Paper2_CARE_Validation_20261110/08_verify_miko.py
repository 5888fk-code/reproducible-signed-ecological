"""Independently reconstruct four mixtures and verify symmetric score changes."""

from pathlib import Path
import json

import numpy as np
import pandas as pd


def main():
    project = Path(__file__).resolve().parent
    root = project / "results/miko_pilot"
    source = pd.read_csv(root / "source_linear_profiles.tsv", sep="\t")
    weights = pd.read_csv(project / "inputs/frozen_d8_weights.tsv", sep="\t", index_col=0)
    cores = ["malignant", "myeloid", "neural_glial"]
    checks = []
    for cohort in ["concordant_specimens", "release_label_sensitivity"]:
        output = root / cohort
        pairs = pd.read_csv(output / "scored_pairs.tsv", sep="\t")
        expected = pd.read_csv(output / "mixture_scores.tsv", sep="\t")
        for mode in ["equal_nucleus", "umi_weighted"]:
            calibration = pd.read_csv(output / f"{mode}_calibration.tsv", sep="\t", index_col="gene")
            genes = calibration.index
            usable = calibration.usable
            a = weights.loc[genes[usable]].to_numpy()

            def profile(sample):
                data = source[(source["sample"] == sample) & source.lineage.isin(cores)]
                expression = data.pivot(index="gene", columns="lineage",
                                         values="mean_per_nucleus_CPM").loc[genes, cores].to_numpy()
                info = data.groupby("lineage").first().loc[cores]
                fraction = info.nuclei.to_numpy(dtype=float)
                if mode == "umi_weighted":
                    fraction = info.full_library_UMI.to_numpy(dtype=float)
                    expression = data.pivot(index="gene", columns="lineage",
                                             values="sum_UMI").loc[genes, cores].to_numpy()
                    expression = expression / fraction * 1e6
                return expression, fraction / fraction.sum()

            def score(expression):
                z = (np.log2(expression[usable] + 1) - calibration.primary_median[usable].to_numpy())
                z /= calibration.scale[usable].to_numpy()
                return (z @ a) / np.abs(a).sum(axis=0)

            error = 0.0
            for pair in pairs.itertuples(index=False):
                first, p0 = profile(pair.primary)
                last, p1 = profile(pair.recurrence)
                mixtures = {"M00": score(first @ p0), "M10": score(first @ p1),
                            "M01": score(last @ p0), "M11": score(last @ p1)}
                for name, values in mixtures.items():
                    row = expected[(expected["mode"] == mode) & (expected.patient_id == pair.patient_id)
                                   & (expected.mixture == name)]
                    assert len(row) == 1
                    gap = np.abs(values - row[weights.columns].to_numpy()[0]).max()
                    error = max(error, gap)
                    assert np.allclose(values, row[weights.columns].to_numpy()[0], atol=1e-9, rtol=1e-10)
                total = mixtures["M11"] - mixtures["M00"]
                expression = ((mixtures["M01"] - mixtures["M00"]) +
                              (mixtures["M11"] - mixtures["M10"])) / 2
                composition = ((mixtures["M10"] - mixtures["M00"]) +
                               (mixtures["M11"] - mixtures["M01"])) / 2
                assert np.allclose(total, expression + composition, atol=1e-10)
            checks.append({"cohort": cohort, "mode": mode, "pairs": len(pairs),
                           "max_abs_score_error": float(error), "status": "PASS"})
    (root / "INDEPENDENT_VERIFICATION.json").write_text(json.dumps(checks, indent=2), encoding="utf-8")
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
