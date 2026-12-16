"""Independently check R's centered covariance, nulls, and label enumeration."""

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    project = Path(__file__).resolve().parent
    output = project / "results/care_tissue_covariance"
    programs = ["VASCULAR", "HYPOXIA", "IMMUNE", "ECM", "NEURAL", "REACTIVE"]
    network = (project.parent / "GBM_Paper2_BiologicalDirections_Trajectory_MRI"
               / "07_discovery_coupling_geometry/consensus_coupling_matrix.tsv")
    weights = pd.read_csv(network, sep="\t", index_col=0).loc[programs, programs].to_numpy()
    edge = np.triu_indices(6, 1)
    denominator = np.abs(weights[edge]).sum()
    results = []
    summary = pd.read_csv(output / "summary.tsv", sep="\t")
    for row in summary.itertuples(index=False):
        source = (project / "results/raw_bridge_first_recurrence" / row.cohort / "patient_deltas.tsv")
        data = pd.read_csv(source, sep="\t")
        delta = data[programs].to_numpy()
        if row.mode == "unit_patient_vector":
            delta = delta / np.linalg.norm(delta, axis=1, keepdims=True)
        residual = delta.copy()
        for indices in data.groupby("center").indices.values():
            residual[indices] -= delta[indices].mean(axis=0)
        covariance = residual.T @ residual / (len(delta) - data.center.nunique())
        statistic = np.sum(weights[edge] * covariance[edge]) / denominator
        prefix = f"{row.cohort}_{row.mode}"
        archived = pd.read_csv(output / f"{prefix}_centered_deltas.tsv", sep="\t")[programs]
        assert np.allclose(residual, archived.to_numpy(), atol=1e-12, rtol=1e-12)
        assert np.isclose(statistic, row.T, atol=1e-12, rtol=1e-12)
        labels = []
        for permutation in itertools.permutations(range(6)):
            network_relabel = weights[np.ix_(permutation, permutation)]
            labels.append(np.sum(network_relabel[edge] * covariance[edge]) / denominator)
        archived_labels = pd.read_csv(output / f"{prefix}_network_label_reference.tsv", sep="\t")
        assert np.allclose(labels, archived_labels["T"].to_numpy(), atol=1e-12, rtol=1e-12)
        tail = np.count_nonzero(np.asarray(labels) >= statistic - 1e-12 * max(1, abs(statistic)))
        assert tail == row.labels_at_least_observed
        null = pd.read_csv(output / f"{prefix}_patient_null.tsv", sep="\t")["T"].to_numpy()
        p_value = (1 + np.count_nonzero(null >= statistic)) / (len(null) + 1)
        assert np.isclose(p_value, row.patient_permutation_p, atol=1e-12)
        bootstrap = pd.read_csv(output / f"{prefix}_bootstrap.tsv", sep="\t")["T"].to_numpy()
        limits = np.quantile(bootstrap, [.025, .975])
        assert np.allclose(limits, [row.bootstrap_low, row.bootstrap_high], atol=1e-12)
        patient_loo = []
        for patient in range(len(data)):
            keep = np.arange(len(data)) != patient
            reduced = delta[keep].copy()
            centers = data.loc[keep, "center"].reset_index(drop=True)
            for indices in centers.groupby(centers).indices.values():
                reduced[indices] -= reduced[indices].mean(axis=0)
            covariance_loo = reduced.T @ reduced / (len(reduced) - centers.nunique())
            value = np.sum(weights[edge] * covariance_loo[edge]) / denominator
            patient_loo.append({"omitted_patient": data.patient_id.iloc[patient], "T": value})
        pd.DataFrame(patient_loo).to_csv(output / f"{prefix}_patient_leave_one_out.tsv",
                                        sep="\t", index=False)
        results.append({"cohort": row.cohort, "mode": row.mode, "T_independently_verified": statistic,
                        "null_draws": len(null), "bootstrap_draws": len(bootstrap),
                        "label_assignments_at_least_observed": int(tail), "status": "PASS"})
    (output / "INDEPENDENT_VERIFICATION.json").write_text(
        json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
