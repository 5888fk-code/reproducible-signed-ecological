"""Select a six-patient illustration by primary scores alone."""

from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'Figure1_GLASS_20261111' / 'data'
PROGRAMS = ['VASCULAR', 'HYPOXIA', 'IMMUNE', 'ECM', 'NEURAL', 'REACTIVE']
GROUP_SIZE = 6


def find_group(candidates, remaining, adjacent):
    """Find the lexicographically first clique of the requested size."""
    if remaining == 0:
        return ()
    for position, index in enumerate(candidates[:len(candidates) - remaining + 1]):
        later = candidates[position + 1:]
        group = find_group(later[adjacent[index, later]], remaining - 1, adjacent)
        if group is not None:
            return (index, *group)
    return None


def closest_group(primary, size):
    distances = pdist(primary)
    matrix = squareform(distances)
    thresholds = np.unique(distances)
    indices = np.arange(len(primary))
    lower, upper = 0, len(thresholds) - 1
    while lower < upper:
        middle = (lower + upper) // 2
        if find_group(indices, size, matrix <= thresholds[middle]) is None:
            lower = middle + 1
        else:
            upper = middle
    return list(find_group(indices, size, matrix <= thresholds[lower]))


def main():
    data = pd.read_csv(SOURCE / 'GLASS_plot_coordinates.tsv', sep='\t').sort_values('pair')
    assert len(data) == 115 and data.pair.is_unique
    primary = data[['primary_' + name for name in PROGRAMS]].to_numpy()
    primary_sd = primary.std(axis=0, ddof=1)
    assert np.isfinite(primary).all() and np.all(primary_sd > 0)
    chosen = closest_group(primary / primary_sd, GROUP_SIZE)
    patients = data.iloc[chosen].copy()
    patients.insert(0, 'case', np.arange(1, GROUP_SIZE + 1))
    recurrence = patients[['recurrence_' + name for name in PROGRAMS]].to_numpy()
    primary_distances = pdist(primary[chosen] / primary_sd)
    recurrence_distances = pdist(recurrence / primary_sd)
    keys = pd.read_csv(SOURCE / 'GLASS_pair_key.tsv', sep='\t')
    patients = patients.merge(keys, on='pair', validate='one_to_one')
    assert patients.patient_id.nunique() == GROUP_SIZE
    output = HERE / 'data'
    output.mkdir(exist_ok=True)
    patients.to_csv(output / 'GLASS_matched_six.tsv', sep='\t', index=False)
    audit = {
        'eligible_pairs': len(data),
        'displayed_pairs': len(patients),
        'source_pairs': patients.pair.tolist(),
        'selection': 'Exact minimum diameter in primary-only six-program scores scaled by primary sample SD',
        'tie_break': 'Lexicographically smallest list of source pair indices',
        'primary_cohort_sample_sd': dict(zip(PROGRAMS, primary_sd)),
        'primary_pairwise_median_distance': float(np.median(primary_distances)),
        'recurrence_pairwise_median_distance': float(np.median(recurrence_distances)),
        'primary_diameter': float(primary_distances.max()),
        'recurrence_diameter': float(recurrence_distances.max()),
    }
    (output / 'GLASS_matched_six_audit.json').write_text(json.dumps(audit, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(audit, indent=2))
    print(patients[['case','pair','primary_PC1','primary_PC2','recurrence_PC1','recurrence_PC2']].to_string(index=False))


if __name__ == '__main__':
    main()
