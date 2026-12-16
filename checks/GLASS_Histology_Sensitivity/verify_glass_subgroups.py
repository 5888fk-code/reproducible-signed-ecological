"""Verify the frozen GLASS subgroup summaries against the aggregate null draws."""

from collections import defaultdict
from math import isclose
from pathlib import Path
import csv


ROOT = Path(__file__).resolve().parent


def read_table(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_draws(name, expected_columns):
    grouped = defaultdict(list)
    for row in read_table(name):
        assert set(row) == {"cohort", "replicate", *expected_columns}
        group = grouped[row["cohort"]]
        assert int(row["replicate"]) == len(group) + 1
        group.append(row)
    return grouped


def compare_probability(stored, tail_count, total):
    implied = (tail_count + 1) / (total + 1)
    assert isclose(float(stored), implied, rel_tol=1e-12, abs_tol=1e-14)


def main():
    selection = read_table("selection_flow.tsv")
    groups = {
        "GLASS": (115, 95),
        "GLASS_GBM_IV": (106, 89),
        "GLASS_grade_IV": (107, 90),
        "GSE339484": (10, 9),
    }
    assert sum(int(row["pair_count"]) for row in selection) == 115
    for column, expected in (("included_GBM_IV", 106), ("included_grade_IV", 107)):
        assert sum(int(row["pair_count"]) for row in selection if row[column] == "TRUE") == expected

    geometry = read_draws("geometry_null_draws.tsv", {"Q_null", "K_null"})
    assert set(geometry) == set(groups)
    for row in read_table("geometry_summary.tsv"):
        cohort = row["cohort"]
        draws = geometry[cohort]
        assert len(draws) == 10_000
        assert (int(row["n_patients"]), int(row["n_K_positive"])) == groups[cohort]
        q_low = sum(float(x["Q_null"]) <= float(row["Q_observed_median"]) for x in draws)
        k_high = sum(float(x["K_null"]) >= float(row["K_observed_median"]) for x in draws)
        assert q_low == int(row["Q_lower_tail_count"])
        assert k_high == int(row["K_upper_tail_count"])
        compare_probability(row["P_Q_lower"], q_low, len(draws))
        compare_probability(row["P_K_upper"], k_high, len(draws))

    direction = read_draws("direction_null_draws.tsv", {"R_null", "cosine_null"})
    assert set(direction) == set(groups) - {"GSE339484"}
    for row in read_table("direction_summary.tsv"):
        draws = direction[row["cohort"]]
        assert len(draws) == int(row["signflip_draws"]) == 100_000
        assert int(row["n_patients"]) == groups[row["cohort"]][0]
        r_high = sum(float(x["R_null"]) >= float(row["R"]) for x in draws)
        cosine_high = sum(
            float(x["cosine_null"]) >= float(row["cosine_to_frozen_discovery"]) for x in draws
        )
        compare_probability(row["R_P"], r_high, len(draws))
        compare_probability(row["cosine_P"], cosine_high, len(draws))
    print("PASS: subgroup counts, 40,000 label-permutation draws, 300,000 sign-flip draws and reported P values.")


if __name__ == "__main__":
    main()
