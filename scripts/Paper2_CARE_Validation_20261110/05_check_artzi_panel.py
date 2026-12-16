"""Audit the maximum Paper 2 score coverage of the published Artzi panel."""

import csv
import json
from pathlib import Path


def main():
    project = Path(__file__).resolve().parent
    cache = (project.parent.parent / "input_resources/panel_coverage"
             / "sources/ARTZI_ALL_CORE_GENES.json")
    deposit = json.loads(cache.read_text(encoding="utf-8"))
    core_panels = [frozenset(genes) for genes in deposit["gene_arrays"].values()]
    if len(core_panels) != 126 or len(set(core_panels)) != 1:
        raise ValueError("Review coverage by core before reporting a common panel")
    panel = core_panels[0]
    with (project / "inputs/frozen_d8_weights.tsv").open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        programs = reader.fieldnames[1:]
        weights = list(reader)
    measured = [row for row in weights if row["gene"] in panel]
    missing = [row["gene"] for row in weights if row["gene"] not in panel]
    with (project / "results/artzi_panel_coverage.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["program", "cores", "genes_on_panel", "frozen_genes", "matched_genes",
                         "nominal_L1_coverage", "passes_0.80", "unmeasured_symbols"])
        for program in programs:
            total = sum(abs(float(row[program])) for row in weights)
            covered = sum(abs(float(row[program])) for row in measured)
            coverage = covered / total
            writer.writerow([program, len(core_panels), len(panel), len(weights), len(measured),
                             coverage, coverage >= .80, ";".join(missing)])
            print(program, f"{coverage:.2%}")


if __name__ == "__main__":
    main()
