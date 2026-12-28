#!/usr/bin/env python3
"""Write tests/fixtures/call_golden.json: markers whose calls must not change by accident.

Usage (from the repository root):
    python3 scripts/make_call_golden_fixture.py

Each case is one simulated marker with its true genotypes, the read model it
is called with, and the call that ``madcats_call.call_marker`` made of
it when the fixture was written.  tests/test_call.py calls every case again
and compares.  The cases are the kinds of marker that the tables used during
development had few of: many alleles at high depth, diploids and tetraploids
in one table, octoploids, and samples whose reads fit no genotype.

Run this again only when the model is changed on purpose, and say in the
commit how the calls changed.  The simulated reads are stored, so the cases
do not depend on numpy's random numbers staying the same.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Sequence

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import madcats_call as call  # noqa: E402
from madcats_call import TableModel  # noqa: E402

OUTPUT = ROOT / "tests" / "fixtures" / "call_golden.json"


def simulated_marker(
    generator: np.random.Generator,
    ploidies: Sequence[int],
    allele_frequencies: Sequence[float],
    depth_range: Sequence[int],
    table: TableModel,
    log_bias: float = 0.0,
    outlier_samples: Sequence[int] = (),
) -> Dict[str, List]:
    """Draw genotypes at random-mating proportions and reads from the model's own distribution.

    A sample listed in ``outlier_samples`` gets reads split over the alleles
    at random, whatever its genotype.
    """
    allele_count = len(allele_frequencies)
    misread_share = table.background_rate * allele_count / (allele_count - 1)
    genotypes, depths = [], []
    for sample, ploidy in enumerate(ploidies):
        genotype = generator.multinomial(ploidy, allele_frequencies)
        expected = genotype / ploidy * (1.0 - misread_share) + misread_share / allele_count
        if log_bias:
            # Two alleles: the bias raises the first allele's share of the reads.
            bias = math.exp(-log_bias)
            first = expected[0] / (bias * (1.0 - expected[0]) + expected[0])
            expected = np.array([first, 1.0 - first])
        read_shares = generator.dirichlet(expected * table.overdispersion)
        if sample in outlier_samples:
            read_shares = generator.dirichlet(np.ones(allele_count))
        depth = int(generator.integers(depth_range[0], depth_range[1] + 1))
        genotypes.append(genotype.tolist())
        depths.append(generator.multinomial(depth, read_shares).tolist())
    return {"ploidies": list(ploidies), "true_genotypes": genotypes, "depths": depths}


def golden_case(name: str, about: str, table: TableModel, marker: Dict[str, List], outlier_samples=()) -> Dict:
    fit = call.call_marker(marker["depths"], marker["ploidies"], table)
    right = sum(
        called == true
        for sample, (called, true) in enumerate(zip(fit.genotypes.tolist(), marker["true_genotypes"]))
        if sample not in outlier_samples
    )
    return {
        "name": name,
        "about": about,
        "model": {
            "overdispersion": table.overdispersion,
            "background_rate": table.background_rate,
            "log_bias_sd": table.log_bias_sd,
        },
        **marker,
        "outlier_samples": list(outlier_samples),
        "genotypes_right": right,
        "call": {
            "genotypes": fit.genotypes.tolist(),
            "genotype_posteriors": [round(value, 6) for value in fit.genotype_posteriors.tolist()],
            "outlier_probabilities": [round(value, 6) for value in fit.outlier_probabilities.tolist()],
            "allele_frequencies": [round(value, 6) for value in fit.allele_frequencies],
            "inbreeding": round(fit.inbreeding, 4),
            "log_bias": round(fit.log_bias, 4),
        },
    }


def main() -> None:
    generator = np.random.default_rng(20261211)
    cases = []

    table = TableModel(60.0, 0.002)
    marker = simulated_marker(generator, [4] * 40, [0.35, 0.25, 0.15, 0.12, 0.08, 0.05], (800, 4000), table)
    cases.append(golden_case(
        "deep_multi_allele", "six microhaplotype alleles in tetraploids at 800 to 4,000 reads", table, marker))

    table = TableModel(50.0, 0.002, log_bias_sd=0.5)
    marker = simulated_marker(generator, [2] * 25 + [4] * 25, [0.6, 0.4], (15, 80), table, log_bias=0.5)
    cases.append(golden_case(
        "mixed_diploid_tetraploid", "25 diploids and 25 tetraploids at one biased two-allele marker", table, marker))

    table = TableModel(100.0, 0.001, log_bias_sd=0.3)
    marker = simulated_marker(generator, [8] * 50, [0.7, 0.3], (80, 300), table, log_bias=-0.3)
    cases.append(golden_case("octoploid_two_alleles", "octoploids at a biased two-allele marker", table, marker))

    table = TableModel(100.0, 0.001)
    marker = simulated_marker(generator, [8] * 40, [0.45, 0.3, 0.15, 0.1], (150, 500), table)
    cases.append(golden_case("octoploid_four_alleles", "octoploids at a marker with four alleles", table, marker))

    table = TableModel(60.0, 0.002)
    outlier_samples = (3, 11, 20, 27)
    marker = simulated_marker(
        generator, [2] * 30, [0.5, 0.3, 0.2], (40, 120), table, outlier_samples=outlier_samples)
    cases.append(golden_case(
        "outliers", "diploids at three alleles; four samples have reads split at random over the alleles",
        table, marker, outlier_samples))

    OUTPUT.write_text(json.dumps({"cases": cases}, indent=1) + "\n")
    for case in cases:
        counted = len(case["depths"]) - len(case["outlier_samples"])
        print(f"{case['name']}: {case['genotypes_right']} of {counted} genotypes right; "
              f"F {case['call']['inbreeding']}, log-bias {case['call']['log_bias']}")
        if case["outlier_samples"]:
            print("  outlier probabilities of the outlier samples:",
                  [case["call"]["outlier_probabilities"][sample] for sample in case["outlier_samples"]],
                  "; highest of the others:",
                  max(value for sample, value in enumerate(case["call"]["outlier_probabilities"])
                      if sample not in case["outlier_samples"]))
    print(f"Wrote {OUTPUT}")


if __name__ == "__main__":
    main()
