"""Tests of ``madcats call`` (madcats_call.py): the model, then the command.

The model is tested in three ways:

* against numbers computed by updog, which implements the same two-allele
  read model and two of the same priors.  They are stored in
  tests/fixtures/updog_reference.json (made by scripts/make_updog_fixture.R),
  so the tests run without R;
* against a listing of every genotype, for the sums that the model does
  without listing them;
* against stored calls of simulated markers, tests/fixtures/call_golden.json
  (made by scripts/make_call_golden_fixture.py), so that a call does not
  change by accident.
"""

import contextlib
import csv
import dataclasses
import io
import json
import math
import random
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

try:
    import numpy as np
except ModuleNotFoundError:
    raise unittest.SkipTest("call needs numpy (pip install 'madcats[call]')")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import madcats  # noqa: E402
import madcats_call as call  # noqa: E402
from madcats_call import NormalPrior, TableModel  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "madcats-demo"
FIXTURES = Path(__file__).resolve().parent / "fixtures"


def simulated_two_allele_markers(
    overdispersion, ploidy, markers, samples, genotypes="hwe", seed=11, bias=1.0, background_rate=0.0
):
    """Read counts ``[marker][sample][allele]`` drawn from the beta-binomial model.

    ``genotypes`` is ``hwe`` (random mating), ``inbred`` (every sample
    homozygous) or ``partly inbred`` (three samples in four homozygous, the
    rest as under random mating).  ``bias`` is the alternate allele's allelic bias and
    ``background_rate`` the share of reads that show the wrong allele.  The
    seed is fixed, so the counts are the same on every run.
    """
    generator = random.Random(seed)
    table = []
    for _ in range(markers):
        frequency = generator.uniform(0.15, 0.85)
        depths = []
        for _ in range(samples):
            if genotypes == "hwe" or (genotypes == "partly inbred" and generator.random() < 0.25):
                dosage = sum(generator.random() < frequency for _ in range(ploidy))
            else:
                dosage = ploidy if generator.random() < frequency else 0
            read_fraction = dosage / ploidy
            read_fraction = read_fraction / (bias * (1 - read_fraction) + read_fraction)
            read_fraction = read_fraction * (1 - background_rate) + (1 - read_fraction) * background_rate
            if 0 < read_fraction < 1:
                read_fraction = generator.betavariate(
                    read_fraction * overdispersion, (1 - read_fraction) * overdispersion
                )
            marker_depth = generator.randint(20, 120)
            alternate_depth = sum(generator.random() < read_fraction for _ in range(marker_depth))
            depths.append([marker_depth - alternate_depth, alternate_depth])
        table.append(depths)
    return table


def simulated_group_markers(groups, samples_per_group, markers, ploidy=4, depth=(8, 16), overdispersion=50, seed=5):
    """Read counts and true alternate dosages for samples from several groups.

    Returns ``[marker][sample][allele]`` counts and ``[marker][sample]``
    dosages; the samples of a group are next to each other.  At every marker
    each group has its own allele frequency, up to 0.35 away from the
    marker's base frequency, and its samples are drawn at random-mating
    proportions for it.  The seed is fixed, so the counts are the same on
    every run.
    """
    generator = random.Random(seed)
    table, truth = [], []
    for _ in range(markers):
        base = generator.uniform(0.2, 0.8)
        depths, dosages = [], []
        for _ in range(groups):
            frequency = min(0.98, max(0.02, base + generator.uniform(-0.35, 0.35)))
            for _ in range(samples_per_group):
                dosage = sum(generator.random() < frequency for _ in range(ploidy))
                read_fraction = dosage / ploidy
                if 0 < read_fraction < 1:
                    read_fraction = generator.betavariate(
                        read_fraction * overdispersion, (1 - read_fraction) * overdispersion
                    )
                marker_depth = generator.randint(*depth)
                alternate_depth = sum(generator.random() < read_fraction for _ in range(marker_depth))
                depths.append([marker_depth - alternate_depth, alternate_depth])
                dosages.append(dosage)
        table.append(depths)
        truth.append(dosages)
    return table, truth


# ---------------------------------------------------------------------------
# The model
# ---------------------------------------------------------------------------


def load_fixture(name):
    with open(FIXTURES / name) as handle:
        return json.load(handle)


def every_genotype(allele_count, ploidy):
    """Every way to give ``ploidy`` copies to ``allele_count`` alleles, as one dosage per allele."""
    if allele_count == 1:
        return [[ploidy]]
    return [
        [first, *rest] for first in range(ploidy + 1) for rest in every_genotype(allele_count - 1, ploidy - first)
    ]


def log_multinomial_coefficient(depths):
    return math.lgamma(sum(depths) + 1) - sum(math.lgamma(depth + 1) for depth in depths)


def prior_probabilities(allele_frequencies, inbreeding, ploidy):
    """The prior probability of every genotype, by listing them: ``{genotype: probability}``."""
    log_factors = call.log_prior_factors(allele_frequencies, inbreeding, ploidy)
    log_total = call.log_prior_total(log_factors, ploidy, inbreeding)
    return {
        tuple(genotype): math.exp(
            sum(log_factors[allele][dosage] for allele, dosage in enumerate(genotype)) - log_total
        )
        for genotype in every_genotype(len(allele_frequencies), ploidy)
    }


class ReadModelTests(unittest.TestCase):
    def test_two_allele_read_probabilities_are_updogs(self):
        for case in load_fixture("updog_reference.json")["read_model"]:
            depths = [case["reference_reads"], case["depth"] - case["reference_reads"]]
            table = TableModel(case["overdispersion"], case["sequencing_error"])
            # updog's bias h is the reference allele's exp(-log_bias) here.
            (block,) = call.read_blocks([depths], [case["ploidy"]], table, -math.log(case["bias"]))
            # The alternate allele has ploidy - d copies when the reference allele has d.
            log_probability = (
                block.log_read_factors[0, 0, :] + block.log_read_factors[0, 1, ::-1] + block.log_constants[0]
                + log_multinomial_coefficient(depths)
            )
            np.testing.assert_allclose(log_probability, case["log_probability_by_reference_dosage"], atol=1e-9)

    def test_probabilities_of_every_way_to_split_the_reads_add_up_to_one(self):
        ploidy, depth = 4, 6
        splits = every_genotype(3, depth)   # the same listing, of reads over three alleles
        (block,) = call.read_blocks(splits, [ploidy] * len(splits), TableModel(20.0, 0.01))
        coefficients = np.array([log_multinomial_coefficient(split) for split in splits])
        for genotype in every_genotype(3, ploidy):
            log_probability = block.log_constants + coefficients + sum(
                block.log_read_factors[:, allele, dosage] for allele, dosage in enumerate(genotype)
            )
            self.assertAlmostEqual(float(np.exp(log_probability).sum()), 1.0, places=9)

    def test_bias_changes_the_share_of_the_reads_after_the_misreads(self):
        depth, log_bias = 40, 0.7
        table = TableModel(30.0, 0.004)
        splits = [[reads, depth - reads] for reads in range(depth + 1)]
        reads = call.marker_reads(splits, [2] * len(splits), table)[0]
        unbiased, biased = call.block_at_bias(reads, table, 0.0), call.block_at_bias(reads, table, log_bias)
        coefficients = np.array([log_multinomial_coefficient(split) for split in splits])
        first_allele_reads = np.arange(depth + 1)

        def mean_share_of_first_allele(block, dosage):
            log_probability = (
                block.log_read_factors[:, 0, dosage] + block.log_read_factors[:, 1, 2 - dosage]
                + block.log_constants + coefficients
            )
            return float((np.exp(log_probability) * first_allele_reads).sum()) / depth

        # updog's form: misreads first, then a share s becomes s / (h (1 - s) + s), with h = exp(-log_bias)
        # for the first allele.  The few reads of the other allele in a homozygote move with the bias too.
        for dosage in range(3):
            share = dosage / 2 * (1 - 2 * table.background_rate) + table.background_rate
            self.assertAlmostEqual(mean_share_of_first_allele(unbiased, dosage), share, places=9)
            biased_share = share / (math.exp(-log_bias) * (1 - share) + share)
            self.assertAlmostEqual(mean_share_of_first_allele(biased, dosage), biased_share, places=9)


class GenotypePriorTests(unittest.TestCase):
    def test_without_inbreeding_it_is_hardy_weinberg(self):
        frequencies = [0.5, 0.3, 0.2]
        for genotype, probability in prior_probabilities(frequencies, 0.0, 4).items():
            multinomial = math.exp(log_multinomial_coefficient(genotype)) * math.prod(
                frequency**dosage for frequency, dosage in zip(frequencies, genotype)
            )
            self.assertAlmostEqual(probability, multinomial, places=12)

    def test_with_positive_inbreeding_it_is_updogs_beta_binomial(self):
        for case in load_fixture("updog_reference.json")["bb_prior"]:
            frequency, ploidy = case["reference_frequency"], case["ploidy"]
            prior = prior_probabilities([frequency, 1 - frequency], case["inbreeding"], ploidy)
            np.testing.assert_allclose(
                [prior[(dosage, ploidy - dosage)] for dosage in range(ploidy + 1)],
                case["probability_by_reference_dosage"], atol=1e-12,
            )

    def test_with_negative_inbreeding_it_draws_without_replacement(self):
        # F = -1/3 draws the copies without replacement from a pool of two genomes.
        tetraploid = prior_probabilities([0.5, 0.5], -1 / 3, 4)
        for dosage in range(5):   # 4 of each allele among 8 chromosomes
            hypergeometric = math.comb(4, dosage) * math.comb(4, 4 - dosage) / math.comb(8, 4)
            self.assertAlmostEqual(tetraploid[(dosage, 4 - dosage)], hypergeometric, places=12)
        diploid = prior_probabilities([0.5, 0.5], -1 / 3, 2)   # 2 of each among 4
        self.assertAlmostEqual(diploid[(1, 1)], 2 * 2 / math.comb(4, 2), places=12)
        # F = -1 leaves the genotype that is as heterozygous as the ploidy allows.
        self.assertGreater(prior_probabilities([0.5, 0.5], -1.0, 2)[(1, 1)], 0.99)
        self.assertGreater(prior_probabilities([0.5, 0.5], -1.0, 4)[(2, 2)], 0.99)

    def test_expected_share_of_an_allele_is_its_frequency(self):
        frequencies = [0.6, 0.3, 0.1]
        # Below 0 the urn can run out of a rare allele; PRIOR_FLOOR then keeps a trace of the dosages
        # beyond that, and the shares are off by that trace.
        for inbreeding, places in ((-0.1, 4), (0.0, 12), (0.2, 12), (0.9, 12)):
            for ploidy in (2, 4, 6):
                prior = prior_probabilities(frequencies, inbreeding, ploidy)
                self.assertAlmostEqual(sum(prior.values()), 1.0, places=12)
                for allele, frequency in enumerate(frequencies):
                    share = sum(probability * genotype[allele] for genotype, probability in prior.items()) / ploidy
                    self.assertAlmostEqual(share, frequency, places=places)


    def test_below_zero_the_expected_share_is_the_urns_and_not_the_frequency(self):
        # At ploidy 4 and F = -1 the urn holds four copies, so a frequency of 0.1 cannot be drawn twice.
        # PRIOR_FLOOR keeps those genotypes possible, and the expected share comes out at 0.18.
        prior = prior_probabilities([0.9, 0.1], -1.0, 4)
        self.assertAlmostEqual(sum(probability * genotype[1] for genotype, probability in prior.items()) / 4,
                               0.1819, places=4)

    def test_a_high_ploidy_does_not_round_the_prior_to_zero(self):
        log_factors = call.log_prior_factors([0.9995, 0.0005], -0.5, 48)
        self.assertTrue(all(math.isfinite(value) for row in log_factors for value in row))
        self.assertTrue(math.isfinite(call.log_prior_total(log_factors, 48, -0.5)))
        fit = call.call_marker([[100, 0]] * 10, [48] * 10, call.DEFAULT_MODEL)
        self.assertEqual(fit.genotypes[:, 0].tolist(), [48] * 10)


    def test_prior_total_agrees_with_the_sum_over_genotypes(self):
        # At F of 0 and above the total has a closed form; below 0 it is summed.  Both against the log-scale sum.
        generator = random.Random(2)
        for _ in range(300):
            ploidy, alleles = generator.choice([1, 2, 4, 6, 8, 12]), generator.choice([2, 3, 6, 40])
            frequencies = [generator.random() + 1e-4 for _ in range(alleles)]
            frequencies = [frequency / sum(frequencies) for frequency in frequencies]
            inbreeding = generator.uniform(-1.0, 0.98)
            log_factors = call.log_prior_factors(frequencies, inbreeding, ploidy)
            expected = call.sum_over_genotypes(np.array([log_factors])).log_totals[0]
            self.assertAlmostEqual(call.log_prior_total(log_factors, ploidy, inbreeding), expected, places=9)
            per_sample = call.log_sample_prior_totals(np.array([log_factors] * 2), inbreeding)
            np.testing.assert_allclose(per_sample, [expected] * 2, rtol=0, atol=1e-9)

    def test_many_alleles_at_a_high_ploidy_and_a_high_f(self):
        # 40 alleles at ploidy 8: each sample carries a different one.  The F search reaches 0.98.
        log_factors = call.log_prior_factors([1 / 40] * 40, 0.978, 8)
        self.assertAlmostEqual(call.log_prior_total(log_factors, 8, 0.978), 24.53977696, places=6)
        fit = call.call_marker(150 * np.eye(40, dtype=int), [8] * 40, call.DEFAULT_MODEL)
        self.assertEqual([int(genotype.argmax()) for genotype in fit.genotypes], list(range(40)))


class SumOverGenotypesTests(unittest.TestCase):
    def test_sum_is_the_one_found_by_listing_every_genotype(self):
        generator = np.random.default_rng(1)
        for allele_count, ploidy in ((2, 2), (2, 6), (3, 4), (5, 4), (4, 8)):
            log_factors = generator.normal(0.0, 3.0, size=(6, allele_count, ploidy + 1))
            found = call.sum_over_genotypes(log_factors, want_genotype=True)
            genotypes = every_genotype(allele_count, ploidy)
            for sample in range(len(log_factors)):
                products = np.exp([
                    sum(log_factors[sample, allele, dosage] for allele, dosage in enumerate(genotype))
                    for genotype in genotypes
                ])
                total = products.sum()
                self.assertAlmostEqual(found.log_totals[sample], math.log(total), places=9)
                best = int(np.argmax(products))
                self.assertEqual(found.genotypes[sample].tolist(), genotypes[best])
                self.assertAlmostEqual(found.genotype_shares[sample], products[best] / total, places=9)
                for allele in range(allele_count):
                    for dosage in range(ploidy + 1):
                        share = sum(
                            product for genotype, product in zip(genotypes, products) if genotype[allele] == dosage
                        ) / total
                        self.assertAlmostEqual(found.dosage_posteriors[sample, allele, dosage], share, places=9)

    def test_a_sample_with_thousands_of_reads_is_called(self):
        # On the plain scale the products of this sample would all be zero.
        depths = [[9000, 3100, 2900, 0, 0], [2000, 0, 0, 1900, 20], [50, 0, 0, 0, 0]]
        fit = call.call_marker(depths, [4, 4, 4], TableModel(50.0, 0.002))
        self.assertEqual(fit.genotypes.tolist(), [[2, 1, 1, 0, 0], [2, 0, 0, 2, 0], [4, 0, 0, 0, 0]])
        self.assertTrue(np.isfinite(fit.log_evidence))
        np.testing.assert_allclose(fit.dosage_posteriors.sum(axis=2), 1.0, atol=1e-9)


class MarkerCallTests(unittest.TestCase):
    def test_posteriors_are_updogs_at_its_read_model_and_hardy_weinberg_prior(self):
        markers = load_fixture("updog_reference.json")["hw_markers"]
        self.assertEqual(sum(marker["bias"] != 1 for marker in markers), 3)   # with and without a bias
        for marker in markers:
            with self.subTest(marker=marker["name"]):
                depths = [[reads, depth - reads] for reads, depth in zip(marker["reference_reads"], marker["depth"])]
                table = TableModel(marker["overdispersion"], marker["sequencing_error"])
                fit = call.call_marker_at_bias(
                    depths, [marker["ploidy"]] * len(depths), table, log_bias=-math.log(marker["bias"]),
                    fixed_inbreeding=0.0,
                )
                self.assertEqual(fit.genotypes[:, 0].tolist(), marker["reference_dosages"])
                # updog has no outlier class here and stops at another tolerance, so the match is not exact.
                np.testing.assert_allclose(fit.dosage_posteriors[:, 0, :], marker["posteriors"], atol=0.002)
                np.testing.assert_allclose(fit.genotype_posteriors, marker["max_posterior"], atol=0.002)
                self.assertAlmostEqual(fit.allele_frequencies[0], marker["reference_frequency"], delta=0.001)
                self.assertAlmostEqual(
                    1 - float(fit.genotype_posteriors.mean()), marker["proportion_misgenotyped"], delta=0.001
                )

    def test_sample_without_reads_has_no_genotype_and_does_not_count(self):
        depths = [[20, 0], [9, 11], [0, 0], [0, 24], [10, 12]]
        table = TableModel(50.0, 0.002)
        fit = call.call_marker(depths, [2] * 5, table)
        self.assertEqual(fit.genotypes.tolist(), [[2, 0], [1, 1], [-1, -1], [0, 2], [1, 1]])
        self.assertTrue(math.isnan(fit.genotype_posteriors[2]) and math.isnan(fit.outlier_probabilities[2]))
        self.assertEqual(fit.dosage_posteriors[2].sum(), 0.0)
        without = call.call_marker([sample for sample in depths if sum(sample)], [2] * 4, table)
        self.assertEqual(fit.allele_frequencies, without.allele_frequencies)
        self.assertIsNone(call.call_marker([[0, 0], [0, 0]], [2, 2], table))

    def test_samples_of_different_ploidy_are_called_together(self):
        depths = [[30, 0], [16, 15], [0, 28], [45, 15], [30, 30], [16, 44], [0, 60]]
        ploidies = [2, 2, 2, 4, 4, 4, 4]
        fit = call.call_marker(depths, ploidies, TableModel(50.0, 0.002))
        self.assertEqual(fit.genotypes[:, 1].tolist(), [0, 1, 2, 1, 2, 3, 4])
        self.assertEqual(fit.dosage_posteriors.shape, (7, 2, 5))
        # A diploid has no probability beyond two copies.
        self.assertEqual(float(fit.dosage_posteriors[:3, :, 3:].sum()), 0.0)
        np.testing.assert_allclose(fit.dosage_posteriors.sum(axis=2), 1.0, atol=1e-9)

    def test_inbreeding_follows_the_share_of_heterozygotes(self):
        table = TableModel(50.0, 0.002)
        every_sample_heterozygous = call.call_marker([[15, 15]] * 30, [2] * 30, table)
        no_sample_heterozygous = call.call_marker([[30, 0], [0, 30]] * 15, [2] * 30, table)
        self.assertLess(every_sample_heterozygous.inbreeding, -0.8)
        self.assertGreater(no_sample_heterozygous.inbreeding, 0.8)
        # The table's typical F holds a marker's F near it.
        held = dataclasses.replace(table, inbreeding_prior=NormalPrior(0.0, 0.05))
        self.assertGreater(call.call_marker([[15, 15]] * 30, [2] * 30, held).inbreeding, -0.3)

    def test_bias_is_fitted_only_where_the_table_shows_bias(self):
        (depths,) = simulated_two_allele_markers(60, 4, markers=1, samples=80, bias=0.5, seed=8)
        without = call.call_marker(depths, [4] * 80, TableModel(60.0, 0.001))
        fitted = call.call_marker(depths, [4] * 80, TableModel(60.0, 0.001, log_bias_sd=0.5))
        self.assertEqual(without.log_bias, 0.0)
        # The simulation's bias of 0.5 is the alternate allele's; the reference allele's is its reciprocal.
        self.assertAlmostEqual(math.exp(-fitted.log_bias), 2.0, delta=0.3)
        self.assertGreater(fitted.log_evidence, without.log_evidence + 10)

    def test_outlier_is_reported_and_still_given_a_genotype(self):
        # Three alleles in equal shares fit no diploid genotype.
        depths = [[40, 0, 0], [22, 19, 0], [0, 35, 0], [18, 0, 21], [0, 0, 44], [0, 17, 20]] * 3 + [[30, 31, 29]]
        fit = call.call_marker(depths, [2] * len(depths), TableModel(50.0, 0.002))
        self.assertGreater(fit.outlier_probabilities[-1], 0.99)
        self.assertLess(float(fit.outlier_probabilities[:-1].max()), 0.01)
        self.assertEqual(int(fit.genotypes[-1].sum()), 2)
        # Its posterior is given that it is not an outlier, so it is a probability like the others.
        np.testing.assert_allclose(fit.dosage_posteriors[-1].sum(axis=1), 1.0, atol=1e-9)
        # The outlier has no say in the allele frequencies.
        without = call.call_marker(depths[:-1], [2] * (len(depths) - 1), TableModel(50.0, 0.002))
        np.testing.assert_allclose(fit.allele_frequencies, without.allele_frequencies, atol=1e-3)


    def test_no_pass_makes_the_reads_less_probable(self):
        # Below F of 0 the expected share of copies is not the best frequency.  Taken as it is, it would move
        # this marker from 0.44 to 0.35 and make its reads 8 log units less probable.
        depths = [[100, 0]] * 5 + [[50, 50]] * 3 + [[0, 100]] * 2
        for start, must_rise in ((0.44, False), (0.15, True)):
            evidence = [
                call.call_marker_at_bias(depths, [2] * 10, call.DEFAULT_MODEL, fixed_inbreeding=-0.6,
                                         start=([1 - start, start], -0.6), max_passes=passes).log_evidence
                for passes in (0, 1, 2, 5, 100)
            ]
            self.assertEqual(evidence, sorted(evidence), start)
            if must_rise:   # from a poor start the fit has to move, not merely stay put
                self.assertGreater(evidence[-1], evidence[0] + 1)
        # With F fitted, on markers of a family and with three alleles, at every number of passes.
        generator = np.random.default_rng(4)
        for ploidy, alleles in ((2, 2), (4, 2), (4, 3), (6, 2)):
            for _ in range(3):
                parents = generator.multinomial(ploidy, [1 / alleles] * alleles, size=2)   # two parents
                children = [np.bincount(np.concatenate([generator.choice(np.repeat(np.arange(alleles), parent),
                                                                         ploidy // 2, replace=False)
                                                        for parent in parents]), minlength=alleles)
                            for _ in range(30)]   # each child draws half of each parent's copies
                depths = [generator.multinomial(int(generator.integers(5, 60)), child / ploidy) for child in children]
                scores = []
                for passes in (0, 1, 2, 4, 8, 100):
                    fit = call.call_marker_at_bias(depths, [ploidy] * 30, call.DEFAULT_MODEL, max_passes=passes)
                    scores.append(call.penalized_log_evidence(fit, call.DEFAULT_MODEL))
                self.assertTrue((np.diff(scores) > -1e-9).all(), msg=scores)   # never lower

    def test_the_bias_is_chosen_by_what_each_fit_maximizes(self):
        # The fit at each bias is pulled toward the table's typical F, so fits are compared with that pull.
        model = TableModel(100, 0.002, 0.6, NormalPrior(-0.33, 0.1))
        depths = [[100, 0]] * 9 + [[90, 10]] * 9 + [[60, 40]] * 12
        chosen = call.call_marker(depths, [6] * 30, model)
        at_no_bias = call.call_marker_at_bias(depths, [6] * 30, model)
        self.assertGreaterEqual(
            call.penalized_log_evidence(chosen, model), call.penalized_log_evidence(at_no_bias, model)
        )

    def test_a_haploid_marker_has_no_inbreeding_to_fit(self):
        depths = [[100, 0], [0, 100]] * 5
        self.assertEqual(call.call_marker(depths, [1] * 10, call.DEFAULT_MODEL).inbreeding, 0.0)
        pairs = call.Neighbors(np.arange(10), np.arange(10) ^ 1)
        self.assertEqual(call.call_marker_with_neighbors(depths, [1] * 10, call.DEFAULT_MODEL, pairs).inbreeding, 0.0)

    def test_frequencies_add_up_to_one_when_every_sample_is_an_outlier(self):
        depths = [[30] * 10 + [0]] * 5
        for ploidy in (1, 2, 4):
            fit = call.call_marker(depths, [ploidy] * 5, call.DEFAULT_MODEL)
            self.assertTrue((fit.outlier_probabilities > 0.99).all())
            self.assertAlmostEqual(sum(fit.allele_frequencies), 1.0, places=12)


class GoldenCallTests(unittest.TestCase):
    """Markers whose calls are stored in tests/fixtures/call_golden.json (scripts/make_call_golden_fixture.py).

    Every test looks at the markers fitted afresh, not at the stored calls.
    """

    @classmethod
    def setUpClass(cls):
        cls.cases = load_fixture("call_golden.json")["cases"]
        cls.fits = {
            case["name"]: call.call_marker(case["depths"], case["ploidies"], TableModel(**case["model"]))
            for case in cls.cases
        }

    def test_calls_are_the_stored_ones(self):
        self.assertEqual(
            [case["name"] for case in self.cases],
            ["deep_multi_allele", "mixed_diploid_tetraploid", "octoploid_two_alleles", "octoploid_four_alleles",
             "outliers"],
        )
        for case in self.cases:
            with self.subTest(case=case["name"]):
                fit = self.fits[case["name"]]
                stored = case["call"]
                self.assertEqual(fit.genotypes.tolist(), stored["genotypes"])
                np.testing.assert_allclose(fit.genotype_posteriors, stored["genotype_posteriors"], atol=1e-3)
                np.testing.assert_allclose(fit.outlier_probabilities, stored["outlier_probabilities"], atol=1e-3)
                np.testing.assert_allclose(fit.allele_frequencies, stored["allele_frequencies"], atol=1e-3)
                self.assertAlmostEqual(fit.inbreeding, stored["inbreeding"], delta=0.01)
                self.assertAlmostEqual(fit.log_bias, stored["log_bias"], delta=0.01)

    def test_calls_agree_with_the_simulated_genotypes(self):
        fewest_right = {
            "deep_multi_allele": 40, "mixed_diploid_tetraploid": 46, "octoploid_two_alleles": 39,
            "octoploid_four_alleles": 27, "outliers": 26,
        }
        for case in self.cases:
            genotypes = self.fits[case["name"]].genotypes.tolist()
            right = sum(
                called == true
                for sample, (called, true) in enumerate(zip(genotypes, case["true_genotypes"]))
                if sample not in case["outlier_samples"]
            )
            self.assertEqual(right, case["genotypes_right"], msg=case["name"])
            self.assertGreaterEqual(right, fewest_right[case["name"]], msg=case["name"])

    def test_samples_with_reads_split_at_random_are_reported_as_outliers_when_no_genotype_fits(self):
        (case,) = [case for case in self.cases if case["name"] == "outliers"]
        fit = self.fits["outliers"]
        probabilities = fit.outlier_probabilities.tolist()
        # Two of the four random splits happen to look like a heterozygote; the other two fit nothing.
        self.assertEqual([probabilities[sample] > 0.99 for sample in case["outlier_samples"]], [False, False, True, True])
        self.assertLess(
            max(value for sample, value in enumerate(probabilities) if sample not in case["outlier_samples"]), 0.01
        )
        self.assertTrue(all(sum(genotype) == 2 for genotype in fit.genotypes.tolist()))


class FirstPassTests(unittest.TestCase):
    def test_table_too_small_to_learn_from_gets_the_default_model(self):
        table = simulated_two_allele_markers(20, 2, markers=8, samples=12)   # 96 genotypes
        self.assertIs(call.learn_table_model(table, [2] * 12, workers=1), call.DEFAULT_MODEL)

    def test_two_samples_are_too_few_to_learn_from_however_many_markers(self):
        table = simulated_two_allele_markers(20, 4, markers=200, samples=2)   # 400 genotypes
        self.assertTrue(all(sum(reads) >= 2 for marker in table for reads in marker))
        self.assertIs(call.learn_table_model(table, [4] * 2, workers=1), call.DEFAULT_MODEL)
        three = simulated_two_allele_markers(20, 4, markers=100, samples=3)
        self.assertTrue(call.enough_to_learn(three, [4] * 3))
        # The typical F needs its samples above ploidy 1, and here there are two.
        self.assertFalse(call.enough_to_learn(three, [1, 4, 4], lowest_ploidy=2))
        self.assertFalse(call.enough_to_learn(three[:99], [4] * 3))   # 297 genotypes
        # Four samples, but only two have two reads or more at any marker.
        two_informative = [np.array([[10, 10], [15, 5], [0, 0], [1, 0]])] * 200
        self.assertFalse(call.enough_to_learn(two_informative, [4] * 4))

    def test_one_marker_less_changes_the_learning_sample_by_that_marker(self):
        # Taking every n-th marker would replace every marker after the one taken out.
        table = [np.array(marker) for marker in simulated_two_allele_markers(20, 2, markers=250, samples=4)]
        whole, _ = call.learning_sample(table, [2] * 4, None, 4)
        without, _ = call.learning_sample(table[:7] + table[8:], [2] * 4, None, 4)
        self.assertEqual(len(whole), 250)
        self.assertEqual([marker.tolist() for marker in without],
                         [marker.tolist() for index, marker in enumerate(whole) if index != 7])

    def test_table_of_inbred_samples_is_learned_without_a_bias(self):
        # No sample is heterozygous, so nothing shows a bias, and the few reads of the other allele
        # that homozygotes show must not be taken for heterozygotes with a strong bias.
        table = simulated_two_allele_markers(20, 2, markers=20, samples=40, genotypes="inbred", background_rate=0.005)
        scan = types.SimpleNamespace(learning_depths=[np.array(depths) for depths in table])
        learned_table = call.learn_table(scan, [2] * 40, 1, False, [f"s{number}" for number in range(40)])
        self.assertTrue(learned_table.inbreeding_learned)
        learned = learned_table.model
        self.assertEqual(learned.log_bias_sd, 0.0)
        self.assertEqual(learned.background_rate, 0.005)
        self.assertTrue(10 < learned.overdispersion < 40, msg=learned)   # simulated with 20
        self.assertGreater(learned.inbreeding_prior.center, 0.9)

    def test_bias_spread_is_the_one_under_which_the_markers_are_most_probable(self):
        grid = [-1.0, -0.5, 0.0, 0.5, 1.0]

        def log_evidence_peaked_at(log_bias):
            return [-((point - log_bias) ** 2) / (2 * 0.1**2) for point in grid]

        without_bias = call.bias_spread(grid, [log_evidence_peaked_at(0.0)] * 30)
        with_bias = call.bias_spread(grid, [log_evidence_peaked_at(-0.5), log_evidence_peaked_at(0.5)] * 15)
        self.assertEqual(without_bias.width, 0.0)
        self.assertAlmostEqual(with_bias.width, 0.5, delta=0.15)


    def test_typical_inbreeding_needs_both_alleles_called_in_the_samples_it_is_learned_from(self):
        # 149 diploids with 100 REF reads and one other sample, at three markers.  F is learned only where both
        # alleles are among the most probable genotypes of samples of ploidy 2 and more with two reads or more.
        # Otherwise ALT still gets a frequency above 0 (the half copy the fit keeps, one read, a haploid), and the
        # homozygotes then favor the highest F: each of these but the last two learned F = 0.96 with width 0.02.
        names = [f"s{number}" for number in range(150)]
        for reads, ploidy, learned_center in (([0, 0], 2, None), ([99, 1], 2, None), ([0, 1], 2, None),
                                              ([0, 100], 1, None), ([50, 50], 2, (-0.2, 0.2)), ([0, 100], 2, (0.9, 1))):
            marker = np.array([[100, 0]] * 150)
            marker[0] = reads
            ploidies = [ploidy] + [2] * 149
            scan = types.SimpleNamespace(learning_depths=[marker.copy() for _ in range(3)])
            learned = call.learn_table(scan, ploidies, 1, False, names)
            self.assertIsNot(learned.model, call.DEFAULT_MODEL)   # these markers still count for the read model
            if learned_center is None:
                self.assertIs(learned.model.inbreeding_prior, call.DEFAULT_MODEL.inbreeding_prior, msg=reads)
                self.assertFalse(learned.inbreeding_learned)
            else:
                self.assertTrue(learned.inbreeding_learned, msg=reads)
                self.assertTrue(learned_center[0] < learned.model.inbreeding_prior.center < learned_center[1],
                                msg=(reads, learned.model))

    def test_samples_with_one_read_do_not_count_toward_learning(self):
        # 300 samples with reads, none with two: a single read says nothing of the overdispersion or F.
        one_read = [np.array([[1, 0], [0, 1]] * 75)] * 2
        self.assertIs(call.learn_table_model(one_read, [2] * 150, workers=1), call.DEFAULT_MODEL)

    def test_what_is_learned_does_not_depend_on_the_order_of_the_columns(self):
        table = [np.array(marker) for marker in simulated_two_allele_markers(60, 2, markers=10, samples=50, seed=21)]
        names = [f"plant{number:02d}" for number in range(50)]
        order = list(range(50))
        random.Random(3).shuffle(order)
        learned = [
            call.learn_table_model([depths[columns] for depths in table], [2] * 50, samples=40, workers=1,
                                   sample_names=[names[column] for column in columns])
            for columns in (list(range(50)), order)
        ]
        self.assertIsNot(learned[0], call.DEFAULT_MODEL)
        self.assertEqual(learned[0], learned[1])


    def test_typical_inbreeding_needs_samples_above_ploidy_one(self):
        # Haploids learn the read model but say nothing of F.  One diploid with two reads is not enough either:
        # whether its reads are REF and ALT or both REF would push F to -1 or to +0.96.
        haploid = np.tile([[100, 0], [0, 100]], (75, 1))
        for diploid_reads in ([1, 1], [2, 0]):
            table = [np.vstack([haploid, [diploid_reads]]), np.vstack([haploid, [[0, 0]]]),
                     np.vstack([haploid, [[0, 0]]])]
            model = call.learn_table_model(table, [1] * 150 + [2], workers=1)
            self.assertIsNot(model, call.DEFAULT_MODEL)
            self.assertEqual(model.inbreeding_prior, call.DEFAULT_MODEL.inbreeding_prior)
        # The diploid left out of the 150 samples learned from, and one marker read only in it.
        names = [f"s{number}" for number in range(151)]
        left_out = call.order_of_names(names)[-1]
        ploidies = [1] * 151
        ploidies[left_out] = 2
        alternating = np.tile([[100, 0], [0, 100]], (76, 1))[:151]
        only_left_out = np.zeros_like(alternating)
        only_left_out[left_out] = [55, 45]
        scan = types.SimpleNamespace(learning_depths=[alternating, alternating, only_left_out])
        learned = call.learn_table(scan, ploidies, 1, False, names)
        self.assertEqual(learned.model.inbreeding_prior, call.DEFAULT_MODEL.inbreeding_prior)
        self.assertFalse(learned.inbreeding_learned)
        self.assertEqual(learned.markers_for_model, 2)   # the third has reads only in a sample left out
        fit = call.call_marker(alternating, ploidies, learned.model)   # the diploid's 100 REF reads
        self.assertGreater(fit.genotype_posteriors[left_out], 0.99)


class NeighborTests(unittest.TestCase):
    """Three groups of 20 tetraploids whose allele frequencies differ, read at 8 to 16 reads."""

    @classmethod
    def setUpClass(cls):
        table, cls.truth = simulated_group_markers(groups=3, samples_per_group=20, markers=120)
        cls.depths = [np.array(marker) for marker in table]
        cls.ploidies = [4] * 60
        cls.table = TableModel(50.0, 0.001)
        cls.found = call.find_neighbors(cls.depths, cls.ploidies, cls.table, workers=1)

    def test_neighbors_are_samples_of_the_same_group(self):
        owner_group, neighbor_group = self.found.owner // 20, self.found.neighbor // 20
        self.assertGreaterEqual(len(set(self.found.owner.tolist())), 55)
        self.assertGreater(float((owner_group == neighbor_group).mean()), 0.9)
        self.assertFalse(bool((self.found.owner == self.found.neighbor).any()))

    def test_genotypes_are_more_often_right_with_neighbors(self):
        right = {"table": 0, "neighbors": 0}
        for depths, truth in zip(self.depths, self.truth):
            first = call.call_marker(depths, self.ploidies, self.table)
            with_neighbors = call.call_marker_with_neighbors(depths, self.ploidies, self.table, self.found, first=first)
            right["table"] += int((first.genotypes[:, 1] == np.array(truth)).sum())
            right["neighbors"] += int((with_neighbors.genotypes[:, 1] == np.array(truth)).sum())
        self.assertGreater(right["neighbors"], right["table"] + 40)   # of 7,200 genotypes

    def test_table_with_too_few_samples_or_markers_has_no_neighbors(self):
        few_samples = [depths[:4] for depths in self.depths]
        self.assertEqual(len(call.find_neighbors(few_samples, [4] * 4, self.table, workers=1).owner), 0)
        self.assertEqual(len(call.find_neighbors(self.depths[:1], self.ploidies, self.table, workers=1).owner), 0)


    def test_neighbor_counts_are_judged_on_the_first_and_second_half_of_the_list(self):
        # Taking every other marker for a half would swap every marker after one that is taken out.
        judged = []
        count_log_likelihoods = call.count_log_likelihoods

        def recorded(markers, *arguments):
            judged.append([marker.depths.tolist() for marker in markers])
            return count_log_likelihoods(markers, *arguments)

        with mock.patch.object(call, "count_log_likelihoods", side_effect=recorded):
            call.find_neighbors(self.depths[:21], self.ploidies, self.table, workers=1)
        order = call.order_of_names([str(sample) for sample in range(60)])
        given = [marker[order].tolist() for marker in self.depths[:21]]
        self.assertEqual(judged, [given[10:], given[:10]])

    def test_neighbors_do_not_depend_on_the_order_of_the_columns(self):
        names = [f"plant{number:02d}" for number in range(60)]
        order = np.array(random.Random(5).sample(range(60), 60))
        found = call.find_neighbors(self.depths, self.ploidies, self.table, workers=1, sample_names=names)
        shuffled = call.find_neighbors(
            [depths[order] for depths in self.depths], [4] * 60, self.table, workers=1,
            sample_names=[names[column] for column in order],
        )
        pairs = sorted(zip(found.owner.tolist(), found.neighbor.tolist()))
        shuffled_pairs = sorted((int(order[owner]), int(order[neighbor]))
                                for owner, neighbor in zip(shuffled.owner, shuffled.neighbor))
        self.assertEqual(pairs, shuffled_pairs)


class FlagTests(unittest.TestCase):
    def test_candidate_ploidies_divide_the_highest_ploidy_and_suit_every_sample(self):
        self.assertEqual(call.candidate_ploidies([4, 4]), [2, 4])
        self.assertEqual(call.candidate_ploidies([6]), [2, 6])
        self.assertEqual(call.candidate_ploidies([8]), [2, 4, 8])
        self.assertEqual(call.candidate_ploidies([2, 4]), [4])
        self.assertEqual(call.candidate_ploidies([3]), [])

    def test_effective_ploidy_of_a_tetraploid_that_inherits_like_a_diploid(self):
        table = TableModel(60.0, 0.002)
        generator = random.Random(4)
        # Two copies of an allele are inherited together: dosages 0, 2 and 4 only.
        as_diploid = []
        for _ in range(60):
            alternate_share = generator.choice([0.0, 0.5, 0.5, 1.0])
            depth = generator.randint(40, 80)
            alternate = sum(generator.random() < min(max(alternate_share, 0.002), 0.998) for _ in range(depth))
            as_diploid.append([depth - alternate, alternate])
        found = call.effective_ploidy(as_diploid, [4] * 60, table)
        self.assertEqual((found.ploidy, sorted(found.log_evidence)), (2, [2, 4]))
        self.assertGreater(found.quality, 20)
        (as_tetraploid,) = simulated_two_allele_markers(60, 4, markers=1, samples=60, seed=2)
        self.assertEqual(call.effective_ploidy(as_tetraploid, [4] * 60, table).ploidy, 4)
        self.assertIsNone(call.effective_ploidy(as_tetraploid[:5], [3] * 5, table))


# ---------------------------------------------------------------------------
# The command
# ---------------------------------------------------------------------------

# A 30-base Ref tag and tags derived from it.  Positions below are 1-based.
REF_TAG = "ACGTACGTACGGATCCTTAGCATGCAAGTC"


def with_base(tag, position, base):
    return tag[: position - 1] + base + tag[position:]


ALT_TAG = with_base(REF_TAG, 12, "C")           # the designed target: 12 G>C
REF_TAG_SITE_20 = with_base(REF_TAG, 20, "T")   # Ref at the target, G>T at position 20
ALT_TAG_SITE_20 = with_base(ALT_TAG, 20, "T")
OTHER_TAG = with_base(REF_TAG, 12, "T")         # a third base at the target


def run_madcats(arguments):
    """Run a madcats command quietly; return what it printed to stderr."""
    captured = io.StringIO()
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(captured):
        madcats.main([str(argument) for argument in arguments])
    return captured.getvalue()


def read_vcf(path):
    """Parse a VCF into (header lines, sample names, records).

    Each record is a dict of the fixed columns plus ``samples``: one dict of
    FORMAT key to value per sample.
    """
    header, records, sample_names = [], [], []
    in_header = True   # a record's CHROM may begin with #, so the header ends at the #CHROM line
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if in_header and line.startswith("##"):
                header.append(line)
            elif in_header:
                sample_names = line.split("\t")[9:]
                in_header = False
            else:
                fields = line.split("\t")
                keys = fields[8].split(":")
                records.append(
                    {
                        "CHROM": fields[0], "POS": int(fields[1]), "ID": fields[2], "REF": fields[3],
                        "ALT": [] if fields[4] == "." else fields[4].split(","), "INFO": fields[7], "FORMAT": keys,
                        "samples": [dict(zip(keys, column.split(":"))) for column in fields[9:]],
                    }
                )
    return header, sample_names, records


class CommandTestCase(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.dir = Path(self.temporary.name)

    def tearDown(self):
        self.temporary.cleanup()

    def write_madc(self, rows, samples, name="madc.csv", leading_columns=()):
        """Write a short-layout MADC.  ``rows`` are (marker, category, sequence, counts)."""
        path = self.dir / name
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow([*leading_columns, "AlleleID", "CloneID", "AlleleSequence", *samples])
            for marker, category, sequence, counts in rows:
                writer.writerow([*["x" for _ in leading_columns], f"{marker}|{category}", marker, sequence, *counts])
        return path

    def call_madc(self, madc, *options):
        prefix = self.dir / "calls"
        self.stderr = run_madcats(["call", "--madc", madc, "--output-prefix", prefix, "--jobs", "1", *options])
        with open(str(prefix) + ".qc.json") as handle:
            self.qc = json.load(handle)
        return prefix

    def call_error(self, madc, *options):
        """The message of a ``call`` command that is expected to stop with an error."""
        arguments = ["call", "--madc", str(madc), "--output-prefix", str(self.dir / "calls"), *options]
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()) as stderr:
            madcats.main(arguments)
        return stderr.getvalue()

    def vcf(self, prefix, vcf_type):
        return read_vcf(str(prefix) + call.VCF_FILE_SUFFIX[vcf_type])

    def model_line(self, prefix):
        """The header line of the target VCF that describes the model in words."""
        return next(line for line in self.vcf(prefix, "target")[0] if line.startswith("##madcatsModel="))


class TargetVcfTests(CommandTestCase):
    def test_default_writes_only_the_target_vcf(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 15, 0]), ("M1", "Alt", ALT_TAG, [0, 16, 28])], ["s1", "s2", "s3"]
        )
        prefix = self.call_madc(madc)
        self.assertTrue(Path(str(prefix) + ".targets.vcf").is_file())
        self.assertFalse(Path(str(prefix) + ".all.vcf").exists())
        self.assertFalse(Path(str(prefix) + ".haplotypes.vcf").exists())
        header, samples, records = self.vcf(prefix, "target")
        self.assertEqual(samples, ["s1", "s2", "s3"])
        self.assertIn("##contig=<ID=M1,length=30>", header)
        self.assertTrue(any(line.startswith("##madcatsCoordinates=marker-local") for line in header))
        (record,) = records
        self.assertEqual((record["CHROM"], record["POS"], record["REF"], record["ALT"]), ("M1", 12, "G", ["C"]))
        self.assertEqual([sample["GT"] for sample in record["samples"]], ["0/0", "0/1", "1/1"])
        self.assertEqual(record["FORMAT"], ["GT", "AD", "DP", "XD", "GQ", "MPP", "OP", "DS", "GP", "PL"])

    def test_match_rows_count_for_their_allele_and_other_rows_are_excluded(self):
        madc = self.write_madc(
            [
                ("M1", "Ref", REF_TAG, [20, 10, 0]),
                ("M1", "Alt", ALT_TAG, [0, 10, 20]),
                ("M1", "RefMatch", REF_TAG_SITE_20, [5, 0, 0]),
                ("M1", "AltMatch", ALT_TAG_SITE_20, [0, 4, 6]),
                ("M1", "Other", OTHER_TAG, [3, 0, 7]),
            ],
            ["s1", "s2", "s3"],
        )
        prefix = self.call_madc(madc)
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual([sample["AD"] for sample in record["samples"]], ["25,0", "10,14", "0,26"])
        self.assertEqual([sample["DP"] for sample in record["samples"]], ["25", "24", "26"])
        self.assertEqual([sample["XD"] for sample in record["samples"]], ["3", "0", "7"])
        self.assertEqual(self.qc["vcfs"]["target"]["reads_excluded"], 10)
        self.assertEqual(self.qc["vcfs"]["target"]["records_with_many_excluded_reads"], 1)

    def test_excluded_read_share_filter(self):
        madc = self.write_madc(
            [
                ("M1", "Ref", REF_TAG, [20, 20]),
                ("M1", "Alt", ALT_TAG, [0, 20]),
                ("M1", "Other", OTHER_TAG, [30, 2]),
            ],
            ["s1", "s2"],
        )
        prefix = self.call_madc(madc, "--max-other-fraction", "0.5")
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual([sample["GT"] for sample in record["samples"]], ["./.", "0/1"])
        self.assertEqual(self.qc["vcfs"]["target"]["genotypes_missing_excluded_read_share"], 1)
        # The withheld sample keeps its dosage and its reads, so AF, AD and DP are as without the filter.
        self.assertNotEqual(record["samples"][0]["DS"], ".")
        filtered = self.info_values(record)
        unfiltered = self.info_values(self.vcf(self.call_madc(madc), "target")[2][0])
        self.assertEqual([filtered[key] for key in ("NS", "AC", "AN")], ["1", "1", "2"])
        self.assertEqual([unfiltered[key] for key in ("NS", "AC", "AN")], ["2", "1", "4"])
        self.assertEqual((filtered["AD"], filtered["DP"]), ("40,20", "60"))
        self.assertEqual([filtered[key] for key in ("AF", "AD", "DP")], [unfiltered[key] for key in ("AF", "AD", "DP")])

    def test_filtered_low_depth_and_no_reads_are_missing_but_keep_their_counts(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 4, 0, 12]), ("M1", "Alt", ALT_TAG, [0, 3, 0, 14])], ["s1", "s2", "s3", "s4"]
        )
        prefix = self.call_madc(madc, "--min-dp", "10")
        (record,) = self.vcf(prefix, "target")[2]
        low_depth, no_reads = record["samples"][1], record["samples"][2]
        self.assertEqual((low_depth["GT"], low_depth["AD"], low_depth["DP"]), ("./.", "4,3", "7"))
        # The posterior of a low-depth sample is still reported; only the call is withheld.
        self.assertEqual(len(low_depth["GP"].split(",")), 3)
        self.assertEqual(
            no_reads,
            {"GT": "./.", "AD": "0,0", "DP": "0", "XD": "0", "GQ": ".", "MPP": ".", "OP": ".", "DS": ".", "GP": ".",
             "PL": "."},
        )
        self.assertIn("NS=2", record["INFO"])
        self.assertEqual(self.qc["vcfs"]["target"]["genotypes_missing_low_depth"], 1)
        self.assertEqual(self.qc["vcfs"]["target"]["genotypes_missing_no_reads"], 1)

        prefix = self.call_madc(madc, "--min-dp", "0")
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual(record["samples"][1]["GT"], "0/1")

    def test_defaults_filter_no_sample_with_reads(self):
        # s2 has one read, so its genotype is far from certain.  s3 has two reads.
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 1, 1, 0, 12]), ("M1", "Alt", ALT_TAG, [0, 0, 1, 0, 14])],
            ["s1", "s2", "s3", "s4", "s5"],
        )
        prefix = self.call_madc(madc)
        header, _, (record,) = self.vcf(prefix, "target")
        self.assertTrue(any(line.startswith("##madcatsFilters=min_dp=1, min_gq=0,") for line in header))
        self.assertEqual([sample["GT"] == "./." for sample in record["samples"]], [False, False, False, True, False])
        self.assertLess(int(record["samples"][1]["GQ"]), 10)
        missing = {key: value for key, value in self.qc["vcfs"]["target"].items() if key.startswith("genotypes_missing_")}
        self.assertEqual({key for key, value in missing.items() if value}, {"genotypes_missing_no_reads"})

    def info_values(self, record):
        return dict(item.split("=") for item in record["INFO"].split(";") if "=" in item)

    def test_mpp_is_the_largest_genotype_probability_and_pmc_its_mean_shortfall(self):
        # s2 and s5 lie between two dosages, s3 has too few reads for --min-dp 10, s4 has none.
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 17, 4, 0, 10, 0]), ("M1", "Alt", ALT_TAG, [0, 3, 3, 0, 2, 26])],
            ["s1", "s2", "s3", "s4", "s5", "s6"],
        )
        prefix = self.call_madc(madc, "--min-dp", "10")
        header, _, (record,) = self.vcf(prefix, "target")
        self.assertTrue(any(line.startswith("##FORMAT=<ID=MPP,Number=1,Type=Float") for line in header))
        self.assertTrue(any(line.startswith("##INFO=<ID=PMC,Number=1,Type=Float") for line in header))
        with_reads = [sample for sample in record["samples"] if sample["DP"] != "0"]
        self.assertEqual(len(with_reads), 5)
        for sample in with_reads:
            self.assertEqual(sample["MPP"], max(sample["GP"].split(","), key=float))
        self.assertEqual(record["samples"][3]["MPP"], ".")
        # A sample whose genotype is withheld keeps its MPP, as it keeps GQ and GP.
        self.assertEqual(record["samples"][2]["GT"], "./.")
        self.assertLess(float(record["samples"][2]["MPP"]), 1.0)
        shortfalls = [1 - float(sample["MPP"]) for sample in with_reads]
        self.assertGreater(max(shortfalls), 0.02)
        pmc = self.info_values(record)["PMC"]
        self.assertAlmostEqual(float(pmc), sum(shortfalls) / len(shortfalls), delta=1e-4)
        # Plain decimals: BIGr's filterVCF reads the number with the pattern [0-9.]+.
        self.assertRegex(pmc, r"^[0-9]+(\.[0-9]+)?$")

    def test_af_is_the_sum_of_ds_divided_by_the_sum_of_ploidies_of_the_samples_with_reads(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 17, 4, 0, 10, 0]), ("M1", "Alt", ALT_TAG, [0, 3, 3, 0, 2, 26])],
            ["s1", "s2", "s3", "s4", "s5", "s6"],
        )
        ploidy_file = self.dir / "ploidy.tsv"
        ploidy_file.write_text("s1\t2\ns2\t4\ns3\t6\ns4\t6\ns5\t4\ns6\t2\n")
        runs = [(("--ploidy", str(ploidy)), [ploidy] * 6) for ploidy in (2, 4, 6)]
        runs.append((("--ploidy-file", ploidy_file), [2, 4, 6, 6, 4, 2]))
        for options, ploidies in runs:
            with self.subTest(ploidies=ploidies):
                (record,) = self.vcf(self.call_madc(madc, *options), "target")[2]
                with_reads = [
                    (float(sample["DS"]), ploidy)
                    for sample, ploidy in zip(record["samples"], ploidies) if sample["DP"] != "0"
                ]
                self.assertEqual(len(with_reads), 5)   # s4 has no reads, so it counts in neither sum
                expected = sum(dosage for dosage, _ in with_reads) / sum(ploidy for _, ploidy in with_reads)
                self.assertAlmostEqual(float(self.info_values(record)["AF"]), expected, delta=0.001)

    def test_ac_and_an_count_the_called_genotypes_and_af_ad_and_dp_do_not_depend_on_the_filters(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 17, 4, 0, 10, 0]), ("M1", "Alt", ALT_TAG, [0, 3, 3, 0, 2, 26])],
            ["s1", "s2", "s3", "s4", "s5", "s6"],
        )
        by_filter = {}
        for min_depth in ("1", "10", "100"):
            (record,) = self.vcf(self.call_madc(madc, "--min-dp", min_depth), "target")[2]
            info = by_filter[min_depth] = self.info_values(record)
            called = [sample["GT"].split("/") for sample in record["samples"] if "." not in sample["GT"]]
            self.assertEqual(int(info["NS"]), len(called))
            self.assertEqual(int(info["AC"]), sum(genotype.count("1") for genotype in called))
            self.assertEqual(int(info["AN"]), sum(map(len, called)))
            # The reads of every sample are counted, also of a sample whose genotype is withheld.
            self.assertEqual((info["AD"], info["DP"]), ("61,34", "95"))
        # s3 has 7 reads and s4 has none.  No sample has 100.
        self.assertEqual([by_filter[min_depth]["AN"] for min_depth in ("1", "10", "100")], ["10", "8", "0"])
        self.assertGreater(int(by_filter["1"]["AC"]), 0)
        self.assertEqual(by_filter["100"]["AC"], "0")
        self.assertGreater(float(by_filter["100"]["AF"]), 0.0)
        self.assertEqual(len({info["AF"] for info in by_filter.values()}), 1)

    def test_pmc_does_not_depend_on_the_genotype_filters(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 17, 4, 0, 10, 0]), ("M1", "Alt", ALT_TAG, [0, 3, 3, 0, 2, 26])],
            ["s1", "s2", "s3", "s4", "s5", "s6"],
        )
        (strict,) = self.vcf(self.call_madc(madc, "--min-dp", "25", "--min-gq", "40"), "target")[2]
        (relaxed,) = self.vcf(self.call_madc(madc, "--min-dp", "0", "--min-gq", "0"), "target")[2]
        self.assertLess(int(self.info_values(strict)["NS"]), int(self.info_values(relaxed)["NS"]))
        self.assertEqual(self.info_values(strict)["PMC"], self.info_values(relaxed)["PMC"])
        self.assertEqual(
            [sample["MPP"] for sample in strict["samples"]], [sample["MPP"] for sample in relaxed["samples"]]
        )

    def test_gq_is_mpp_on_the_phred_scale(self):
        self.assertEqual(call.phred(np.array([0.1, 0.02, 1.0, 0.0]), call.MAX_GENOTYPE_QUALITY).tolist(), [10, 17, 0, 99])
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 17, 4, 0, 10, 0]), ("M1", "Alt", ALT_TAG, [0, 3, 3, 0, 2, 26])],
            ["s1", "s2", "s3", "s4", "s5", "s6"],
        )
        (record,) = self.vcf(self.call_madc(madc), "target")[2]
        uncertain = [sample for sample in record["samples"] if sample["MPP"] not in (".", "1")]
        self.assertGreaterEqual(len(uncertain), 3)
        for sample in uncertain:
            # MPP is written with four decimals, so GQ can be a little off the value worked out from it.
            self.assertAlmostEqual(int(sample["GQ"]), -10 * math.log10(1 - float(sample["MPP"])), delta=1.5)
    def test_marker_without_reads_has_no_pmc(self):
        madc = self.write_madc(
            [
                ("M1", "Ref", REF_TAG, [0, 0, 0]), ("M1", "Alt", ALT_TAG, [0, 0, 0]),
                ("M2", "Ref", REF_TAG, [30, 15, 0]), ("M2", "Alt", ALT_TAG, [0, 16, 28]),
            ],
            ["s1", "s2", "s3"],
        )
        empty, with_reads = self.vcf(self.call_madc(madc), "target")[2]
        self.assertNotIn("PMC", self.info_values(empty))
        self.assertEqual([sample["MPP"] for sample in empty["samples"]], ["."] * 3)
        self.assertLess(float(self.info_values(with_reads)["PMC"]), 0.01)
        # A value too small for the four decimals is written as 0, not with an exponent.
        self.assertEqual(call._decimal(2.5e-7), "0")

    def test_low_genotype_quality_is_missing(self):
        # 16 of 20 reads are Ref: between a heterozygote and a Ref homozygote.
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [16, 30, 14, 0]), ("M1", "Alt", ALT_TAG, [4, 0, 15, 30])], ["s1", "s2", "s3", "s4"]
        )
        prefix = self.call_madc(madc, "--min-gq", "0")
        relaxed = self.vcf(prefix, "target")[2][0]["samples"][0]
        self.assertNotEqual(relaxed["GT"], "./.")
        prefix = self.call_madc(madc, "--min-gq", str(int(relaxed["GQ"]) + 1))
        strict = self.vcf(prefix, "target")[2][0]["samples"][0]
        self.assertEqual((strict["GT"], strict["GQ"]), ("./.", relaxed["GQ"]))
        self.assertEqual(self.qc["vcfs"]["target"]["genotypes_missing_low_confidence"], 1)

    def test_mixed_ploidy_from_a_ploidy_file(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [40, 30, 20, 61]), ("M1", "Alt", ALT_TAG, [0, 10, 40, 59])],
            ["dip", "tet", "hex", "tri"],
        )
        ploidy_file = self.dir / "ploidy.tsv"
        ploidy_file.write_text("sample\tploidy\ntet\t4\nhex\t6\ntri\t3\nnot_in_madc\t8\n")
        prefix = self.call_madc(madc, "--ploidy-file", ploidy_file, "--min-gq", "0")
        (record,) = self.vcf(prefix, "target")[2]
        genotypes = {name: sample for name, sample in zip(["dip", "tet", "hex", "tri"], record["samples"])}
        self.assertEqual(genotypes["dip"]["GT"], "0/0")
        self.assertEqual(genotypes["tet"]["GT"], "0/0/0/1")
        self.assertEqual(genotypes["hex"]["GT"], "0/0/1/1/1/1")
        self.assertEqual(len(genotypes["tri"]["GT"].split("/")), 3)
        # AC and AN count every allele copy of a called genotype, whatever its ploidy.
        info = self.info_values(record)
        self.assertEqual(info["AN"], "15")
        self.assertEqual(int(info["AC"]), 1 + 4 + genotypes["tri"]["GT"].split("/").count("1"))
        for name, ploidy in (("dip", 2), ("tet", 4), ("hex", 6), ("tri", 3)):
            self.assertEqual(len(genotypes[name]["GP"].split(",")), ploidy + 1)
            self.assertEqual(len(genotypes[name]["PL"].split(",")), ploidy + 1)
            self.assertAlmostEqual(sum(map(float, genotypes[name]["GP"].split(","))), 1.0, places=3)
        self.assertEqual(self.qc["samples"]["by_ploidy"], {"2": 1, "3": 1, "4": 1, "6": 1})
        self.assertEqual(self.qc["samples"]["ploidy_file_samples_not_in_madc"], 1)
        self.assertIn("not in the MADC", self.stderr)

    def test_pl_comes_from_the_likelihood_and_gp_from_the_posterior(self):
        # Every other sample is a Ref homozygote, so the prior favors Ref strongly.
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [40] * 11 + [10]), ("M1", "Alt", ALT_TAG, [0] * 11 + [2])],
            [f"s{number}" for number in range(12)],
        )
        sample = self.vcf(self.call_madc(madc, "--min-gq", "0"), "target")[2][0]["samples"][-1]
        # 10 Ref reads and 2 Alt reads are most likely from a heterozygote ...
        self.assertEqual(sample["PL"].split(",")[1], "0")
        # ... but with so rare an Alt allele a Ref homozygote with two stray reads is more probable.
        probabilities = [float(value) for value in sample["GP"].split(",")]
        self.assertGreater(probabilities[0], probabilities[1])
        self.assertEqual(sample["GT"], "0/0")
    def test_target_is_not_guessed_when_the_design_is_ambiguous(self):
        two_differences = with_base(ALT_TAG, 25, "G")
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 15]), ("M1", "Alt", two_differences, [0, 16])], ["s1", "s2"]
        )
        prefix = self.call_madc(madc, "--vcf", "target", "haplotype")
        self.assertEqual(self.vcf(prefix, "target")[2], [])
        self.assertEqual(self.qc["vcfs"]["target"]["targets_skipped_ambiguous_design"], 1)
        self.assertIn("no target record", self.stderr)
        # The haplotype record does not depend on knowing the target.
        self.assertEqual(len(self.vcf(prefix, "haplotype")[2]), 1)

        tags = self.dir / "tags.csv"
        with open(tags, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(
                ["MarkerName", "LeftPrimerSequence", "RefSequence", "AltSequence", "VariantPositionInTagSequence"]
            )
            writer.writerow(["M1", REF_TAG[:8], REF_TAG, two_differences, 25])
        prefix = self.call_madc(madc, "--reference-tags", tags)
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual((record["POS"], record["REF"], record["ALT"]), (25, "C", ["G"]))

    def test_marker_without_an_alt_row_has_no_target_record(self):
        madc = self.write_madc([("M1", "Ref", REF_TAG, [30, 15])], ["s1", "s2"])
        prefix = self.call_madc(madc)
        self.assertEqual(self.vcf(prefix, "target")[2], [])
        self.assertEqual(self.qc["vcfs"]["target"]["targets_skipped_no_alt_row"], 1)

    def test_designed_deletion_is_written_as_an_indel(self):
        # Alt deletes bases 13-14 (AT); the fixed window pulls two further bases in at the end.
        deletion_alt = REF_TAG[:12] + REF_TAG[14:] + "TT"
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 15, 0]), ("M1", "Alt", deletion_alt, [0, 16, 28])], ["s1", "s2", "s3"]
        )
        prefix = self.call_madc(madc)
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual(len(record["REF"]) - len(record["ALT"][0]), 2)
        self.assertEqual(record["REF"], REF_TAG[record["POS"] - 1 : record["POS"] + 2])
        self.assertEqual([sample["GT"] for sample in record["samples"]], ["0/0", "0/1", "1/1"])

    def test_hapapp_layout_and_fixed_allele_ids(self):
        path = self.dir / "hapapp.csv"
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["Code_version", "AlleleID", "CloneID", "AlleleSequence", "s1", "s2"])
            writer.writerow(["v1", "M1|Ref_0001", "M1", REF_TAG, "30.0", "14.0"])
            writer.writerow(["v1", "M1|Alt_0002", "M1", ALT_TAG, "0.0", "15.0"])
            writer.writerow(["v1", "M1|RefMatch_0001", "M1", REF_TAG_SITE_20, "6.0", "0.0"])
        prefix = self.call_madc(path)
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual([sample["AD"] for sample in record["samples"]], ["36,0", "14,15"])

    def test_read_total_column_is_not_a_sample(self):
        path = self.dir / "processed.csv"
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["AlleleID", "CloneID", "AlleleSequence", "readCountSum", "s1", "s2"])
            writer.writerow(["M1|Ref_0001", "M1", REF_TAG, 44, 30, 14])
            writer.writerow(["M1|Alt_0002", "M1", ALT_TAG, 15, 0, 15])
        prefix = self.call_madc(path)
        _, samples, (record,) = self.vcf(prefix, "target")
        self.assertEqual(samples, ["s1", "s2"])
        self.assertEqual([sample["AD"] for sample in record["samples"]], ["30,0", "14,15"])

    def test_negative_counts_clear_the_sample_at_that_marker(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [-100, 15, 40]), ("M1", "Alt", ALT_TAG, [20, 16, 0])], ["s1", "s2", "s3"]
        )
        prefix = self.call_madc(madc)
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual((record["samples"][0]["GT"], record["samples"][0]["DP"]), ("./.", "0"))
        self.assertEqual(self.qc["markers"]["sample_cells_cleared_for_negative_counts"], 1)
        self.assertEqual(self.qc["count_overflow"]["negative_cells"], 1)



class AllVcfTests(CommandTestCase):
    def rows(self):
        return [
            ("M1", "Ref", REF_TAG, [30, 12, 0, 20]),
            ("M1", "Alt", ALT_TAG, [0, 0, 14, 0]),
            ("M1", "RefMatch", REF_TAG_SITE_20, [0, 13, 0, 0]),
            ("M1", "AltMatch", ALT_TAG_SITE_20, [0, 0, 15, 0]),
        ]

    def test_target_and_off_target_substitution(self):
        prefix = self.call_madc(self.write_madc(self.rows(), ["s1", "s2", "s3", "s4"]), "--vcf", "all", "target")
        records = self.vcf(prefix, "all")[2]
        self.assertEqual([(record["POS"], record["ID"]) for record in records], [(12, "M1"), (20, "M1_20")])
        target, site = records
        self.assertIn("TARGET", target["INFO"].split(";"))
        self.assertNotIn("TARGET", site["INFO"].split(";"))
        self.assertEqual((site["REF"], site["ALT"]), ("G", ["T"]))
        # Reads are grouped by the base at position 20, whatever the row's base at the target.
        self.assertEqual([sample["AD"] for sample in site["samples"]], ["30,0", "12,13", "14,15", "20,0"])
        self.assertEqual([sample["GT"] for sample in site["samples"]], ["0/0", "0/1", "0/1", "0/0"])
        self.assertEqual(site["FORMAT"], ["GT", "AD", "DP", "XD", "GQ", "MPP", "OP", "DS", "GP", "PL"])
        # The target record is the same line in both files.
        self.assertEqual(self.vcf(prefix, "target")[2], [target])

    def test_markers_of_two_tag_lengths_are_called_as_in_tables_of_one_length(self):
        # A mixed-length panel gives one MADC with markers of different tag lengths.
        short_rows = [
            ("M2", "Ref", REF_TAG[:24], [25, 11, 0, 18]),
            ("M2", "Alt", ALT_TAG[:24], [0, 0, 16, 0]),
            ("M2", "RefMatch", REF_TAG_SITE_20[:24], [0, 12, 0, 0]),
            ("M2", "AltMatch", ALT_TAG_SITE_20[:24], [0, 0, 13, 0]),
        ]
        samples = ["s1", "s2", "s3", "s4"]
        types = ("target", "all", "haplotype")
        prefix = self.call_madc(self.write_madc(self.rows() + short_rows, samples), "--vcf", *types)
        mixed = {vcf_type: self.vcf(prefix, vcf_type) for vcf_type in types}
        # Each marker's contig has the length of its own Ref tag, and no row is left unread for its length.
        for header, _, _ in mixed.values():
            self.assertIn("##contig=<ID=M1,length=30>", header)
            self.assertIn("##contig=<ID=M2,length=24>", header)
        self.assertEqual(self.qc["markers"]["rows_with_reads_not_read_for_their_length"], 0)
        self.assertEqual(
            [(record["CHROM"], record["POS"]) for record in mixed["all"][2]],
            [("M1", 12), ("M1", 20), ("M2", 12), ("M2", 20)],
        )
        self.assertEqual([len(record["REF"]) for record in mixed["haplotype"][2]], [30, 24])
        # A marker's records are the same as in a table that holds this marker alone.
        for marker, rows in (("M1", self.rows()), ("M2", short_rows)):
            alone = self.call_madc(self.write_madc(rows, samples, name=f"{marker}.csv"), "--vcf", *types)
            for vcf_type in types:
                with self.subTest(marker=marker, vcf_type=vcf_type):
                    of_marker = [record for record in mixed[vcf_type][2] if record["CHROM"] == marker]
                    self.assertEqual(of_marker, self.vcf(alone, vcf_type)[2])

    def test_third_base_at_a_site_gives_a_multiallelic_record(self):
        rows = self.rows() + [("M1", "RefMatch", with_base(REF_TAG, 20, "A"), [0, 0, 0, 22])]
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all")
        site = self.vcf(prefix, "all")[2][1]
        # Alternate bases are ordered by read count: T has 28 reads, A has 22.
        self.assertEqual((site["REF"], site["ALT"]), ("G", ["T", "A"]))
        # GP and PL list every genotype, which is practical for two alleles only.
        self.assertEqual(site["FORMAT"], ["GT", "AD", "DP", "XD", "GQ", "MPP", "OP", "DS"])
        self.assertIn("PMC=", site["INFO"])
        self.assertEqual(site["samples"][3]["AD"], "20,0,22")
        self.assertEqual(site["samples"][3]["GT"], "0/2")
        self.assertEqual(site["samples"][3]["DS"], "0,1")
    def test_row_that_deletes_a_site_is_excluded_there(self):
        # A RefMatch row that deletes bases 19-21, which removes position 20.
        deletion = REF_TAG[:18] + REF_TAG[21:] + "TTT"
        rows = self.rows() + [("M1", "RefMatch", deletion, [0, 0, 0, 18])]
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all")
        records = self.vcf(prefix, "all")[2]
        # The deletion itself is not a record: only substitutions are, besides the target.
        self.assertEqual([record["POS"] for record in records], [12, 20])
        target, site = records
        self.assertEqual((target["samples"][3]["AD"], target["samples"][3]["XD"]), ("38,0", "0"))
        self.assertEqual((site["samples"][3]["AD"], site["samples"][3]["XD"]), ("20,0", "18"))

    def test_base_substitution_at_the_target_is_not_a_second_record(self):
        rows = self.rows() + [("M1", "Other", OTHER_TAG, [0, 0, 0, 9])]
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all")
        records = self.vcf(prefix, "all")[2]
        self.assertEqual([record["POS"] for record in records], [12, 20])
        self.assertEqual(records[0]["samples"][3]["XD"], "9")


class TablesWithoutPrimersTests(CommandTestCase):
    """A MADC from ``generate --remove-primers on``: shorter rows, of different lengths."""

    LEFT, END = 8, 26   # the Ref row is REF_TAG[8:26]: no left primer, no right-primer bases

    def trimmed(self, rows):
        return [(marker, category, sequence[self.LEFT : self.END], counts) for marker, category, sequence, counts in rows]

    def rows(self):
        return [
            ("M1", "Ref", REF_TAG, [30, 12, 0, 20]),
            ("M1", "Alt", ALT_TAG, [0, 0, 14, 0]),
            ("M1", "RefMatch", REF_TAG_SITE_20, [0, 13, 0, 0]),
            ("M1", "AltMatch", ALT_TAG_SITE_20, [0, 0, 15, 0]),
        ]

    def records(self, rows, *options):
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all", *options)
        header, _, records = self.vcf(prefix, "all")
        return header, [
            (record["POS"], record["REF"], record["ALT"], [(sample["GT"], sample["AD"]) for sample in record["samples"]])
            for record in records
        ]

    def test_positions_count_from_the_first_base_after_the_left_primer(self):
        _, full = self.records(self.rows())
        header, trimmed = self.records(self.trimmed(self.rows()))
        self.assertEqual([record[0] for record in full], [12, 20])
        self.assertEqual(trimmed, [(position - self.LEFT, *rest) for position, *rest in full])
        self.assertIn("##contig=<ID=M1,length=18>", header)

    def test_reference_tags_are_read_in_the_frame_of_the_rows(self):
        two_differences = with_base(ALT_TAG, 25, "G")
        rows = [("M1", "Ref", REF_TAG, [30, 15, 0, 9]), ("M1", "Alt", two_differences, [0, 16, 22, 0])]
        tags = self.dir / "tags.csv"
        with open(tags, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(
                ["MarkerName", "LeftPrimerSequence", "RefSequence", "AltSequence", "VariantPositionInTagSequence"]
            )
            writer.writerow(["M1", REF_TAG[: self.LEFT], REF_TAG, two_differences, 25])
        _, full = self.records(rows, "--reference-tags", tags)
        _, trimmed = self.records(self.trimmed(rows), "--reference-tags", tags)
        self.assertEqual([record[:3] for record in full], [(12, "G", ["C"]), (25, "C", ["G"])])
        self.assertEqual(trimmed, [(position - self.LEFT, *rest) for position, *rest in full])
        # Without the reference tags the two differences leave the target unknown, trimmed or not.
        self.call_madc(self.write_madc(self.trimmed(rows), ["s1", "s2", "s3", "s4"]))
        self.assertEqual(self.qc["vcfs"]["target"]["targets_skipped_ambiguous_design"], 1)

    def test_design_is_used_as_it_is_for_a_table_with_primers(self):
        design = madcats.Locus(0, "M1", REF_TAG[:8], "", "G", "C", 11, REF_TAG, ALT_TAG)
        row = lambda category, sequence: call.MadcRow(f"M1|{category}", category, sequence, (1,))
        full = [row("Ref", REF_TAG), row("Alt", ALT_TAG)]
        self.assertEqual(call.design_as_written(design, full), (REF_TAG, ALT_TAG, 12))
        trimmed = [row("Ref", REF_TAG[8:26]), row("Alt", ALT_TAG[8:26])]
        self.assertEqual(call.design_as_written(design, trimmed), (REF_TAG[8:26], ALT_TAG[8:26], 4))
        # A Ref row that is not the tag without its left primer is no trimmed table.
        other = [row("Ref", REF_TAG[9:26]), row("Alt", ALT_TAG[9:26])]
        self.assertEqual(call.design_as_written(design, other), (REF_TAG, ALT_TAG, 12))

    def annotated(self, rows, variants):
        """Write the rows in generate's full layout, with a Variants column."""
        header = [madcats.ANNOTATION_COLUMNS.get(column, column) for column in madcats.MADC_METADATA_COLUMNS]
        path = self.dir / "annotated.csv"
        with open(path, "w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(header + ["s1", "s2", "s3", "s4"])
            for marker, category, sequence, counts in rows:
                cells = dict.fromkeys(header, ".")
                cells.update(AlleleID=f"{marker}|{category}", CloneID=marker, AlleleSequence=sequence,
                             Variants=variants.get(sequence, "."))
                writer.writerow([cells[column] for column in header] + counts)
        return path

    def indel_rows(self):
        """Trimmed position 12 is the off-target site (G>T).  One row deletes trimmed bases 6-7, before
        the site; the other inserts two bases after it."""
        with_site = REF_TAG_SITE_20[self.LEFT : self.END]
        deletion = with_site[:5] + with_site[7:]
        insertion = with_site[:14] + "AA" + with_site[14:]
        rows = self.trimmed(self.rows()) + [
            ("M1", "RefMatch", deletion, [0, 0, 0, 18]),
            ("M1", "RefMatch", insertion, [7, 0, 0, 0]),
        ]
        variants = {with_site: "12:G>T", ALT_TAG_SITE_20[self.LEFT : self.END]: "4:G>C;12:G>T",
                    ALT_TAG[self.LEFT : self.END]: "4:G>C", deletion: "5:ATC>A;12:G>T", insertion: "12:G>T;14:A>AAA"}
        return rows, variants

    def test_row_of_another_length_is_read_through_the_indel_its_variants_state(self):
        rows, variants = self.indel_rows()
        prefix = self.call_madc(self.annotated(rows, variants), "--vcf", "all")
        records = self.vcf(prefix, "all")[2]
        self.assertEqual([record["POS"] for record in records], [4, 12])
        site = records[1]
        self.assertEqual([sample["AD"] for sample in site["samples"]], ["30,7", "12,13", "14,15", "20,18"])
        self.assertEqual([sample["XD"] for sample in site["samples"]], ["0", "0", "0", "0"])
        self.assertEqual(self.qc["markers"]["rows_with_reads_not_read_for_their_length"], 0)
        self.assertNotIn("were not read", self.stderr)

    def test_designed_indel_on_the_first_base_is_a_target_record(self):
        # Without the left primer no base precedes an insertion or deletion on the first base, and
        # Variants writes it without one (1:.>GG, 1:AC>.).  VCF then takes the base after it.
        ref = REF_TAG[self.LEFT : self.END]
        for alt, variants, record in (
            ("GG" + ref, "1:.>GG", (1, ref[0], ["GG" + ref[0]])),
            (ref[2:], f"1:{ref[:2]}>.", (1, ref[:3], [ref[2]])),
        ):
            rows = [("M1", "Ref", ref, [30, 12, 0, 20]), ("M1", "Alt", alt, [0, 11, 14, 0])]
            self.assertEqual(madcats.format_variants(madcats._describe(ref, alt, 10, True, whole=True)), variants)
            # The design is read from the Alt row's Variants, or from the two rows where the table has none.
            for madc in (self.annotated(rows, {alt: variants}), self.write_madc(rows, ["s1", "s2", "s3", "s4"])):
                prefix = self.call_madc(madc, "--vcf", "target")
                records = self.vcf(prefix, "target")[2]
                self.assertEqual([(found["POS"], found["REF"], found["ALT"]) for found in records], [record])
                self.assertEqual([sample["AD"] for sample in records[0]["samples"]], ["30,0", "12,11", "0,14", "20,0"])
                self.assertNotIn("targets_skipped_ambiguous_design", self.qc["vcfs"]["target"])

    def test_without_a_variants_column_a_row_of_another_length_is_read_only_if_its_end_does_not_matter(self):
        # An indel well inside the row reads the same whether or not the row ends at its primer, so
        # it is read as with the column.
        rows, _ = self.indel_rows()
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all")
        site = self.vcf(prefix, "all")[2][1]
        self.assertEqual([sample["AD"] for sample in site["samples"]], ["30,7", "12,13", "14,15", "20,18"])
        self.assertEqual(self.qc["markers"]["rows_with_reads_not_read_for_their_length"], 0)
        # Two bases deleted with two bases after them: a deletion if the row ends at its primer, two
        # substitutions and two unseen bases if it does not.  The sequences cannot say, so the row is
        # not read, its reads go to XD, and call says so.
        with_site = REF_TAG_SITE_20[self.LEFT : self.END]
        at_the_end = with_site[:14] + with_site[16:]
        rows = self.trimmed(self.rows()) + [("M1", "RefMatch", at_the_end, [0, 0, 0, 18])]
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all")
        records = self.vcf(prefix, "all")[2]
        self.assertEqual([record["POS"] for record in records], [4, 12])
        self.assertEqual((records[1]["samples"][3]["AD"], records[1]["samples"][3]["XD"]), ("20,0", "18"))
        self.assertEqual(self.qc["markers"]["rows_with_reads_not_read_for_their_length"], 1)
        self.assertIn("1 rows with reads differ in length", self.stderr)
        self.assertIn("no Variants column", self.stderr)

    def test_events_are_taken_from_the_variants_column(self):
        # A row that deletes trimmed bases 15-16, with two bases after them: without the primer
        # that followed, the sequences alone read as well as two substitutions.  generate knew, and
        # wrote the deletion in the row's Variants.
        with_site = REF_TAG_SITE_20[self.LEFT : self.END]
        deletion = with_site[:14] + with_site[16:]
        variants = {with_site: "12:G>T", ALT_TAG_SITE_20[self.LEFT : self.END]: "4:G>C;12:G>T",
                    ALT_TAG[self.LEFT : self.END]: "4:G>C", deletion: "12:G>T;14:ATG>A"}
        rows = self.trimmed(self.rows()) + [("M1", "RefMatch", deletion, [0, 0, 0, 18])]
        prefix = self.call_madc(self.annotated(rows, variants), "--vcf", "all")
        records = self.vcf(prefix, "all")[2]
        self.assertEqual([record["POS"] for record in records], [4, 12])
        self.assertEqual((records[1]["samples"][3]["AD"], records[1]["samples"][3]["XD"]), ("20,18", "0"))
        # The same reading, derived or taken from the cell, for a row of the Ref length.
        locus = madcats.Locus(0, "M1", "", "", "G", "C", 3, REF_TAG[self.LEFT : self.END], ALT_TAG[self.LEFT : self.END])
        row = call.MadcRow("M1|RefMatch", "RefMatch", with_site, (1,), "12:G>T")
        for use_variants in (True, False):
            reading = call.read_row(locus, row, 10, use_variants)
            self.assertEqual((reading.comparable, reading.substitutions, reading.positions_not_shown), (True, {12: "T"}, set()))

    def test_designed_indel_whose_tags_differ_in_length_needs_its_stated_events(self):
        ref_tag = REF_TAG[self.LEFT : self.END]
        alt_tag = ref_tag[:15] + ref_tag[17:]            # two bases deleted, one base before the end
        self.assertEqual(call.resolve_target(ref_tag, alt_tag, None, 10), (None, "tags_differ_in_length"))
        stated = madcats.parse_variants("15:TGC>T", ref_tag, alt_tag)
        self.assertEqual(call.resolve_target(ref_tag, alt_tag, None, 10, stated), (call.TargetVariant(15, "TGC", "T"), None))
        # A deletion well inside the tags is the same wherever they end, and needs no stated events.
        inside = ref_tag[:6] + ref_tag[8:]
        self.assertEqual(call.resolve_target(ref_tag, inside, None, 10), (call.TargetVariant(6, "TCC", "T"), None))
        # Tags of one length are read from their sequences, as always.
        self.assertEqual(call.resolve_target(ref_tag, ALT_TAG[self.LEFT : self.END], None, 10)[0], call.TargetVariant(4, "G", "C"))

    def test_row_too_different_in_length_shows_no_position(self):
        # Five bases shorter than the Ref row with a gap limit of four: no reading through an indel
        # exists, so the row's reads are left out of the record, as for any such row before.
        short = REF_TAG_SITE_20[self.LEFT : self.END][:13]
        rows = self.trimmed(self.rows()) + [("M1", "RefMatch", short, [0, 0, 0, 18])]
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3", "s4"]), "--vcf", "all", "--max-indel-length", "4")
        site = self.vcf(prefix, "all")[2][1]
        self.assertEqual((site["POS"], site["samples"][3]["AD"], site["samples"][3]["XD"]), (12, "20,0", "18"))

    def test_trimmed_marker_without_an_alt_row_stays_in_the_frame_of_its_rows(self):
        design = madcats.Locus(0, "M1", REF_TAG[:8], "", "G", "C", 11, REF_TAG, ALT_TAG)
        ref_only = [call.MadcRow("M1|Ref", "Ref", REF_TAG[8:26], (1,))]
        self.assertEqual(call.design_as_written(design, ref_only), (REF_TAG[8:26], "", 4))

    def test_variants_cell_that_cannot_be_read_is_not_replaced_by_a_guess(self):
        # The cell may hold a token a later ``generate`` writes.  The row is left unread and
        # counted; its events are never derived from the sequences in the cell's place.
        locus = madcats.Locus(0, "M1", "", "", "G", "C", 3, REF_TAG[8:26], ALT_TAG[8:26])
        with_site = REF_TAG_SITE_20[8:26]
        for cell in ("NA", "0.25", "12:G", "x:G>T", "12:G>T;someday=3"):
            row = call.MadcRow("M1|RefMatch", "RefMatch", with_site, (1,), cell)
            self.assertIs(call.table_events(row, locus.ref_tag), call.NOT_UNDERSTOOD, cell)
            reading = call.read_row(locus, row, 10)
            self.assertFalse(reading.understood, cell)
            self.assertFalse(reading.comparable, cell)
            self.assertIsNone(reading.base_at(12), cell)
            shorter = call.MadcRow("M1|RefMatch", "RefMatch", with_site[:-2], (1,), cell)
            self.assertFalse(call.read_row(locus, shorter, 10).comparable, cell)
        # A row without the cell is still read from the sequences.
        bare = call.MadcRow("M1|RefMatch", "RefMatch", with_site, (1,), None)
        self.assertEqual(call.read_row(locus, bare, 10).substitutions, {12: "T"})


    def test_variants_cell_that_does_not_fit_the_ref_tag_is_not_read(self):
        # Written against another Ref tag, or edited: the place is off the tag, or the bases are not the tag's.
        ref_tag = "ACGTACGTAC"
        row_sequence = with_base(ref_tag, 2, "T")
        for cell in ("2:G>A", "0:A>T", "11:A>T", "3:GAA>G", "9:ACG>A", "clip=12", "2:C>G", "2:C>C"):
            row = call.MadcRow("M1|RefMatch", "RefMatch", row_sequence, (1,), cell)
            self.assertIs(call.table_events(row, ref_tag), call.NOT_UNDERSTOOD, cell)
        for cell in ("2:C>T", "1:AC>A", "10:C>CGG", "1:.>GG", "clip=3"):
            row = call.MadcRow("M1|RefMatch", "RefMatch", row_sequence, (1,), cell)
            self.assertIsNot(call.table_events(row, ref_tag), call.NOT_UNDERSTOOD, cell)


    def test_substitution_after_an_insertion_is_read_where_the_insertion_moved_it(self):
        ref_tag = "ACGTACGTAC"
        row_sequence = ref_tag[:3] + "GG" + ref_tag[3:6] + "A" + ref_tag[7:]   # GG after base 3, then 7:G>A
        row = call.MadcRow("M1|AltMatch", "AltMatch", row_sequence, (1,), "3:G>GGG;7:G>A")
        self.assertIsNot(call.table_events(row, ref_tag), call.NOT_UNDERSTOOD)
        row = call.MadcRow("M1|AltMatch", "AltMatch", row_sequence, (1,), "3:G>GGG;7:G>C")
        self.assertIs(call.table_events(row, ref_tag), call.NOT_UNDERSTOOD)


class HaplotypeVcfTests(CommandTestCase):
    def test_alleles_are_whole_tags_and_identical_rows_are_added_together(self):
        rows = [
            ("M1", "Ref", REF_TAG, [30, 12, 0]),
            ("M1", "Alt", ALT_TAG, [0, 0, 14]),
            ("M1", "RefMatch_0001", REF_TAG_SITE_20, [0, 6, 0]),
            ("M1", "RefMatch_0002", REF_TAG_SITE_20, [0, 7, 0]),
            ("M1", "AltMatch", ALT_TAG_SITE_20, [0, 0, 0]),
            ("M2", "Ref", REF_TAG, [25, 25, 25]),
            ("M2", "Alt", ALT_TAG, [0, 0, 0]),
        ]
        prefix = self.call_madc(self.write_madc(rows, ["s1", "s2", "s3"]), "--vcf", "haplotype")
        header, _, records = self.vcf(prefix, "haplotype")
        first, second = records
        self.assertEqual((first["POS"], first["REF"]), (1, REF_TAG))
        # The AltMatch row has no reads in any sample, so it is not an allele.
        self.assertEqual(first["ALT"], [ALT_TAG, REF_TAG_SITE_20])
        self.assertEqual(first["FORMAT"], ["GT", "AD", "DP", "GQ", "MPP", "OP", "DS"])
        self.assertEqual([sample["AD"] for sample in first["samples"]], ["30,0,0", "12,0,13", "0,14,0"])
        self.assertEqual([sample["GT"] for sample in first["samples"]], ["0/0", "0/2", "1/1"])
        # A marker where only the Ref tag has reads has no alternate allele.
        self.assertEqual((second["ALT"], [sample["GT"] for sample in second["samples"]]), ([], ["0/0"] * 3))
        # Whole genotypes have a probability whatever the number of alleles, so GQ, MPP and PMC are written.
        self.assertTrue(all(any(f"ID={key}," in line for line in header) for key in ("GQ", "MPP", "OP", "PMC")))
        self.assertIn("PMC=", first["INFO"])
        # A list of every genotype (GP, PL) and the two-allele flags are not.
        self.assertFalse(any(f"ID={key}," in line for line in header for key in ("GP", "PL", "BIAS", "EP")))
        # AC and AF have a value for each alternate allele, and AD one for each allele.
        info = dict(item.split("=") for item in first["INFO"].split(";"))
        self.assertEqual((info["AC"], info["AN"], info["AD"], info["DP"]), ("2,1", "6", "42,14,13", "69"))
        expected = [sum(float(sample["DS"].split(",")[allele]) for sample in first["samples"]) / 6 for allele in (0, 1)]
        np.testing.assert_allclose([float(value) for value in info["AF"].split(",")], expected, atol=0.001)
        # One allele leaves one genotype: nothing was estimated, so there is no PMC or OP.
        self.assertNotIn("PMC=", second["INFO"])
        # Without an alternate allele there is no AC or AF.
        self.assertEqual(second["INFO"], "NS=3;AN=6;AD=75;DP=75")
        self.assertEqual([(sample["MPP"], sample["OP"]) for sample in second["samples"]], [("1", ".")] * 3)

        with open(str(prefix) + ".haplotypes.alleles.csv", newline="") as handle:
            allele_table = list(csv.DictReader(handle))
        self.assertEqual(
            [(row["CloneID"], row["AlleleIndex"], row["AlleleIDs"], row["TotalReads"]) for row in allele_table],
            [
                ("M1", "0", "M1|Ref", "42"),
                ("M1", "1", "M1|Alt", "14"),
                ("M1", "2", "M1|RefMatch_0001;M1|RefMatch_0002", "13"),
                ("M2", "0", "M2|Ref", "75"),
            ],
        )

    def test_low_genotype_quality_is_missing(self):
        rows = [
            ("M1", "Ref", REF_TAG, [16, 30, 14, 0]),
            ("M1", "Alt", ALT_TAG, [4, 0, 15, 30]),
        ]
        madc = self.write_madc(rows, ["s1", "s2", "s3", "s4"])
        prefix = self.call_madc(madc, "--vcf", "haplotype", "--min-gq", "0")
        relaxed = self.vcf(prefix, "haplotype")[2][0]["samples"][0]
        self.assertNotEqual(relaxed["GT"], "./.")
        self.assertLess(float(relaxed["MPP"]), 0.999)
        prefix = self.call_madc(madc, "--vcf", "haplotype", "--min-gq", str(int(relaxed["GQ"]) + 1))
        strict = self.vcf(prefix, "haplotype")[2][0]["samples"][0]
        self.assertEqual((strict["GT"], strict["MPP"], strict["GQ"]), ("./.", relaxed["MPP"], relaxed["GQ"]))
        self.assertEqual(self.qc["vcfs"]["haplotype"]["genotypes_missing_low_confidence"], 1)
    def test_hexaploid_dosages_add_up_to_the_ploidy(self):
        third = with_base(REF_TAG, 5, "C")
        fourth = with_base(REF_TAG, 27, "T")
        rows = [
            ("M1", "Ref", REF_TAG, [40, 21, 33, 10, 62]),
            ("M1", "Alt", ALT_TAG, [38, 19, 0, 31, 0]),
            ("M1", "RefMatch_1", third, [22, 18, 30, 9, 0]),
            ("M1", "RefMatch_2", fourth, [19, 0, 0, 11, 58]),
        ]
        madc = self.write_madc(rows, ["s1", "s2", "s3", "s4", "s5"])
        prefix = self.call_madc(madc, "--vcf", "haplotype", "--ploidy", "6", "--min-gq", "0")
        (record,) = self.vcf(prefix, "haplotype")[2]
        for sample in record["samples"]:
            alleles = sample["GT"].split("/")
            self.assertEqual(len(alleles), 6)
            self.assertEqual(alleles, sorted(alleles))
            # The mean dosages of the alternate alleles leave room for the reference allele.
            self.assertLessEqual(sum(map(float, sample["DS"].split(","))), 6.0)
        self.assertEqual(self.qc["vcfs"]["haplotype"]["genotypes_called"], 5)


    def test_haplotype_record_with_an_ambiguity_code_is_not_written(self):
        # VCF has no base for "A or G" in ALT; one base in REF could equal an allele that was read.
        rows = [("M1", "Ref", "ACGRACGT", [30, 12, 0]), ("M1", "Alt", "ATGRACGT", [0, 14, 20]),
                ("M1", "AltMatch", "ATGAACGT", [0, 10, 9]),
                ("M2", "Ref", "ACGTACNT", [30, 12, 0]), ("M2", "Alt", "ATGTACNT", [0, 14, 20])]
        _, _, records = self.vcf(self.call_madc(self.write_madc(rows, ["s1", "s2", "s3"]), "--vcf", "haplotype"),
                                 "haplotype")
        self.assertEqual([(record["ID"], record["REF"]) for record in records], [("M2", "ACGTACNT")])   # N is a base
        self.assertEqual(self.qc["vcfs"]["haplotype"]["skipped_ambiguity_code"], 1)
        self.assertEqual(call.vcf_sequence("ACGR"), "ACGA")
        self.assertEqual(call.vcf_sequence("ACGR", reverse=True), "CCGT")   # R read on the other strand is Y


def simulated_genome(length=400, seed=3):
    """A random sequence without a base repeated next to itself, so that an insertion or deletion has one place."""
    generator = random.Random(seed)
    genome = [generator.choice("ACGT")]
    while len(genome) < length:
        genome.append(generator.choice([base for base in "ACGT" if base != genome[-1]]))
    return "".join(genome)


class GenomePositionTests(CommandTestCase):
    """``--genome-positions``: records are written on the forward strand of the genome.

    The markers are cut from a simulated genome, so each record can be
    checked against it: REF must equal the genome at POS, and replacing REF
    with ALT must give the haplotype the Alt tag was cut from.
    """

    TAG = 30
    SAMPLES = ["s1", "s2", "s3"]
    GENOME = simulated_genome()

    def tag(self, sequence, start, reverse):
        """The tag of ``TAG`` bases whose window starts at ``start`` (0-based) of ``sequence``."""
        window = sequence[start : start + self.TAG]
        return madcats.reverse_complement(window) if reverse else window

    def call_with_positions(self, rows, positions, *options):
        madc = self.write_madc(rows, self.SAMPLES)
        table = self.dir / "positions.tsv"
        table.write_text("CloneID\tChrom\tPos\tStrand\n" + "".join("\t".join(map(str, line)) + "\n" for line in positions))
        return self.call_madc(madc, "--genome-positions", table, "--vcf", "target", "all", "haplotype", *options)

    def assert_reads_as_the_genome(self, record):
        start = record["POS"] - 1
        self.assertEqual(record["REF"], self.GENOME[start : start + len(record["REF"])], msg=record["ID"])

    def genome_with(self, record, allele):
        start = record["POS"] - 1
        return self.GENOME[:start] + allele + self.GENOME[start + len(record["REF"]) :]

    def substitution_rows(self, marker, start, reverse, target, other_site):
        """Ref and Alt rows for a target substitution at genome index ``target``, and a RefMatch row with another."""
        with_target = self.genome_with({"POS": target + 1, "REF": "N"}, "A" if self.GENOME[target] != "A" else "C")
        with_other = self.genome_with({"POS": other_site + 1, "REF": "N"}, "T" if self.GENOME[other_site] != "T" else "G")
        return [
            (marker, "Ref", self.tag(self.GENOME, start, reverse), [30, 14, 0]),
            (marker, "Alt", self.tag(with_target, start, reverse), [0, 15, 28]),
            (marker, "RefMatch", self.tag(with_other, start, reverse), [0, 12, 0]),
        ], with_target, with_other

    def test_substitutions_on_both_strands(self):
        rows, positions, expected = [], [], {}
        for marker, start, reverse in (("fwd", 50, False), ("rev", 150, True)):
            target, other_site = start + 11, start + 22
            marker_rows, with_target, with_other = self.substitution_rows(marker, start, reverse, target, other_site)
            rows += marker_rows
            positions.append((marker, "chr7", target + 1, "-" if reverse else "+"))
            expected[marker] = (start, target, other_site, with_target, with_other)
        prefix = self.call_with_positions(rows, positions)

        header, _, target_records = self.vcf(prefix, "target")
        self.assertIn("##contig=<ID=chr7>", header)
        self.assertTrue(any(line.startswith("##madcatsCoordinates=genome") for line in header))
        self.assertEqual(self.qc["coordinates"], "genome")
        self.assertEqual([record["ID"] for record in target_records], ["fwd", "rev"])
        for record in target_records:
            start, target, other_site, with_target, _ = expected[record["ID"]]
            self.assertEqual((record["CHROM"], record["POS"]), ("chr7", target + 1))
            self.assert_reads_as_the_genome(record)
            self.assertEqual(self.genome_with(record, record["ALT"][0]), with_target)
            # The genotypes are those of the marker, whatever the strand.
            self.assertEqual([sample["GT"] for sample in record["samples"]], ["0/0", "0/1", "1/1"])

        all_records = self.vcf(prefix, "all")[2]
        self.assertEqual(len(all_records), 4)
        for record in all_records:
            self.assert_reads_as_the_genome(record)
        for marker in ("fwd", "rev"):
            start, target, other_site, _, with_other = expected[marker]
            (site,) = [record for record in all_records if record["ID"].startswith(marker + "_")]
            self.assertEqual(site["POS"], other_site + 1)
            self.assertEqual(self.genome_with(site, site["ALT"][0]), with_other)
            # A marker's records are in the order of their positions on the genome.
            positions_of_marker = [record["POS"] for record in all_records if record["ID"].startswith(marker)]
            self.assertEqual(positions_of_marker, sorted(positions_of_marker))

        for record in self.vcf(prefix, "haplotype")[2]:
            start = expected[record["ID"]][0]
            self.assertEqual((record["POS"], len(record["REF"])), (start + 1, self.TAG))
            self.assert_reads_as_the_genome(record)
            # Every allele is a whole tag as the forward strand reads it.
            haplotypes = {self.genome_with(record, allele) for allele in record["ALT"]}
            self.assertEqual(haplotypes, {expected[record["ID"]][3], expected[record["ID"]][4]})
        # The allele table keeps the sequences of the MADC.
        with open(str(prefix) + ".haplotypes.alleles.csv", newline="") as handle:
            reference_rows = [row for row in csv.DictReader(handle) if row["AlleleIndex"] == "0"]
        self.assertEqual(
            [row["AlleleSequence"] for row in reference_rows],
            [self.tag(self.GENOME, 50, False), self.tag(self.GENOME, 150, True)],
        )

    def test_deletion_and_insertion_on_both_strands(self):
        # The same two events seen by a marker on each strand.  On the reverse strand the tag ends
        # at the same base of the genome, so the Alt tag's window starts at another.
        # Both events are where they have one place only: the base before a deletion differs from its
        # last base, and the base before an insertion from the insertion's last base.
        deleted = 3
        deleted_from = next(
            index for index in range(215, 240) if self.GENOME[index - 1] != self.GENOME[index + deleted - 1]
        )
        without = self.GENOME[:deleted_from] + self.GENOME[deleted_from + deleted :]
        inserted_after = 265
        inserted = "T" + next(base for base in "ACG" if base != self.GENOME[inserted_after])
        with_insert = self.GENOME[: inserted_after + 1] + inserted + self.GENOME[inserted_after + 1 :]
        rows, positions = [], []
        for marker, haplotype, shift, position in (
            ("del", without, -deleted, deleted_from), ("ins", with_insert, len(inserted), inserted_after + 1),
        ):
            start = position - 12
            for strand, reverse in (("fwd", False), ("rev", True)):
                rows += [
                    (f"{marker}_{strand}", "Ref", self.tag(self.GENOME, start, reverse), [30, 14, 0]),
                    (f"{marker}_{strand}", "Alt", self.tag(haplotype, start + (shift if reverse else 0), reverse),
                     [0, 15, 28]),
                ]
                positions.append((f"{marker}_{strand}", "chr2", position, "-" if reverse else "+"))
        prefix = self.call_with_positions(rows, positions)
        records = {record["ID"]: record for record in self.vcf(prefix, "target")[2]}
        self.assertEqual(sorted(records), ["del_fwd", "del_rev", "ins_fwd", "ins_rev"])
        for name, record in records.items():
            self.assert_reads_as_the_genome(record)
            haplotype, position = (without, deleted_from) if name.startswith("del") else (with_insert, inserted_after + 1)
            # Both strands give the record a VCF of the design would have: at the base before the event.
            self.assertEqual(record["POS"], position, msg=name)
            self.assertEqual(self.genome_with(record, record["ALT"][0]), haplotype, msg=name)
            self.assertEqual(record["REF"][0], record["ALT"][0][0])
            self.assertEqual([sample["GT"] for sample in record["samples"]], ["0/0", "0/1", "1/1"], msg=name)
        self.assertEqual(records["del_fwd"]["REF"], records["del_rev"]["REF"])
        self.assertEqual(records["ins_fwd"]["ALT"], records["ins_rev"]["ALT"])
        for record in self.vcf(prefix, "haplotype")[2]:
            self.assert_reads_as_the_genome(record)

    def test_deletion_in_a_repeat_is_written_in_its_leftmost_place(self):
        # Two of four As are deleted.  A tag on the reverse strand meets the run from its other end.
        self.assertEqual(call.left_aligned("GCAAAAT", 4, ["AAT", "T"]), (1, ["CAA", "C"]))
        self.assertEqual(call.left_aligned("GCAAAAT", 1, ["CAA", "C"]), (1, ["CAA", "C"]))
        # An insertion too, and the last base of a longer shared stretch stays.
        self.assertEqual(call.left_aligned("GCAAAAT", 5, ["A", "AA"]), (1, ["C", "CA"]))
        # A run that reaches the first base might go on before it, so its leftmost place is not known.
        self.assertIsNone(call.left_aligned("AAAAT", 2, ["AAT", "T"]))
        # An event at the first base whose place does not depend on the base before is written as it is.
        self.assertEqual(call.left_aligned("ACGT", 0, ["AC", "A"]), (0, ["AC", "A"]))
        self.assertIsNone(call.left_aligned("AAT", 0, ["AAT", "T"]))
        self.assertEqual(call.forward_record("ACGTTT", True, 2, ["A", "C"]), (4, ["T", "G"]))
        self.assertEqual(call.forward_record("ACGTTT", True, 1, ["AAACGT"]), (0, ["ACGTTT"]))

        genome = self.GENOME[:200] + "CAAAAG" + self.GENOME[206:]
        without = genome[:201] + genome[203:]
        rows, positions = [], []
        for strand, reverse in (("fwd", False), ("rev", True)):
            start = 188
            window = genome[start : start + self.TAG]
            alt_window = without[start - (2 if reverse else 0) :][: self.TAG]
            rows += [
                (strand, "Ref", madcats.reverse_complement(window) if reverse else window, [30, 14, 0]),
                (strand, "Alt", madcats.reverse_complement(alt_window) if reverse else alt_window, [0, 15, 28]),
            ]
            positions.append((strand, "chr2", 201, "-" if reverse else "+"))   # the C before the run
        prefix = self.call_with_positions(rows, positions)
        for record in self.vcf(prefix, "target")[2]:
            self.assertEqual((record["POS"], record["REF"], record["ALT"]), (201, "CAA", ["C"]), msg=record["ID"])
        for record in self.vcf(prefix, "haplotype")[2]:
            self.assertEqual((record["POS"], record["REF"]), (189, genome[188:218]), msg=record["ID"])

    def test_marker_without_a_position_or_without_a_target_has_no_record(self):
        rows, _, _ = self.substitution_rows("placed", 50, False, 61, 72)
        rows += self.substitution_rows("not_listed", 100, False, 111, 122)[0]
        rows += [("no_alt_row", "Ref", self.tag(self.GENOME, 150, False), [30, 14, 0])]
        prefix = self.call_with_positions(rows, [("placed", "chr1", 62, "+"), ("no_alt_row", "chr1", 162, "+")])
        for vcf_type in ("target", "all", "haplotype"):
            self.assertEqual({record["ID"].split("_")[0] for record in self.vcf(prefix, vcf_type)[2]}, {"placed"})
        self.assertEqual(self.qc["markers"]["skipped_no_genome_position"], 1)
        self.assertEqual(self.qc["markers"]["skipped_not_placed_without_a_target"], 1)
        self.assertIn("1 markers are not in", self.stderr)
        self.assertIn("their target could not be identified", self.stderr)

    def test_records_are_sorted_by_chromosome_and_position_whatever_the_order_of_the_madc(self):
        # Three markers whose order in the MADC is not that of the genome; chr9 is named first in the table.
        rows, positions = [], []
        for marker, start, chromosome, reverse in (
            ("late", 250, "chr2", False), ("other", 50, "chr9", True), ("early", 100, "chr2", True),
        ):
            rows += self.substitution_rows(marker, start, reverse, start + 11, start + 22)[0]
            positions.append((marker, chromosome, start + 12, "-" if reverse else "+"))
        positions.sort(key=lambda line: line[1] != "chr9")
        prefix = self.call_with_positions(rows, positions)
        for vcf_type, markers in (("target", 1), ("all", 2), ("haplotype", 1)):
            header, _, records = self.vcf(prefix, vcf_type)
            contigs = [line for line in header if line.startswith("##contig")]
            self.assertEqual(contigs, ["##contig=<ID=chr9>", "##contig=<ID=chr2>"])
            places = [(record["CHROM"], record["POS"]) for record in records]
            self.assertEqual(places, sorted(places, key=lambda place: (place[0] != "chr9", place[1])))
            self.assertEqual([record["ID"].split("_")[0] for record in records],
                             ["other"] * markers + ["early"] * markers + ["late"] * markers)
            for record in records:
                self.assert_reads_as_the_genome(record)
        self.assertFalse(list(self.dir.glob("*.sorting")))
        # The file is otherwise the one that was written: the same lines, the header first.
        with open(str(prefix) + ".all.vcf") as handle:
            lines = handle.read().splitlines()
        self.assertEqual(sum(line.startswith("#") for line in lines), next(
            number for number, line in enumerate(lines) if not line.startswith("#")
        ))
        self.assertEqual(len(lines) - sum(line.startswith("#") for line in lines), 6)

    def test_a_marker_gets_the_same_genotypes_on_either_strand(self):
        genotypes = []
        for reverse in (False, True):
            rows = self.substitution_rows("m", 100, reverse, 111, 122)[0]
            prefix = self.call_with_positions(rows, [("m", "chr7", 112, "-" if reverse else "+")])
            genotypes.append({kind: [sample["GT"] for sample in self.vcf(prefix, kind)[2][0]["samples"]]
                              for kind in ("target", "haplotype")})
        self.assertEqual(genotypes[0], genotypes[1])

    def test_tag_is_not_placed_when_its_target_depends_on_bases_before_it(self):
        # Genome 100-104 is GAACT and the tag starts at 101.  Deleting one A of the tag's first two can sit
        # at 100 (GA > G) on the genome, which the tag alone cannot show, so the tag is not placed.
        frame, reason = call.genome_frame(call.GenomePosition("chr1", 100, False), "AACT",
                                          call.TargetVariant(1, "AA", "A"))
        self.assertIsNone(frame)
        self.assertEqual(reason, "target_needs_bases_before_the_tag")
        # Deleting the C after the tag's first base has its place inside the tag.
        frame, _ = call.genome_frame(call.GenomePosition("chr1", 100, False), "ACGT", call.TargetVariant(1, "AC", "A"))
        self.assertEqual((frame.first_base, frame.target_position, frame.target_alleles), (100, 100, ["AC", "A"]))
        # A position and strand that would start the tag before the chromosome do not fit the marker.
        frame, reason = call.genome_frame(call.GenomePosition("chr1", 2, True), "ACGT", call.TargetVariant(1, "A", "T"))
        self.assertIsNone(frame)
        self.assertEqual(reason, "tag_before_chromosome_start")
        rows = [("m", "Ref", "ACGTACGT", [30, 14, 0]), ("m", "Alt", "TCGTACGT", [0, 15, 28])]
        self.call_with_positions(rows, [("m", "chr1", 2, "-")])
        self.assertEqual(self.qc["markers"]["skipped_not_placed_tag_before_chromosome_start"], 1)
        self.assertIn("would start before the chromosome", self.stderr)

    def test_chromosome_name_that_starts_with_a_hash_is_sorted_as_a_record(self):
        rows, positions = [], []
        for marker, start, chromosome in (("a", 250, "chr1"), ("b", 150, "#chr2"), ("c", 50, "chr1")):
            rows += self.substitution_rows(marker, start, False, start + 11, start + 22)[0]
            positions.append((marker, chromosome, start + 12, "+"))
        prefix = self.call_with_positions(rows, positions)
        _, _, records = self.vcf(prefix, "target")
        self.assertEqual([(record["ID"], record["CHROM"]) for record in records],
                         [("c", "chr1"), ("a", "chr1"), ("b", "#chr2")])

    def test_positions_table_errors(self):
        madc = self.write_madc(self.substitution_rows("m", 50, False, 61, 72)[0], self.SAMPLES)
        table = self.dir / "positions.csv"
        for content, message in (
            ("CloneID,Chrom,Pos\nm,chr1,62\n", "missing required column(s): Strand"),
            ("CloneID,Chrom,Pos,Strand\nm,chr1,62,top\n", "it must be + or -"),
            ("CloneID,Chrom,Pos,Strand\nm,chr1,0,+\n", "whole number of 1 or more"),
            ("CloneID,Chrom,Pos,Strand\nm,chr1,62,+\nm,chr1,63,+\n", "more than once"),
            ("CloneID,Chrom,Pos,Strand\nm,chr 1,62,+\n", "cannot be written in a VCF"),
            ('CloneID,Chrom,Pos,Strand\nm,"chr1,2",62,+\n', "cannot be written in a VCF"),
        ):
            table.write_text(content)
            self.assertIn(message, self.call_error(madc, "--genome-positions", str(table)))

    def test_without_the_table_coordinates_are_those_of_the_marker(self):
        madc = self.write_madc(self.substitution_rows("m", 50, False, 61, 72)[0], self.SAMPLES)
        header, _, (record,) = self.vcf(self.call_madc(madc), "target")
        self.assertEqual((record["CHROM"], record["POS"]), ("m", 12))
        self.assertIn("##contig=<ID=m,length=30>", header)
        self.assertEqual(self.qc["coordinates"], "marker-local")


def simulated_madc_rows(table, reverse=False):
    """MADC rows of simulated two-allele markers ``[marker][sample][allele]``, and the sample names."""
    rows = []
    for number, depths in enumerate(table):
        marker = f"M{number:03d}"
        rows.append([(marker, "Ref", REF_TAG, [pair[0] for pair in depths]),
                     (marker, "Alt", ALT_TAG, [pair[1] for pair in depths])])
    if reverse:
        rows.reverse()
    return [row for marker_rows in rows for row in marker_rows], [f"s{sample:02d}" for sample in range(len(table[0]))]


class LearnedTableTests(CommandTestCase):
    """One table of 60 tetraploids, called once for all the tests: learning from a table takes seconds.

    Eight markers are simulated with an allelic bias and eight without, with
    an overdispersion of 60 and a background rate of 0.005.
    """

    @classmethod
    def setUpClass(cls):
        cls.class_directory = tempfile.TemporaryDirectory()
        cls.dir = Path(cls.class_directory.name)
        biased = simulated_two_allele_markers(60, 4, markers=8, samples=60, bias=0.5, seed=8, background_rate=0.005)
        unbiased = simulated_two_allele_markers(60, 4, markers=8, samples=60, seed=9, background_rate=0.005)
        case = cls("write_madc")
        runs = {}
        for name, reverse, vcf_types, options in (
            ("listed", False, ["target", "haplotype"], []),
            ("reversed", True, ["target"], []),
            ("no_bias", False, ["target"], ["--bias", "off"]),
        ):
            madc = case.write_madc(*simulated_madc_rows(biased + unbiased, reverse), name=f"{name}.csv")
            prefix = cls.dir / name
            stderr = run_madcats(["call", "--madc", madc, "--output-prefix", prefix, "--ploidy", "4", "--jobs", "2",
                                  "--vcf", *vcf_types, *options])
            with open(str(prefix) + ".qc.json") as handle:
                runs[name] = (prefix, stderr, json.load(handle))
        cls.runs = runs

    @classmethod
    def tearDownClass(cls):
        cls.class_directory.cleanup()

    def setUp(self):
        pass   # the class's directory is used

    def tearDown(self):
        pass

    def test_model_is_learned_from_the_table_and_recorded(self):
        prefix, stderr, qc = self.runs["listed"]
        learned = qc["learned"]
        self.assertTrue(learned["from_this_table"])
        self.assertEqual(learned["markers_kept_for_learning"], 16)
        self.assertEqual(learned["markers_the_model_was_learned_from"], 16)
        self.assertTrue(30 < learned["overdispersion"] < 120, msg=learned)
        self.assertIn(learned["background_rate"], (0.003, 0.005, 0.01))
        # Half the markers have a log-bias of 0.69 and half of 0.
        self.assertTrue(0.25 <= learned["log_bias_sd"] <= 0.85, msg=learned)
        self.assertTrue(-0.2 < learned["typical_inbreeding"] < 0.2, msg=learned)
        model_line = self.model_line(prefix)
        self.assertIn("all learned from this table", model_line)
        self.assertIn(f"background_rate={learned['background_rate']:g}, log_bias_sd={learned['log_bias_sd']:g}", model_line)
        self.assertEqual(qc["model"], model_line.split("=", 1)[1])
        self.assertIn("Model: " + qc["model"], stderr)

    def test_bias_is_written_for_two_allele_records(self):
        prefix, _, _ = self.runs["listed"]
        header, _, records = self.vcf(prefix, "target")
        self.assertTrue(any(line.startswith("##INFO=<ID=BIAS,") for line in header))
        # The VCF gives the reference allele's bias: the reciprocal of the simulated alternate bias.
        biases = [float(dict(item.split("=") for item in record["INFO"].split(";") if "=" in item)["BIAS"])
                  for record in records]
        # One marker of 60 samples does not pin its bias down closely, so the eight are judged together.
        self.assertAlmostEqual(sum(biases[:8]) / 8, 2.0, delta=0.25)
        self.assertAlmostEqual(sum(biases[8:]) / 8, 1.0, delta=0.1)
        self.assertGreater(min(biases[:8]), max(biases[8:]))
        # Haplotype records are called without a bias, also those with two alleles.
        haplotype_header, _, haplotype_records = self.vcf(prefix, "haplotype")
        self.assertFalse(any("ID=BIAS" in line for line in haplotype_header))
        self.assertFalse(any("BIAS=" in record["INFO"] for record in haplotype_records))

    def test_bias_off_fits_no_allelic_bias(self):
        (prefix, _, qc), (with_bias_prefix, _, with_bias_qc) = self.runs["no_bias"], self.runs["listed"]
        self.assertEqual((qc["parameters"]["bias"], with_bias_qc["parameters"]["bias"]), ("off", "on"))
        # The rest of the model is still learned from the table.
        self.assertTrue(qc["learned"]["from_this_table"])
        self.assertTrue(qc["learned"]["typical_inbreeding_from_this_table"])
        self.assertEqual(qc["learned"]["log_bias_sd"], 0)
        self.assertGreater(with_bias_qc["learned"]["log_bias_sd"], 0.2)
        self.assertIn("log_bias_sd=0 (allelic bias turned off with --bias off)", self.model_line(prefix))
        self.assertNotIn("--bias off", self.model_line(with_bias_prefix))
        records, with_bias = self.vcf(prefix, "target")[2], self.vcf(with_bias_prefix, "target")[2]
        self.assertFalse(any("BIAS=" in record["INFO"] for record in records))

        # The first eight markers were simulated with a bias, and are called differently without one.
        def genotypes(some_records):
            return [sample["GT"] for record in some_records for sample in record["samples"]]

        self.assertNotEqual(genotypes(records[:8]), genotypes(with_bias[:8]))

    def test_tetraploid_records_carry_the_flags(self):
        prefix, _, _ = self.runs["listed"]
        for record in self.vcf(prefix, "target")[2]:
            values = dict(item.split("=") for item in record["INFO"].split(";") if "=" in item)
            self.assertEqual(values["EP"], "4")      # simulated as tetraploids, so no marker behaves as a diploid
            self.assertGreater(int(values["EPQ"]), 0)
            self.assertEqual(values["NOUT"], "0")

    def test_what_is_learned_does_not_depend_on_the_order_of_the_markers(self):
        (prefix, _, qc), (reversed_prefix, _, reversed_qc) = self.runs["listed"], self.runs["reversed"]
        self.assertEqual(qc["learned"], reversed_qc["learned"])
        self.assertEqual(self.vcf(prefix, "target")[2], self.vcf(reversed_prefix, "target")[2][::-1])


class NeighborCommandTests(CommandTestCase):
    """Three groups of 20 tetraploids whose allele frequencies differ; the read model is given, to save its learning."""

    @classmethod
    def setUpClass(cls):
        cls.class_directory = tempfile.TemporaryDirectory()
        cls.dir = Path(cls.class_directory.name)
        table, cls.truth = simulated_group_markers(groups=3, samples_per_group=20, markers=120)
        madc = cls("write_madc").write_madc(*simulated_madc_rows(table))
        given = TableModel(50.0, 0.001, inbreeding_prior=NormalPrior(0.0, 0.2))
        cls.runs = {}
        with mock.patch.object(call, "learn_table_model", return_value=given):
            for name, options in (("neighbors", ["--jobs", "1"]), ("pooled", ["--jobs", "2"]),
                                  ("table", ["--jobs", "1", "--no-neighbors"])):
                prefix = cls.dir / name
                run_madcats(["call", "--madc", madc, "--output-prefix", prefix, "--ploidy", "4", "--min-dp", "0",
                             "--min-gq", "0", *options])
                with open(str(prefix) + ".qc.json") as handle:
                    cls.runs[name] = (prefix, json.load(handle))

    @classmethod
    def tearDownClass(cls):
        cls.class_directory.cleanup()

    def setUp(self):
        pass

    def tearDown(self):
        pass

    def genotypes_right(self, name):
        records = self.vcf(self.runs[name][0], "target")[2]
        return sum(
            sample["GT"].count("1") == dosage
            for record, dosages in zip(records, self.truth) for sample, dosage in zip(record["samples"], dosages)
        )

    def test_samples_take_their_allele_frequencies_from_the_samples_most_like_them(self):
        prefix, qc = self.runs["neighbors"]
        with_neighbors = qc["learned"]["samples_with_neighbors"]
        self.assertGreaterEqual(with_neighbors, 55)
        self.assertIn(f"samples_with_neighbors={with_neighbors} of 60", self.model_line(prefix))
        self.assertGreater(self.genotypes_right("neighbors"), self.genotypes_right("table") + 40)   # of 7,200

    def test_header_says_how_f_is_fitted_only_when_samples_use_neighbors(self):
        for name, expected in (("neighbors", True), ("table", False)):
            prefix, qc = self.runs[name]
            self.assertEqual(self.model_line(prefix).endswith(call.NEIGHBOR_F_NOTE), expected, msg=name)
            self.assertEqual(self.model_line(prefix), "##madcatsModel=" + qc["model"])

    def test_no_neighbors_gives_every_sample_the_frequencies_of_the_table(self):
        prefix, qc = self.runs["table"]
        self.assertEqual(qc["learned"]["samples_with_neighbors"], 0)
        self.assertTrue(qc["parameters"]["no_neighbors"])
        self.assertIn("samples_with_neighbors=0 of 60", self.model_line(prefix))

    def test_worker_processes_give_the_same_file(self):
        files = [Path(str(self.runs[name][0]) + ".targets.vcf").read_text() for name in ("neighbors", "pooled")]
        self.assertEqual(files[0], files[1])


class CommandBehaviorTests(CommandTestCase):
    def test_table_too_small_to_learn_from_is_called_with_the_default_model(self):
        madc = self.write_madc(
            [("M1", "Ref", REF_TAG, [30, 15, 0]), ("M1", "Alt", ALT_TAG, [0, 16, 28])], ["s1", "s2", "s3"]
        )
        prefix = self.call_madc(madc)
        learned = self.qc["learned"]
        default = call.DEFAULT_MODEL
        self.assertFalse(learned["from_this_table"])
        self.assertEqual(
            (learned["overdispersion"], learned["background_rate"], learned["log_bias_sd"]),
            (default.overdispersion, default.background_rate, 0.0),
        )
        self.assertEqual(learned["samples_with_neighbors"], 0)
        self.assertIn("default values, because the table is too small to learn them from", self.model_line(prefix))
        self.assertIn("default values", self.stderr)
        # Without a bias spread no bias is fitted, so none is written.
        self.assertNotIn("BIAS=", self.vcf(prefix, "target")[2][0]["INFO"])

    def test_probable_outlier_keeps_its_genotype_unless_the_user_sets_a_limit(self):
        # Three alleles in equal shares fit no diploid genotype (the last sample).
        third = with_base(REF_TAG, 5, "C")
        depths = [[40, 0, 0], [22, 19, 0], [0, 35, 0], [18, 0, 21], [0, 0, 44], [0, 17, 20]] * 3 + [[30, 31, 29]]
        rows = [
            ("M1", category, tag, [sample[allele] for sample in depths])
            for allele, (category, tag) in enumerate((("Ref", REF_TAG), ("Alt", ALT_TAG), ("RefMatch", third)))
        ]
        madc = self.write_madc(rows, [f"s{number:02d}" for number in range(len(depths))])
        prefix = self.call_madc(madc, "--vcf", "haplotype", "--min-gq", "0")
        (record,) = self.vcf(prefix, "haplotype")[2]
        outlier = record["samples"][-1]
        self.assertGreater(float(outlier["OP"]), 0.99)
        self.assertNotIn(".", outlier["GT"])
        self.assertIn("NOUT=1", record["INFO"].split(";"))
        self.assertEqual(self.qc["vcfs"]["haplotype"]["genotypes_more_probably_outliers"], 1)
        self.assertEqual(self.qc["vcfs"]["haplotype"]["genotypes_called"], len(depths))
        self.assertTrue(all(float(sample["OP"]) < 0.01 for sample in record["samples"][:-1]))

        prefix = self.call_madc(madc, "--vcf", "haplotype", "--min-gq", "0", "--max-outlier-probability", "0.5")
        (limited,) = self.vcf(prefix, "haplotype")[2]
        self.assertEqual(limited["samples"][-1], {**outlier, "GT": "./."})
        self.assertEqual(limited["samples"][:-1], record["samples"][:-1])
        # NOUT counts the probable outliers whether or not their genotype is written.
        self.assertIn("NOUT=1", limited["INFO"].split(";"))
        self.assertEqual(self.qc["vcfs"]["haplotype"]["genotypes_missing_outlier_probability"], 1)
        self.assertEqual(self.qc["parameters"]["max_outlier_probability"], 0.5)
        self.assertTrue(any("max_outlier_probability=0.5" in line for line in self.vcf(prefix, "haplotype")[0]))

    def test_removed_model_options_are_not_accepted(self):
        madc = self.write_madc([("M1", "Ref", REF_TAG, [9, 9]), ("M1", "Alt", ALT_TAG, [9, 9])], ["s1", "s2"])
        for option in (["--prior", "hwe"], ["--overdispersion", "9"], ["--allele-bias", "fit"]):
            self.assertIn("unrecognized arguments", self.call_error(madc, *option))

    def test_parallel_run_writes_the_same_files(self):
        rows = []
        for number in range(12):
            marker = f"M{number:02d}"
            rows += [
                (marker, "Ref", REF_TAG, [30 + number, 12, 0, 20]),
                (marker, "Alt", ALT_TAG, [0, 9 + number, 14, 0]),
                (marker, "RefMatch", REF_TAG_SITE_20, [0, 13, 0, number]),
            ]
        madc = self.write_madc(rows, ["s1", "s2", "s3", "s4"])
        outputs = {}
        for jobs in ("1", "3"):
            prefix = self.dir / f"jobs{jobs}"
            run_madcats(["call", "--madc", madc, "--output-prefix", prefix, "--vcf", "target", "all", "haplotype",
                         "--jobs", jobs])
            outputs[jobs] = [Path(str(prefix) + suffix).read_text() for suffix in call.VCF_FILE_SUFFIX.values()]
        self.assertEqual(outputs["1"], outputs["3"])

    def test_repeated_sample_names_are_an_error(self):
        madc = self.write_madc([("M1", "Ref", REF_TAG, [1, 2]), ("M1", "Alt", ALT_TAG, [1, 2])], ["s1", "s1"])
        self.assertIn("repeated sample names", self.call_error(madc))

    def test_ploidy_file_errors(self):
        path = self.dir / "ploidy.tsv"
        for content, message in (
            ("sample\tploidy\ns1\tfour\n", "not a whole number"),
            ("sample\tploidy\ns1\t4\ns1\t2\n", "more than once"),
            # A typo on the first line of a table without a header is not taken for a header.
            ("s1,-4\ns2,6\n", "not a whole number"),
            ("s1,6x\ns2,6\n", "not a whole number"),
            ("s1,\ns2,6\n", "not a whole number"),
            ("s1,NA\ns2,6\n", "not a whole number"),
            ("s1,four\ns2,6\n", "not a whole number"),
            ("s1,ploidy=4\ns2,6\n", "not a whole number"),
            ("s1,0\n", "at least 1"),
        ):
            path.write_text(content)
            with self.assertRaises(madcats.MadcError) as raised:
                call.read_ploidy_table(path)
            self.assertIn(message, str(raised.exception))
        for content in ("s1,4\ns2,6\n", "Sample,Ploidy\ns1,4\ns2,6\n", "\nsample\tploidy level\ns1\t4\ns2\t6\n"):
            path.write_text(content)
            self.assertEqual(call.read_ploidy_table(path), {"s1": 4, "s2": 6})

    def test_names_a_vcf_cannot_hold_are_errors(self):
        for clone_id in ("m,1", "m 1", "m;1", "*m"):
            rows = [(clone_id, "Ref", REF_TAG, [1, 2]), (clone_id, "Alt", ALT_TAG, [1, 2])]
            madc = self.write_madc(rows, ["s1", "s2"])
            self.assertIn("cannot be written in a VCF", self.call_error(madc), clone_id)
        madc = self.write_madc([("m", "Ref", REF_TAG, [1, 2]), ("m", "Alt", ALT_TAG, [1, 2])], ["s1", "s\t2"])
        self.assertIn("tab or a line break", self.call_error(madc))

    def test_haploid_records_have_no_inbreeding(self):
        rows = [("m", "Ref", REF_TAG, [30, 0, 25]), ("m", "Alt", ALT_TAG, [0, 28, 0])]
        madc = self.write_madc(rows, ["s1", "s2", "s3"])
        _, _, (record,) = self.vcf(self.call_madc(madc, "--ploidy", "1"), "target")
        self.assertNotIn("F", [entry.split("=")[0] for entry in record["INFO"].split(";")])
        self.assertEqual([sample["GT"] for sample in record["samples"]], ["0", "1", "0"])


class GivenInbreedingTests(CommandTestCase):
    def info(self, record):
        return dict(item.split("=") for item in record["INFO"].split(";") if "=" in item)

    def test_given_inbreeding_is_the_typical_f_of_a_table_too_small_to_learn_from(self):
        rows = [("M1", "Ref", REF_TAG, [9, 0, 5]), ("M1", "Alt", ALT_TAG, [0, 8, 1])]
        madc = self.write_madc(rows, ["s1", "s2", "s3"])
        (default,) = self.vcf(self.call_madc(madc, "--ploidy", "4"), "target")[2]
        self.assertIsNone(self.qc["parameters"]["inbreeding"])
        self.assertFalse(self.qc["learned"]["typical_inbreeding_given"])

        prefix = self.call_madc(madc, "--ploidy", "4", "--inbreeding", "0.95")
        (inbred,) = self.vcf(prefix, "target")[2]
        learned = self.qc["learned"]
        self.assertEqual((learned["typical_inbreeding"], learned["inbreeding_width"]), (0.95, 0.2))
        self.assertTrue(learned["typical_inbreeding_given"])
        self.assertFalse(learned["typical_inbreeding_from_this_table"])
        self.assertFalse(learned["from_this_table"])
        self.assertEqual(self.qc["parameters"]["inbreeding"], 0.95)
        model_line = self.model_line(prefix)
        self.assertIn(
            "default values, because the table is too small to learn them from, except the typical F, which was "
            "given with --inbreeding",
            model_line,
        )
        self.assertIn("typical_F=0.95 (width 0.2)", model_line)
        # The record's F follows the given value, and the two homozygotes become more probable.
        self.assertLess(float(self.info(default)["F"]), 0.3)
        self.assertGreater(float(self.info(inbred)["F"]), 0.7)
        self.assertEqual([sample["GT"] for sample in inbred["samples"][:2]], ["0/0/0/0", "1/1/1/1"])
        for before, after in zip(default["samples"][:2], inbred["samples"][:2]):
            self.assertLess(float(before["MPP"]), 0.9)
            self.assertGreater(float(after["MPP"]), 0.97)

        # A negative F favors heterozygotes: the sample with only alternate reads is no longer a homozygote.
        (outbred,) = self.vcf(self.call_madc(madc, "--ploidy", "4", "--inbreeding", "-0.5"), "target")[2]
        self.assertEqual(default["samples"][1]["GT"], "1/1/1/1")
        self.assertEqual(outbred["samples"][1]["GT"], "0/1/1/1")
        self.assertEqual(self.qc["learned"]["typical_inbreeding"], -0.5)

    def test_given_inbreeding_replaces_the_typical_f_a_table_would_learn(self):
        table = simulated_two_allele_markers(60, 2, markers=12, samples=30, seed=21, background_rate=0.003)
        madc = self.write_madc(*simulated_madc_rows(table))
        self.call_madc(madc, "--no-neighbors")
        learned = self.qc["learned"]
        self.assertTrue(learned["typical_inbreeding_from_this_table"])
        self.assertLess(abs(learned["typical_inbreeding"]), 0.3)

        prefix = self.call_madc(madc, "--no-neighbors", "--inbreeding", "0.9")
        given = self.qc["learned"]
        self.assertEqual((given["typical_inbreeding"], given["inbreeding_width"]), (0.9, 0.2))
        self.assertTrue(given["typical_inbreeding_given"])
        self.assertFalse(given["typical_inbreeding_from_this_table"])
        # The rest of the model is learned as without the option.
        self.assertTrue(given["from_this_table"])
        for name in ("overdispersion", "background_rate", "log_bias_sd", "markers_the_model_was_learned_from"):
            self.assertEqual(given[name], learned[name], name)
        self.assertIn(
            "learned from this table, except the typical F, which was given with --inbreeding",
            self.model_line(prefix),
        )

    def test_inbreeding_must_be_between_minus_one_and_one(self):
        madc = self.write_madc([("M1", "Ref", REF_TAG, [9, 9]), ("M1", "Alt", ALT_TAG, [9, 9])], ["s1", "s2"])
        for value in ("1.5", "-1.2", "high"):
            self.assertIn("must be between -1 and 1", self.call_error(madc, "--inbreeding", value))
        for value in ("-1", "0", "1"):
            self.call_madc(madc, "--inbreeding", value)
            self.assertEqual(self.qc["learned"]["typical_inbreeding"], float(value))


class LearningMarkersTests(CommandTestCase):
    def setUp(self):
        super().setUp()
        table = simulated_two_allele_markers(60, 2, markers=12, samples=30, seed=21, background_rate=0.003)
        self.madc = self.write_madc(*simulated_madc_rows(table))

    def test_fewer_learning_markers_are_the_first_of_the_markers_kept_by_default(self):
        layout = call.madc_layout(self.madc)

        def kept(*arguments):
            scan = call.scan_table(call.markers_in_file_order(self.madc, layout), 30, {}, *arguments)
            return [depths.tolist() for depths in scan.learning_depths]

        self.assertEqual(len(kept()), 12)
        self.assertEqual(kept(5), kept()[:5])
        self.assertEqual(kept(40), kept())

    def test_learning_markers_option_sets_how_many_markers_the_table_is_learned_from(self):
        self.call_madc(self.madc)
        self.assertEqual(self.qc["parameters"]["learning_markers"], call.DEFAULT_LEARNING_MARKERS)
        self.assertEqual(self.qc["learned"]["markers_kept_for_learning"], 12)

        self.call_madc(self.madc, "--learning-markers", "11")
        self.assertEqual(self.qc["parameters"]["learning_markers"], 11)
        self.assertEqual(self.qc["learned"]["markers_kept_for_learning"], 11)
        self.assertEqual(self.qc["learned"]["markers_the_model_was_learned_from"], 11)
        self.assertLessEqual(self.qc["learned"]["markers_neighbors_were_found_from"], 11)
        self.assertTrue(self.qc["learned"]["from_this_table"])

        # 5 markers by 30 samples are 150 observations, below the 300 a table is learned from.
        self.call_madc(self.madc, "--learning-markers", "5")
        self.assertEqual(self.qc["learned"]["markers_kept_for_learning"], 5)
        self.assertFalse(self.qc["learned"]["from_this_table"])
        self.assertEqual(self.qc["learned"]["samples_with_neighbors"], 0)
        self.assertIn("note: the 5 learning markers hold too few observations to learn the model from", self.stderr)
        self.assertIn("the MADC has 12 markers. A larger --learning-markers may be enough", self.stderr)

    def test_table_that_is_too_small_itself_gets_no_note_about_learning_markers(self):
        rows, samples = simulated_madc_rows(
            simulated_two_allele_markers(60, 2, markers=12, samples=2, seed=21, background_rate=0.003)
        )
        self.call_madc(self.write_madc(rows, samples, name="two.csv"))
        self.assertFalse(self.qc["learned"]["from_this_table"])
        self.assertNotIn("learning markers hold too few observations", self.stderr)

    def test_learning_markers_must_be_a_positive_whole_number(self):
        for value in ("0", "-3", "2.5"):
            self.assertIn("--learning-markers", self.call_error(self.madc, "--learning-markers", value))


class SampleSelectionTests(CommandTestCase):
    SMALL_ROWS = [("M1", "Ref", REF_TAG, [30, 15, 0, 7]), ("M1", "Alt", ALT_TAG, [0, 16, 28, 9])]
    SMALL_SAMPLES = ["s1", "s2", "s3", "s4"]

    def sample_list(self, content, name="samples.txt"):
        path = self.dir / name
        path.write_text(content)
        return path

    def test_chosen_samples_are_called_as_in_a_table_with_only_their_columns(self):
        # 30 diploids at 12 markers are enough to learn the model and the neighbors from.  The full table
        # also has a blank and two samples whose reads follow no genotype of the others.
        table = simulated_two_allele_markers(60, 2, markers=12, samples=30, seed=21, background_rate=0.003)
        rows, samples = simulated_madc_rows(table)
        kept_madc = self.write_madc(rows, samples, name="kept.csv")
        extra = {"blank": [0, 0], "control_a": [3, 200], "control_b": [150, 140]}
        positions = {"blank": 0, "control_a": 11, "control_b": 32}   # the columns the extra samples are put in
        full_samples = list(samples)
        full_rows = [(marker, category, tag, list(counts)) for marker, category, tag, counts in rows]
        for name, position in positions.items():
            full_samples.insert(position, name)
            for row in full_rows:
                row[3].insert(position, extra[name][row[1] == "Alt"])
        full_madc = self.write_madc(full_rows, full_samples, name="full.csv")
        vcf_types = ["target", "all", "haplotype"]

        def files(prefix):
            suffixes = [*call.VCF_FILE_SUFFIX.values(), ".haplotypes.alleles.csv"]
            return [Path(str(prefix) + suffix).read_text() for suffix in suffixes]

        expected = files(self.call_madc(kept_madc, "--vcf", *vcf_types))
        expected_learned = self.qc["learned"]
        self.assertTrue(expected_learned["from_this_table"])

        excluded = self.sample_list("blank\ncontrol_a\ncontrol_b\n", "excluded.txt")
        prefix = self.call_madc(full_madc, "--vcf", *vcf_types, "--exclude-samples", excluded)
        self.assertEqual(files(prefix), expected)
        self.assertEqual(self.qc["learned"], expected_learned)
        self.assertEqual(self.vcf(prefix, "target")[1], samples)
        self.assertEqual(self.qc["samples"]["count"], 30)
        self.assertEqual(self.qc["samples"]["in_madc"], 33)
        self.assertEqual(self.qc["inputs"]["exclude_samples"], str(excluded.resolve()))
        self.assertIsNone(self.qc["inputs"]["samples"])
        self.assertIn("Samples: calling 30 of the 33 in the MADC", self.stderr)

        # The samples keep the order of the MADC's columns, whatever the order of the list.
        chosen = self.sample_list("\n".join(reversed(samples)) + "\n", "chosen.txt")
        prefix = self.call_madc(full_madc, "--vcf", *vcf_types, "--samples", chosen)
        self.assertEqual(files(prefix), expected)
        self.assertEqual(self.qc["learned"], expected_learned)
        self.assertEqual(self.qc["inputs"]["samples"], str(chosen.resolve()))

        # Without the options the extra samples take part: they change what the other samples' records say.
        prefix = self.call_madc(full_madc, "--vcf", "target")
        self.assertEqual(self.qc["samples"], {**self.qc["samples"], "count": 33, "in_madc": 33})
        self.assertNotIn("Samples: calling", self.stderr)
        expected_info = [line.split("\t")[7] for line in expected[0].splitlines() if not line.startswith("#")]
        self.assertNotEqual([record["INFO"] for record in self.vcf(prefix, "target")[2]], expected_info)

    def test_sample_list_is_read_a_name_a_line(self):
        madc = self.write_madc(self.SMALL_ROWS, self.SMALL_SAMPLES)
        # Spaces around a name, empty lines, Windows line ends and a repeated name.
        chosen = self.sample_list("  s3 \r\n\r\ns1\r\ns3\r\n")
        self.assertEqual(call.read_sample_list(chosen), ["s3", "s1"])
        prefix = self.call_madc(madc, "--samples", chosen)
        _, names, (record,) = self.vcf(prefix, "target")
        self.assertEqual(names, ["s1", "s3"])
        self.assertEqual([sample["AD"] for sample in record["samples"]], ["30,0", "0,28"])
        prefix = self.call_madc(madc, "--exclude-samples", chosen)
        _, names, (record,) = self.vcf(prefix, "target")
        self.assertEqual(names, ["s2", "s4"])
        self.assertEqual([sample["AD"] for sample in record["samples"]], ["15,16", "7,9"])

    def test_byte_order_mark_is_not_part_of_the_first_name(self):
        # Excel starts a file saved as "CSV UTF-8" with a byte order mark.
        madc = self.write_madc(self.SMALL_ROWS, self.SMALL_SAMPLES)
        listed = self.dir / "listed.txt"
        listed.write_bytes(b"\xef\xbb\xbfs1\r\ns2\r\n")
        self.assertEqual(call.read_sample_list(listed), ["s1", "s2"])
        for option, called in (("--samples", ["s1", "s2"]), ("--exclude-samples", ["s3", "s4"])):
            prefix = self.call_madc(madc, option, listed)
            self.assertEqual(self.vcf(prefix, "target")[1], called)
            self.assertEqual(self.qc["samples"]["sample_list_samples_not_in_madc"], 0)
            self.assertNotIn("not in the MADC", self.stderr)
        ploidies = self.dir / "ploidy.csv"
        ploidies.write_bytes(b"\xef\xbb\xbfs1,4\r\ns2,6\r\n")
        self.assertEqual(call.read_ploidy_table(ploidies), {"s1": 4, "s2": 6})
        ploidies.write_bytes(b"\xef\xbb\xbfsample,ploidy\r\ns1,4\r\n")
        self.assertEqual(call.read_ploidy_table(ploidies), {"s1": 4})

    def test_empty_value_for_an_option_that_names_a_file_is_an_error(self):
        # An unset shell variable in quotes gives an empty value.  It must not be taken for no option.
        madc = self.write_madc(self.SMALL_ROWS, self.SMALL_SAMPLES)
        for option in ("--samples", "--exclude-samples", "--ploidy-file", "--reference-tags", "--genome-positions"):
            for value in ("", " "):
                message = self.call_error(madc, option, value)
                self.assertIn(f"argument {option}: needs the path of a file", message)

    def test_listed_samples_not_in_the_madc_are_reported(self):
        madc = self.write_madc(self.SMALL_ROWS, self.SMALL_SAMPLES)
        for option, called in (("--samples", ["s2", "s4"]), ("--exclude-samples", ["s1", "s3"])):
            prefix = self.call_madc(madc, option, self.sample_list("s4\nplate2_s9\ns2\nplate2_s1\n"))
            self.assertEqual(self.vcf(prefix, "target")[1], called)
            self.assertIn("note: 2 samples in", self.stderr)
            self.assertIn("are not in the MADC (first: plate2_s1)", self.stderr)
            self.assertEqual(self.qc["samples"]["sample_list_samples_not_in_madc"], 2)
        self.call_madc(madc)
        self.assertEqual(self.qc["samples"]["sample_list_samples_not_in_madc"], 0)

    def test_ploidy_file_can_name_samples_that_are_left_out(self):
        madc = self.write_madc(self.SMALL_ROWS, self.SMALL_SAMPLES)
        ploidies = self.dir / "ploidy.tsv"
        ploidies.write_text("s1\t4\ns2\t4\ns3\t6\n")
        prefix = self.call_madc(madc, "--ploidy-file", ploidies, "--exclude-samples", self.sample_list("s1\n"))
        (record,) = self.vcf(prefix, "target")[2]
        self.assertEqual([sample["GT"].count("/") + 1 for sample in record["samples"]], [4, 6, 2])
        self.assertEqual(self.qc["samples"]["by_ploidy"], {"2": 1, "4": 1, "6": 1})
        self.assertEqual(self.qc["samples"]["ploidy_file_samples_not_in_madc"], 0)
        self.assertNotIn("not in the MADC", self.stderr)

    def test_sample_selection_errors(self):
        madc = self.write_madc(self.SMALL_ROWS, self.SMALL_SAMPLES)
        every_sample = str(self.sample_list("s1\ns2\ns3\ns4\n", "every.txt"))
        none_of_them = str(self.sample_list("t1\nt2\n", "none.txt"))
        empty = str(self.sample_list("", "empty.txt"))
        for options in (("--exclude-samples", every_sample), ("--samples", none_of_them), ("--samples", empty)):
            self.assertIn("No sample of the MADC is left to call", self.call_error(madc, *options), options)
        self.assertIn("Sample list not found", self.call_error(madc, "--samples", str(self.dir / "missing.txt")))
        both = self.call_error(madc, "--samples", every_sample, "--exclude-samples", none_of_them)
        self.assertIn("not allowed with argument", both)


@unittest.skipUnless(EXAMPLE.is_dir(), "example data not present")
class ExampleProjectCallTests(unittest.TestCase):
    """Genotypes called from the bundled example against its simulated truth."""

    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()
        out = Path(cls.temporary.name)
        tags, madc, cls.prefix = out / "reference_tags.csv", out / "demo_MADC.csv", out / "demo"
        run_madcats(["design", "--primers", EXAMPLE / "primers.csv", "--probe-design", EXAMPLE / "probe_design.tsv",
                     "--output", tags])
        run_madcats(["generate", "--fastq-dir", EXAMPLE / "fastq", "--reference-tags", tags,
                     "--sample-lookup", EXAMPLE / "sample_names.csv", "--jobs", "1", "--output", madc])
        run_madcats(["call", "--madc", madc, "--output-prefix", cls.prefix, "--vcf", "target", "all", "haplotype",
                     "--jobs", "1"])
        with open(EXAMPLE / "truth_haplotypes.csv", newline="") as handle:
            cls.truth_sequence = {
                (row["MarkerName"], row["Haplotype"]): row["TagSequence"] for row in csv.DictReader(handle)
            }
        with open(EXAMPLE / "truth_genotypes.csv", newline="") as handle:
            cls.truth_genotypes = list(csv.DictReader(handle))
        with open(madc, newline="") as handle:
            cls.category_of_sequence = {
                (row["CloneID"], row["AlleleSequence"]): row["AlleleID"].split("|")[1] for row in csv.DictReader(handle)
            }

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def called_genotypes(self, vcf_type):
        _, samples, records = read_vcf(str(self.prefix) + call.VCF_FILE_SUFFIX[vcf_type])
        return samples, {record["ID"]: record for record in records}

    def test_haplotype_genotypes_match_the_truth(self):
        samples, records = self.called_genotypes("haplotype")
        self.assertEqual(len(self.truth_genotypes), 96)
        for truth in self.truth_genotypes:
            record = records[truth["MarkerName"]]
            alleles = [record["REF"]] + record["ALT"]
            expected = sorted(
                alleles.index(self.truth_sequence[(truth["MarkerName"], haplotype)])
                for haplotype in truth["Genotype"].split("/")
            )
            called = record["samples"][samples.index(truth["Sample"])]["GT"]
            self.assertEqual(called, "/".join(map(str, expected)), msg=f"{truth['Sample']} {truth['MarkerName']}")

    def test_target_genotypes_match_the_truth(self):
        samples, records = self.called_genotypes("target")
        for truth in self.truth_genotypes:
            marker = truth["MarkerName"]
            # A haplotype carries the alternate target allele when its MADC row is Alt or AltMatch.
            expected = sorted(
                int(self.category_of_sequence[(marker, self.truth_sequence[(marker, haplotype)])].startswith("Alt"))
                for haplotype in truth["Genotype"].split("/")
            )
            called = records[marker]["samples"][samples.index(truth["Sample"])]["GT"]
            self.assertEqual(called, "/".join(map(str, expected)), msg=f"{truth['Sample']} {marker}")

    def test_all_vcf_adds_the_two_simulated_second_snps(self):
        _, records = self.called_genotypes("all")
        off_target = sorted(
            record_id for record_id, record in records.items() if "TARGET" not in record["INFO"].split(";")
        )
        self.assertEqual(off_target, ["Chr02_001257730_67", "Chr04_002318006_25"])
        self.assertEqual(len(records), 10)


if __name__ == "__main__":
    unittest.main()
