"""Shortcuts that save time or memory in ``generate`` must give the answer of the plain way.

Each test sets a shortcut beside the computation it stands in for, on made-up cases:

- an N tag compared with a sequence in stretches (``_n_tag_fits``), beside the base-by-base comparison;
- the gapped prescreen that stops at the first pass that settles the question, beside the full bound;
- ``_gapped_edits`` skipping the Alt tag when the Ref tag's bound is too far, beside both tags in full;
- ``PrimerIndex.match`` taking its search up from a stored state, beside a search from the first base
  and beside a primer-by-primer comparison;
- protection decided from the sequences that could pass (``_could_pass``), beside every sequence's evidence;
- partial reads added without copying a sample's tables, beside the tables built anew;
- ``finalize_counts`` letting the samples go as it denoises them, beside keeping them;
- a read pass that returns no quality tallies when no route reads them, beside one that does.
"""

import dataclasses
import random
import sys
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import madcats as mp            # noqa: E402

BAND = 10


def random_bases(rng, length, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(length))


def mutated(rng, sequence, edits, alphabet="ACGT"):
    """``sequence`` after ``edits`` random substitutions, insertions and deletions, at its own length."""
    bases = list(sequence)
    for _ in range(edits):
        at = rng.randrange(len(bases))
        kind = rng.choice("ssid")
        if kind == "s":
            bases[at] = rng.choice(alphabet)
        elif kind == "i":
            bases.insert(at, rng.choice(alphabet))
        elif len(bases) > 5:
            del bases[at]
    return ("".join(bases) + random_bases(rng, len(sequence)))[: len(sequence)]


def marker(index, ref, target, alt_base, left=20, name=None):
    return mp.Locus(index, name or f"m{index}", ref[:left], "", ref[target], alt_base, target, ref,
                    ref[:target] + alt_base + ref[target + 1:])


def sample_result(counts, quality=None, partial=None, partial_quality=None, name="s1"):
    return mp.SampleResult(mp.Sample(name, name, "unused", {}), dict(counts), dict(quality or {}), dict(partial or {}),
                           dict(partial_quality or {}), {})


class ModuleTests(unittest.TestCase):
    def test_the_module_under_test_is_the_repository_s(self):
        self.assertEqual(Path(mp.__file__).resolve().parent, REPO)


class NTagTests(unittest.TestCase):
    def test_stretches_between_the_ns_decide_as_the_base_by_base_comparison_does(self):
        rng = random.Random(11)
        fits = 0
        for _ in range(3000):
            sequence = random_bases(rng, rng.choice((20, 54, 81)))
            tag = list(sequence if rng.random() < 0.6 else mutated(rng, sequence, rng.randrange(1, 3)))
            for _ in range(rng.randrange(1, 4)):
                tag[rng.randrange(len(tag))] = "N"
            tag = "".join(tag)
            expected = mp.compatible_mismatches(tag, sequence, 0) == 0
            self.assertEqual(mp._n_tag_fits(tag.split("N"), sequence), expected, (tag, sequence))
            fits += expected
        self.assertGreater(fits, 500)

    def test_a_tag_with_another_ambiguity_code_goes_to_the_base_by_base_comparison(self):
        # R fits A and G: the stretches differ from the sequence, yet the tag fits it.
        # The Ref tag holds a C there, so the tag fits the one sequence only.
        ref = "ACGTACGTACGTACGTACGTAAAACCCCGGGGTTTTACGT"
        locus = marker(0, ref, 30, "A")
        concrete = ref[:9] + "A" + ref[10:]
        coded = ref[:9] + "R" + ref[10:20] + "N" + ref[21:]
        counts = {(0, concrete): 40, (0, coded): 3}
        quality = defaultdict(lambda: [0, 0, 0, 0])
        qc = Counter()
        mp.resolve_n_tags(counts, quality, [locus], qc)
        self.assertEqual(counts, {(0, concrete): 43})
        self.assertEqual(qc["reads_n_mapped"], 3)


class PrescreenTests(unittest.TestCase):
    def cases(self, seed, count):
        rng = random.Random(seed)
        for _ in range(count):
            length = rng.choice((41, 54, 81))
            ref = random_bases(rng, length)
            if rng.random() < 0.2:
                ref = ref[:7] + rng.choice("RYSWKM") + ref[8:]
            read = random_bases(rng, length) if rng.random() < 0.2 else mutated(rng, ref.translate(str.maketrans("RYSWKM", "ACCAGA")), rng.randrange(0, 9))
            yield rng, read, ref

    def test_stopping_at_the_first_pass_never_changes_the_side_of_the_budget(self):
        for rng, read, ref in self.cases(5, 3000):
            bound = mp.gapped_prescreen(read, ref, BAND)
            for enough in (0, 2, 5, 9, 16):
                quick = mp.gapped_prescreen(read, ref, BAND, enough)
                self.assertEqual(quick <= enough, bound <= enough, (read, ref, enough))
                self.assertGreaterEqual(quick, bound)

    def test_gapped_edits_is_the_same_with_the_alt_tag_skipped(self):
        def plain(tag, locus, budget):
            best = None
            for template in (locus.ref_tag, locus.alt_tag):
                if mp.gapped_prescreen(tag, template, BAND) > budget:
                    continue
                edits, substitutions, gap_bases, gap_events, _, _ = mp.gapped_stats(tag, template, BAND)
                if edits > budget or not mp.gapped_explanation_ok(substitutions, gap_bases, gap_events):
                    continue
                best = edits if best is None else min(best, edits)
            return best

        believed = 0
        skipped = Counter()     # Alt tags skipped, by how many bases the two tags are apart
        for rng, read, ref in self.cases(6, 3000):
            target = rng.randrange(25, len(ref) - 6)
            if ref[target] not in "ACGT":
                continue
            locus = marker(0, ref, target, rng.choice([b for b in "ACGT" if b != ref[target]]))
            design = rng.choice(("one base", "several bases", "deletion"))
            if design == "several bases":
                alt = list(locus.alt_tag)
                for at in rng.sample(range(target + 1, len(ref)), 5):
                    alt[at] = rng.choice([b for b in "ACGT" if b != alt[at]])
                locus = dataclasses.replace(locus, alt_tag="".join(alt))
            elif design == "deletion":
                locus = dataclasses.replace(locus, alt_tag=ref[:target] + ref[target + 3:] + random_bases(rng, 3))
            if rng.random() < 0.5:      # a read of the Alt haplotype: far from the Ref tag, near the Alt tag
                read = mutated(rng, locus.alt_tag.translate(str.maketrans("RYSWKM", "ACCAGA")), rng.randrange(1, 4))
            apart = mp._tags_apart(locus.ref_tag, locus.alt_tag)
            for budget in (4, len(ref) // 5):
                got = mp._gapped_edits(read, locus, budget, BAND)
                self.assertEqual(got, plain(read, locus, budget), (read, locus.ref_tag, locus.alt_tag, budget))
                believed += got is not None
                if mp.gapped_prescreen(read, locus.ref_tag, BAND) - apart > budget:
                    skipped["one base" if apart == 1 else "more"] += 1
        self.assertGreater(believed, 400)
        self.assertGreater(skipped["one base"], 50)
        self.assertGreater(skipped["more"], 50)

    def test_the_alt_tag_is_read_when_the_two_tags_are_several_bases_apart(self):
        # Six edits from the Ref tag is over a budget of four, but the tags are six bases apart:
        # the Alt tag may still fit, so it must not be skipped.
        ref = "ACGTTGCAAGCTTGACCGATAGGCTTACGGATCAGTTCGAC"
        alt = list(ref)
        for at in (20, 24, 28, 32, 35, 38):
            alt[at] = "A" if alt[at] != "A" else "C"
        alt = "".join(alt)
        locus = dataclasses.replace(marker(0, ref, 20, alt[20]), alt_tag=alt)
        read = alt[:10] + alt[11:] + "T"       # the Alt haplotype with one base deleted
        self.assertEqual(mp._tags_apart(ref, alt), 6)
        self.assertGreater(mp.gapped_prescreen(read, ref, BAND), 4 + 1)
        self.assertEqual(mp._gapped_edits(read, locus, 4, BAND), mp.gapped_stats(read, alt, BAND)[0])
        self.assertLessEqual(mp._gapped_edits(read, locus, 4, BAND), 2)


class PrimerMatchTests(unittest.TestCase):
    def panel(self, rng):
        loci = []
        stem = random_bases(rng, 14)
        for index in range(60):
            primer = (stem[: rng.randrange(6, 14)] if index % 3 == 0 else "") + random_bases(rng, rng.randrange(8, 20))
            if index % 10 == 0:
                primer = primer[:5] + "R" + primer[6:]
            tag = primer + random_bases(rng, 60 - len(primer))
            loci.append(mp.Locus(index, f"m{index}", primer, "", tag[45], "A" if tag[45] != "A" else "C", 45, tag,
                                 tag[:45] + ("A" if tag[45] != "A" else "C") + tag[46:]))
        loci.append(dataclasses.replace(loci[0], index=60, marker="nested", left_primer=loci[0].left_primer[:9]))
        return loci

    def reads(self, rng, loci, count):
        for _ in range(count):
            read = loci[rng.randrange(len(loci))].ref_tag
            if rng.random() < 0.5:
                read = mutated(rng, read, rng.randrange(1, 3), "ACGTN")
            if rng.random() < 0.2:
                read = read[: rng.randrange(1, 30)]      # shorter than a primer, or than the stored head
            yield read

    def test_a_search_taken_up_from_a_stored_state_finds_what_a_fresh_one_finds(self):
        rng = random.Random(3)
        loci = self.panel(rng)
        index = mp.PrimerIndex(loci)
        found = 0
        for read in self.reads(rng, loci, 4000):
            for budget in (0, 1):
                fresh = mp.PrimerIndex(loci).match(read, budget)
                self.assertEqual(index.match(read, budget), fresh, (read, budget))
                found += bool(fresh)
        self.assertGreater(found, 2000)
        self.assertEqual(index.match("", 1), [])

    def test_the_search_finds_the_primers_a_primer_by_primer_comparison_finds(self):
        def one_by_one(read, loci, budget):
            start = read[: max(len(locus.left_primer) for locus in loci)]
            found = []
            for locus in loci:
                primer = locus.left_primer
                if len(primer) > len(start):
                    continue
                apart = sum(
                    1 for expected, base in zip(primer, start)
                    if base != expected and base not in mp.IUPAC_BASES.get(expected, ())
                )
                if apart <= budget:
                    found.append(locus.index)
            return sorted(found)

        rng = random.Random(8)
        loci = self.panel(rng)
        index = mp.PrimerIndex(loci)
        found = 0
        for read in list(self.reads(rng, loci, 3000)) + [random_bases(rng, 60) for _ in range(500)]:
            for budget in (0, 1):
                expected = one_by_one(read, loci, budget)
                self.assertEqual(sorted(index.match(read, budget)), expected, (read, budget))
                found += bool(expected)
        self.assertGreater(found, 1500)

    def test_a_head_that_leads_to_no_primer_is_not_kept(self):
        rng = random.Random(9)
        loci = self.panel(rng)
        index = mp.PrimerIndex(loci)
        met = sum(bool(index.match(random_bases(rng, 60), 1)) for _ in range(2000))
        self.assertLess(met, 200)                       # a random read seldom starts with one of 60 primers
        self.assertLess(len(index._heads), 200)         # and the 2,000 heads are not all kept
        self.assertTrue(all(states or found for states, found in index._heads.values()))
        self.assertTrue(all(index.match(locus.ref_tag, 1) for locus in loci))

    def test_an_emptied_store_changes_no_answer(self):
        rng = random.Random(10)
        loci = self.panel(rng)
        reads = list(self.reads(rng, loci, 1500))
        roomy = mp.PrimerIndex(loci)
        expected = [roomy.match(read, 1) for read in reads]
        with mock.patch.object(mp, "PRIMER_MATCH_MEMO", 5):
            cramped = mp.PrimerIndex(loci)
            self.assertEqual([cramped.match(read, 1) for read in reads], expected)
            self.assertLessEqual(len(cramped._heads), 5)
        self.assertGreater(len(roomy._heads), 5)


class EvidenceTests(unittest.TestCase):
    RULES = (
        mp.EvidenceRule(1, 20, 0, 10, 2, 30, 0.0),      # the defaults
        mp.EvidenceRule(3, 20, 0, 10, 2, 0, 0.0),       # reproducibility only
        mp.EvidenceRule(1, 20, 0, 10, 0, 30, 0.0),      # depth only
        mp.EvidenceRule(1, 20, 0, 5, 2, 15, 0.10),      # with the supporting-frequency floor
        mp.EvidenceRule(1, 20, 4, 10, 2, 30, 0.0),      # the quality route as well: any sequence can pass
        mp.EvidenceRule(2, 20, 0, 0, 0, 0, 0.0),        # no route: the global count alone
        mp.EvidenceRule(1, 20, 0, 1, 1, 0, 0.0),        # one read in one sample is enough
    )

    def cohort(self, seed):
        rng = random.Random(seed)
        ref = random_bases(rng, 30)
        loci = [marker(0, ref, 20, "A" if ref[20] != "A" else "C", left=8)]
        sequences = [mutated(rng, ref, rng.randrange(1, 3)) for _ in range(25)]
        results = []
        for number in range(6):
            counts, quality = {}, {}
            for sequence in sequences:
                if rng.random() < 0.6:
                    reads = rng.choice((1, 1, 1, 2, 4, 9, 10, 12, 29, 30, 45))
                    counts[(0, sequence)] = reads
                    quality[(0, sequence)] = (reads, rng.randrange(reads + 1), 0, 0)
            results.append(sample_result(counts, quality, name=f"s{number}"))
        return loci, results

    def test_protection_from_the_sequences_that_could_pass_is_protection_from_all_of_them(self):
        some = 0
        for seed in range(40):
            loci, results = self.cohort(seed)
            for rule in self.RULES:
                evidence = mp.collect_evidence([r.counts for r in results], [r.quality_support for r in results], rule)
                expected = {loci[0].ref_tag, loci[0].alt_tag} | {
                    sequence for (_, sequence), values in evidence.items() if rule.evaluate(*values)[0]
                }
                self.assertEqual(mp.supported_sequences(results, loci, rule), {0: expected}, (seed, rule))
                some += len(expected) > 2
        self.assertGreater(some, 100)

    def test_a_sequence_left_out_is_one_that_fails(self):
        loci, results = self.cohort(1)
        rule = self.RULES[0]
        could = mp._could_pass([r.counts for r in results], rule)
        evidence = mp.collect_evidence([r.counts for r in results], [r.quality_support for r in results], rule)
        self.assertTrue(0 < len(could) < len(evidence))
        for key, values in evidence.items():
            if key not in could:
                self.assertFalse(rule.evaluate(*values)[0])
        self.assertIsNone(mp._could_pass([r.counts for r in results], self.RULES[4]))
        self.assertIsNone(mp._could_pass([r.counts for r in results], self.RULES[5]))
        self.assertIsNone(mp._could_pass([r.counts for r in results], self.RULES[6]))


class PartialReadTests(unittest.TestCase):
    def setUp(self):
        rng = random.Random(8)
        self.ref = random_bases(rng, 40)
        self.locus = marker(0, self.ref, 30, "A" if self.ref[30] != "A" else "C", left=10)
        self.rule = mp.EvidenceRule(1, 20, 0, 10, 2, 30, 0.0)
        ref, alt = self.locus.ref_tag, self.locus.alt_tag
        noise = ref[:15] + ("A" if ref[15] != "A" else "C") + ref[16:]
        self.full = {(0, ref): 50, (0, alt): 40, (0, noise): 1}
        self.quality = {(0, ref): (50, 48, 40, 0), (0, alt): (40, 40, 30, 0), (0, noise): (1, 1, 0, 0)}

    def test_a_sample_without_partial_reads_keeps_its_tables(self):
        results = [sample_result(self.full, self.quality, name=f"s{i}") for i in range(2)]
        updated, summary = mp.apply_partial_reads(results, [self.locus], "on", self.rule)
        for before, after in zip(results, updated):
            self.assertIs(after.counts, before.counts)
            self.assertIs(after.quality_support, before.quality_support)
        self.assertEqual(summary, {})

    def test_a_partial_read_lands_in_a_copy_and_adds_its_reads_and_tallies(self):
        ref, alt = self.locus.ref_tag, self.locus.alt_tag
        partial = {(0, alt[:35]): 7, (0, ref[:20]): 3, (0, "T" * 33): 2}     # assigned, ambiguous, unmapped
        partial_quality = {(0, alt[:35]): (7, 6, 0, 0)}
        results = [
            sample_result(self.full, self.quality, partial, partial_quality, name="s1"),
            sample_result({(0, ref): 60}, {(0, ref): (60, 60, 60, 0)}, {(0, alt[:36]): 4}, {(0, alt[:36]): (4, 4, 4, 1)}, name="s2"),
            sample_result(self.full, self.quality, name="s3"),
        ]
        kept = [dict(r.counts) for r in results], [dict(r.quality_support) for r in results]
        updated, summary = mp.apply_partial_reads(results, [self.locus], "on", self.rule)
        self.assertEqual(updated[0].counts, {**self.full, (0, alt): 47})
        self.assertEqual(updated[0].quality_support, {**self.quality, (0, alt): (47, 46, 30, 0)})
        # The Alt row is new to the second sample: it comes after the rows the sample had.
        self.assertEqual(list(updated[1].counts.items()), [((0, ref), 60), ((0, alt), 4)])
        self.assertEqual(updated[1].quality_support, {(0, ref): (60, 60, 60, 0), (0, alt): (4, 4, 4, 1)})
        self.assertEqual(summary, {"reads_assigned": 11, "reads_ambiguous": 3, "reads_unmapped": 2})
        self.assertEqual(updated[0].qc, {"partial_reads_assigned": 7, "partial_reads_ambiguous": 3, "partial_reads_unmapped": 2})
        # The samples handed in are as they were.
        self.assertEqual(([dict(r.counts) for r in results], [dict(r.quality_support) for r in results]), kept)
        self.assertIs(updated[2].counts, results[2].counts)


class ReleaseTests(unittest.TestCase):
    def cohort(self):
        rng = random.Random(21)
        ref = random_bases(rng, 40)
        locus = marker(0, ref, 30, "A" if ref[30] != "A" else "C", left=10)
        error = ref[:12] + ("A" if ref[12] != "A" else "C") + ref[13:]
        novel = ref[:22] + ("A" if ref[22] != "A" else "C") + ref[23:]
        results = [
            sample_result({(0, ref): 80, (0, locus.alt_tag): 60, (0, error): 2, (0, novel): 25},
                          {(0, ref): (80, 80, 70, 0), (0, error): (2, 1, 0, 0)}, name=f"s{i}")
            for i in range(4)
        ]
        return locus, results

    def test_letting_the_samples_go_changes_nothing_but_the_list_handed_in(self):
        rule = mp.EvidenceRule(1, 20, 0, 10, 2, 30, 0.0)
        denoise = mp.DenoiseSettings(1, 1, 2.0)
        locus, results = self.cohort()
        kept = mp.finalize_counts(results, [locus], denoise, rule, BAND)
        self.assertEqual(len([r for r in results if r is not None]), 4)
        handed_over = list(results)
        released = mp.finalize_counts(handed_over, [locus], denoise, rule, BAND, release=True)
        self.assertEqual(handed_over, [None] * 4)
        self.assertEqual([(r.counts, r.quality_support, r.qc) for r in released], [(r.counts, r.quality_support, r.qc) for r in kept])
        self.assertEqual(released[0].counts[(0, locus.ref_tag)], 82)     # the error's reads went to the Ref row

    def test_letting_the_samples_go_across_worker_processes_gives_the_same_samples(self):
        rule = mp.EvidenceRule(1, 20, 0, 10, 2, 30, 0.0)
        denoise = mp.DenoiseSettings(1, 1, 2.0)
        locus, results = self.cohort()
        kept = mp.finalize_counts(results, [locus], denoise, rule, BAND)
        handed_over = list(results)
        released = mp.finalize_counts(handed_over, [locus], denoise, rule, BAND, jobs=2, release=True)
        self.assertEqual(handed_over, [None] * 4)
        self.assertEqual([(r.sample.sample_id, r.counts, r.quality_support, r.qc) for r in released],
                         [(r.sample.sample_id, r.counts, r.quality_support, r.qc) for r in kept])


class QualityTallyTests(unittest.TestCase):
    def test_a_result_without_tallies_is_the_same_result_otherwise(self):
        import gzip
        import tempfile
        rng = random.Random(4)
        ref = random_bases(rng, 40)
        locus = marker(0, ref, 30, "A" if ref[30] != "A" else "C", left=10)
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s1.fastq.gz"
            with gzip.open(fastq, "wt") as handle:
                for number, sequence in enumerate([ref] * 12 + [locus.alt_tag] * 9 + [ref[:33]] * 3):
                    handle.write(f"@r{number}\n{sequence}\n+\n{'I' * len(sequence)}\n")
            settings = mp.AssignmentSettings(
                tag_length=40, max_offtarget_mismatches=8, primer_mismatches=1, gap_band=BAND, partial_min_length=31,
            )
            sample = mp.Sample("s1", "s1", str(fastq), {})
            with_tallies, without = (
                mp._assign_samples([sample], [locus], settings, None, 1, keep_quality=keep)[0] for keep in (True, False)
            )
            # A cache written by a run that reads no tallies serves a later run that does.
            cache = str(Path(directory) / "cache")
            written = mp._assign_samples([sample], [locus], settings, cache, 1, keep_quality=False)[0]
            reused = mp._assign_samples([sample], [locus], settings, cache, 1, keep_quality=True)[0]
        self.assertEqual((written.cache_hit, reused.cache_hit), (False, True))
        self.assertEqual((written.quality_support, written.partial_quality_support), ({}, {}))
        self.assertEqual((reused.quality_support, reused.partial_quality_support),
                         (with_tallies.quality_support, with_tallies.partial_quality_support))
        self.assertEqual((reused.counts, reused.partial_counts), (with_tallies.counts, with_tallies.partial_counts))
        self.assertEqual(with_tallies.quality_support[(0, ref)], (12, 12, 12, 12))
        self.assertEqual(with_tallies.partial_quality_support[(0, ref[:33])], (3, 3, 3, 3))
        self.assertEqual((without.quality_support, without.partial_quality_support), ({}, {}))
        self.assertEqual((without.counts, without.partial_counts, without.qc), (with_tallies.counts, with_tallies.partial_counts, with_tallies.qc))


if __name__ == "__main__":
    unittest.main()
