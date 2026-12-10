"""A mixed-length panel: markers whose tags differ in length.

Each marker's tag length comes from its tags in the reference-tag CSV (or
from a ``TagLength`` column of the probe design).  ``generate`` makes one
pass per tag length over each read, and each pass assigns the read exactly
as a single-length panel of that length would.  The reference for the whole
file is therefore one run per tag length: one run over the mixed panel must
write the same rows, whatever the markers share.
"""
import contextlib
import csv
import io
import json
import random
import tempfile
import unittest
from pathlib import Path

import madcats as mp

SHORT, LONG = 40, 60
PRIMER = 18
AMPLICON = 110
SAMPLES = ("s1", "s2", "s3")


def run_quietly(arguments):
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        return mp.main([str(argument) for argument in arguments])


def another_base(base):
    return "ACGT"[("ACGT".index(base) + 1) % 4]


def changed(sequence, offsets):
    for offset in offsets:
        sequence = sequence[:offset] + another_base(sequence[offset]) + sequence[offset + 1:]
    return sequence


def deleted(sequence, offset, size=2):
    return sequence[:offset] + sequence[offset + size:]


def table_rows(path):
    """The table's allele rows, each as written."""
    with open(path, newline="") as handle:
        return sorted(tuple(row) for row in csv.reader(handle) if row and "|" in row[0] and not row[0].startswith("*"))


def write_fastq(path, reads):
    with open(path, "w") as handle:
        for number, read in enumerate(reads):
            handle.write(f"@r{number}\n{read}\n+\n{'I' * len(read)}\n")


def marker(index, name, sequence, length, position, group=""):
    ref_tag = sequence[:length]
    alt_tag = changed(ref_tag, [position])
    return mp.Locus(index, name, ref_tag[:PRIMER], "", ref_tag[position], alt_tag[position], position, ref_tag, alt_tag,
                    locus_group=group)


class Panel:
    """Unrelated markers of both lengths, plus every case where markers of two lengths meet.

    - ``same40``/``same60``: one amplicon read at both lengths (the short tag is the start of the long one).
    - ``para40``/``para60``: two loci six bases apart under one primer, one at each length.
    - ``tie40a``/``tie40b`` and ``far60``: two short markers that a read fits equally, and a long marker under
      the same primer that the read also fits.
    - ``tile40a``/``tile40b``: tiles of one short amplicon; ``group60a``/``group60b`` declare LocusGroups named
      after them, which must not change how the short tiles link.
    """

    def __init__(self, seed=17):
        rng = random.Random(seed)
        draw = lambda: "".join(rng.choice("ACGT") for _ in range(AMPLICON))
        self.loci, self.sources = [], {}

        def add(name, sequence, length, position, group=""):
            self.loci.append(marker(len(self.loci), name, sequence, length, position, group))
            self.sources[name] = sequence

        for number in range(3):
            add(f"plain40_{number}", draw(), SHORT, 25 + number)
            add(f"plain60_{number}", draw(), LONG, 40 + number)
        same = draw()
        add("same40", same, SHORT, 25)
        add("same60", same, LONG, 50)
        para = draw()
        add("para40", para, SHORT, 30)
        add("para60", changed(para, (20, 23, 33, 36, 45, 55)), LONG, 50)
        tie = draw()
        add("tie40a", tie, SHORT, 25)
        add("tie40b", changed(tie, (30, 35)), SHORT, 25)
        add("far60", changed(tie, (19, 21, 26, 28, 37, 39, 42, 44, 46, 48)), LONG, 50)
        tile = draw()
        add("tile40a", tile, SHORT, 22)
        add("tile40b", tile, SHORT, 33)
        add("group60a", draw(), LONG, 45, group="tile40a")
        add("group60b", draw(), LONG, 47, group="tile40b")

    def reads(self, rng):
        """One sample's reads: each locus at full length, between the lengths, and with an indel."""
        reads = []
        for locus in self.loci:
            source = self.sources[locus.marker]
            alt = changed(source, [locus.variant_pos])
            reads += [source] * 30 + [alt] * 20 + [changed(source, [19])] * 15
            reads += [source[:55]] * 8 + [deleted(source, locus.variant_pos + 8)] * 12
        tie = self.sources["tie40a"]
        reads += [changed(tie, (30,))] * 25   # one mismatch from each tie marker, within the far marker's limit
        rng.shuffle(reads)
        return reads

    def write(self, directory, loci=None, name="tags.csv"):
        path = Path(directory) / name
        chosen = self.loci if loci is None else loci
        mp.write_reference_tags(path, [mp.dataclasses.replace(locus, index=index) for index, locus in enumerate(chosen)])
        return path


class MixedPanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.TemporaryDirectory()
        cls.root = Path(cls.directory.name)
        cls.panel = Panel()
        cls.fastq = cls.root / "fastq"
        cls.fastq.mkdir()
        rng = random.Random(11)
        for sample in SAMPLES:
            write_fastq(cls.fastq / f"{sample}.fastq", cls.panel.reads(rng))
        cls.tags = cls.panel.write(cls.root)
        cls.parts = {
            length: cls.panel.write(cls.root, [locus for locus in cls.panel.loci if len(locus.ref_tag) == length], f"tags_{length}.csv")
            for length in (SHORT, LONG)
        }

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def generate(self, name, tags, *options):
        output = self.root / f"{name}.csv"
        self.assertEqual(run_quietly(["generate", "--fastq-dir", self.fastq, "--reference-tags", tags, "--jobs", 1,
                                      "--output", output, *options]), 0)
        return output

    def test_one_run_writes_what_a_run_per_length_writes(self):
        for options in ([], ["--remove-primers", "on"], ["--gapped-rescue", "off"], ["--tile-groups", "off"]):
            with self.subTest(options=options):
                name = "_".join(options).replace("-", "") or "default"
                mixed = table_rows(self.generate(f"mixed_{name}", self.tags, *options))
                split = sorted(
                    table_rows(self.generate(f"only{SHORT}_{name}", self.parts[SHORT], "--tag-length", SHORT, *options))
                    + table_rows(self.generate(f"only{LONG}_{name}", self.parts[LONG], "--tag-length", LONG, *options))
                )
                self.assertEqual(mixed, split)
                self.assertGreater(len(mixed), 3 * len(self.panel.loci))

    def test_the_cases_where_two_lengths_meet(self):
        rows = table_rows(self.generate("cases", self.tags))
        reads = {}
        for row in rows:
            name = row[1]
            reads[name] = reads.get(name, 0) + sum(int(value) for value in row[16:])
        # Both markers of one amplicon get its reads, and so do both loci under one primer.
        for name in ("same40", "same60", "para40", "para60", "far60", "tile40a", "tile40b"):
            self.assertGreater(reads[name], 0, name)
        # The two short markers that a read fits equally lose it, as in a short-only run; the long one keeps it.
        far = sum(int(value) for row in rows if row[1] == "far60" for value in row[16:])
        self.assertGreaterEqual(far, 25 * len(SAMPLES))

    def test_qc_counts_each_read_once_and_the_ledger_balances(self):
        output = self.generate("qc", self.tags)
        with open(str(output) + ".qc.json") as handle:
            qc = json.load(handle)
        ledger = qc["read_accounting"]
        self.assertGreater(ledger["reads_multiple_tag_lengths"], 0)
        self.assertGreater(ledger["cross_length_extra_credits_full_length"], 0)
        self.assertGreater(ledger["cross_length_extra_credits_partial"], 0)
        self.assertEqual(
            ledger["reads_in_final_count_table"],
            ledger["reads_assigned_full_length"] + ledger["tile_extra_credits_full_length"]
            + ledger["cross_length_extra_credits_full_length"] - ledger["reads_n_dropped"]
            + ledger["partial_reads_added_to_counts"],
        )
        sample = qc["sample_qc"][0]
        kinds = ("reads_assigned", "reads_partial", "reads_no_primer", "reads_too_short", "reads_offtarget",
                 "reads_ambiguous", "reads_partial_no_primer", "reads_partial_offtarget", "reads_partial_ambiguous")
        self.assertEqual(sum(sample.get(kind, 0) for kind in kinds), sample["reads_total"])
        mixed = qc["mixed_tag_lengths"]
        self.assertEqual(mixed["markers_by_tag_length"], {str(SHORT): 9, str(LONG): 8})
        pairs = {(pair["shorter"], pair["longer"]): pair for pair in mixed["shared_read_pairs"]}
        self.assertEqual(pairs[("same40", "same60")]["relation"], "same_start")
        self.assertEqual(pairs[("para40", "para60")]["relation"], "different_start")
        self.assertEqual(pairs[("tie40a", "far60")]["relation"], "different_start")
        self.assertNotIn(("tile40a", "group60a"), pairs)   # declared together, but they share no reads
        for pair in pairs.values():   # read-pass counts on both sides, so no pair shares more than a marker has
            self.assertLessEqual(pair["shared_reads"], min(pair["shorter_reads"], pair["longer_reads"]))
            self.assertLessEqual(pair["shared_partial_reads"], pair["shorter_reads"] + pair["shorter_partial_reads"])
            self.assertLessEqual(pair["shared_partial_reads"], pair["longer_reads"] + pair["longer_partial_reads"])
        same = pairs[("same40", "same60")]
        self.assertGreater(same["shared_partial_reads"], 0)   # the 55 base reads: full at 40 bp, partial at 60 bp
        self.assertGreater(same["shorter_reads"], same["shared_reads"])
        # A run from the cache reports the same pairs and the same ledger.
        cached = [self.generate(f"cached_{attempt}", self.tags, "--cache-dir", self.root / "cache") for attempt in (1, 2)]
        reports = []
        for path in cached:
            with open(str(path) + ".qc.json") as handle:
                reports.append(json.load(handle))
        self.assertEqual(reports[0]["mixed_tag_lengths"], reports[1]["mixed_tag_lengths"])
        self.assertEqual(reports[0]["mixed_tag_lengths"], mixed)
        self.assertEqual(reports[0]["read_accounting"], reports[1]["read_accounting"])

    def test_the_run_records_both_lengths(self):
        with open(str(self.generate("record", self.tags)) + ".qc.json") as handle:
            parameters = json.load(handle)["parameters"]
        self.assertEqual(parameters["tag_length"], [SHORT, LONG])
        self.assertEqual(parameters["maximum_offtarget_mismatches"], [8, 12])
        self.assertEqual(parameters["minimum_partial_length"], [SHORT - 9, LONG - 9])
        args = mp.build_parser().parse_args(["generate", "--fastq-dir", "f", "--reference-tags", "t", "--output", "o"])
        with contextlib.redirect_stderr(io.StringIO()) as said:
            mp._resolve_generate_defaults(args, self.panel.loci)
        self.assertIn(f"mixed-length panel with 9 markers of {SHORT} bp, 8 markers of {LONG} bp", said.getvalue())
        provenance = mp._generate_provenance(args)
        self.assertIn(f" tag_length={SHORT}/{LONG} ", provenance)
        self.assertIn(f" min_partial_length={SHORT - 9}/{LONG - 9}", provenance)
        # A --min-partial-length the user gives applies to every length and is recorded once.
        stated = mp.build_parser().parse_args(["generate", "--fastq-dir", "f", "--reference-tags", "t", "--output", "o",
                                               "--min-partial-length", "45"])
        with contextlib.redirect_stderr(io.StringIO()) as said:
            mp._resolve_generate_defaults(stated, self.panel.loci)
        self.assertIn(f"--min-partial-length 45 turns partial reads off for the {SHORT} bp markers", said.getvalue())
        self.assertIn(" min_partial_length=45 ", mp._generate_provenance(stated))
        self.assertEqual([rule[2] for rule in mp._assignment_settings(stated).length_rules], [45, 45])

    def test_pairs_are_the_same_from_the_cache_with_partial_reads_toggled_and_with_two_workers(self):
        def pairs_of(name, *options):
            with open(str(self.generate(name, self.tags, *options)) + ".qc.json") as handle:
                return json.load(handle)["mixed_tag_lengths"]["shared_read_pairs"]
        cache = ["--cache-dir", self.root / "toggle_cache"]
        fresh = pairs_of("toggle_fresh")
        self.assertEqual(pairs_of("toggle_cached", *cache), fresh)
        self.assertEqual(pairs_of("toggle_cached_again", *cache), fresh)
        off = pairs_of("toggle_off", *cache, "--partial-read-mode", "off")
        self.assertTrue(off and all("shared_partial_reads" not in pair and pair["shared_reads"] > 0 for pair in off))
        self.assertEqual(off, [{key: value for key, value in pair.items() if "partial" not in key} for pair in fresh if pair["shared_reads"]])
        self.assertEqual(pairs_of("toggle_on", *cache), fresh)
        self.assertEqual(pairs_of("two_workers", "--jobs", 2), fresh)

    def test_the_dart_preamble_still_starts_with_a_star(self):
        output = self.generate("preamble", self.tags, "--dart-preamble")
        with open(output) as handle:
            first = handle.readline()
        self.assertTrue(first.startswith(f"* MADCATS v{mp.__version__} "), first[:40])
        self.assertIn(f" tag_length={SHORT}/{LONG} ", first)

    def test_a_tag_length_given_must_fit_every_marker(self):
        args = mp.build_parser().parse_args([
            "generate", "--fastq-dir", str(self.fastq), "--reference-tags", str(self.tags), "--tag-length", str(SHORT), "--output", "x.csv",
        ])
        with self.assertRaisesRegex(mp.MadcError, f"8 of 17 markers .* do not have {SHORT}-bp tags .* omit --tag-length"):
            mp._define_panel(args)

    def test_a_single_length_panel_keeps_its_settings_cache_key_and_first_line(self):
        short = [locus for locus in self.panel.loci if len(locus.ref_tag) == SHORT]
        for stated in ([], ["--tag-length", str(SHORT)]):
            args = mp.build_parser().parse_args(["generate", "--fastq-dir", "f", "--reference-tags", "t", "--output", "o", *stated])
            mp._resolve_generate_defaults(args, short)
            settings = mp._assignment_settings(args)
            self.assertEqual((settings.tag_length, settings.max_offtarget_mismatches, settings.partial_min_length), (SHORT, 8, SHORT - 9))
            self.assertEqual(settings.length_rules, ())
            self.assertNotIn("tag_lengths", settings.cache_arguments())
            self.assertNotIn("mixed_cache_format", settings.cache_arguments())
            self.assertIn(f" tag_length={SHORT} ", mp._generate_provenance(args))
        mixed = mp.build_parser().parse_args(["generate", "--fastq-dir", "f", "--reference-tags", "t", "--output", "o"])
        with contextlib.redirect_stderr(io.StringIO()):
            mp._resolve_generate_defaults(mixed, self.panel.loci)
        settings = mp._assignment_settings(mixed)
        self.assertEqual(settings.length_rules, ((SHORT, 8, SHORT - 9), (LONG, 12, LONG - 9)))
        self.assertEqual(settings.cache_arguments()["tag_lengths"], [[SHORT, 8, SHORT - 9], [LONG, 12, LONG - 9]])
        self.assertEqual(settings.cache_arguments()["mixed_cache_format"], mp.MIXED_CACHE_FORMAT)


class ReadPassTests(unittest.TestCase):
    """One sample through the read pass of a panel of 40 and 60 bp tags: each case a single run per length decides alike."""

    SETTINGS = mp.AssignmentSettings(
        tag_length=LONG, max_offtarget_mismatches=12, primer_mismatches=1, partial_min_length=LONG - 9, gap_band=0,
        length_rules=((SHORT, 8, SHORT - 9), (LONG, 12, LONG - 9)),
    )

    def setUp(self):
        rng = random.Random(23)
        self.base = "".join(rng.choice("ACGT") for _ in range(AMPLICON))

    def run_sample(self, reads, loci, settings=None):
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s.fastq"
            write_fastq(fastq, reads)
            sample = mp.Sample("s", "s", str(fastq), {})
            return mp.process_sample(sample, loci, mp.PrimerIndex(loci), settings or self.SETTINGS)

    def counted(self, result):
        return {key[0]: value for key, value in result.counts.items()}, {key[0]: value for key, value in result.partial_counts.items()}

    def test_the_mismatch_limit_grows_with_the_tag(self):
        # Nine substitutions: one more than a 40 bp tag allows at 80% identity, three fewer than a 60 bp tag allows.
        other = changed(self.base, [3, 5])   # another locus, with its own primer
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", other, LONG, 50)]
        spots = (19, 20, 21, 22, 23, 32, 33, 34, 35)
        result = self.run_sample([changed(self.base, spots)] * 3 + [changed(other, spots)] * 3, loci)
        self.assertEqual(self.counted(result)[0], {1: 3})
        self.assertEqual((result.qc["reads_assigned"], result.qc["reads_offtarget"]), (3, 3))

    def test_a_read_between_the_lengths_is_full_for_the_short_marker_and_partial_for_the_long_one(self):
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", self.base, LONG, 50)]
        result = self.run_sample([self.base[:55]] * 4 + [self.base[:45]] * 2, loci)
        self.assertEqual(self.counted(result), ({0: 6}, {1: 4}))
        self.assertEqual(result.qc["reads_assigned"], 6)
        self.assertEqual(result.qc["partial_cross_length_extra_credits"], 4)
        self.assertEqual(result.qc["reads_multiple_tag_lengths"], 4)
        self.assertNotIn("reads_partial", result.qc)   # each read counts once, under its full-length credit

    def test_a_read_no_length_takes_is_counted_under_the_reason_a_run_of_its_own_length_gives(self):
        # Reads of the long locus that are too short for it: the short pass finds no primer of its own
        # length, and the long pass finds them too short.  A long-only run calls them too short.
        other = changed(self.base, [3, 5])   # the short marker's own primer, two bases from the long one's
        loci = [marker(0, "short", other, SHORT, 25), marker(1, "long", self.base, LONG, 50)]
        junk = "".join(random.Random(8).choice("ACGT") for _ in range(50))
        result = self.run_sample([self.base[:50]] * 3 + [self.base[:35]] * 2 + [junk] * 4, loci)
        self.assertEqual(result.qc["reads_too_short"], 5)
        self.assertEqual(result.qc["reads_no_primer"], 4)   # a read with no panel primer at all
        self.assertNotIn("reads_partial_no_primer", result.qc)

    def test_a_read_taken_through_a_gap_at_any_length_counts_as_gapped(self):
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", self.base, LONG, 55)]
        read = self.base[:41] + self.base[43:]   # a 2 base deletion just past the short tag
        self.assertGreater(mp.tag_mismatches(read[:LONG], loci[1].ref_tag), 12)   # too many substitutions without the gap
        gapped = mp.dataclasses.replace(self.SETTINGS, gap_band=10)
        result = self.run_sample([read] * 4, loci, gapped)
        self.assertEqual(self.counted(result)[0], {0: 4, 1: 4})
        self.assertEqual(result.qc["reads_assigned_gapped"], 4)

    def test_a_tie_at_one_length_is_not_settled_by_another(self):
        loci = [marker(0, "a", self.base, SHORT, 25), marker(1, "b", changed(self.base, (30, 35)), SHORT, 25),
                marker(2, "far", changed(self.base, (19, 21, 26, 28, 37, 39, 42, 44, 46, 48)), LONG, 50)]
        result = self.run_sample([changed(self.base, (30,))] * 5, loci)
        self.assertEqual(self.counted(result)[0], {2: 5})
        self.assertNotIn("cross_length_extra_credits", result.qc)

    def test_a_tile_family_and_a_marker_of_another_length_both_keep_the_read(self):
        loci = [marker(0, "short", changed(self.base, [30]), SHORT, 25),
                marker(1, "tileA", self.base, LONG, 50), marker(2, "tileB", self.base, LONG, 52)]
        families = mp.tile_families(loci, "auto")
        self.assertEqual(families, ((1, 2),))
        result = self.run_sample([self.base] * 5, loci, mp.dataclasses.replace(self.SETTINGS, tile_families=families))
        self.assertEqual(self.counted(result)[0], {0: 5, 1: 5, 2: 5})
        self.assertEqual((result.qc["reads_assigned"], result.qc["tile_extra_credits"], result.qc["cross_length_extra_credits"]), (5, 5, 5))

    def test_a_partial_read_counts_for_each_length_that_takes_it(self):
        loci = [marker(0, "sixty", self.base, LONG, 50),
                marker(1, "eighty", changed(self.base, (20, 24, 28, 32, 36, 44)), 80, 52)]
        # A --min-partial-length of 46 lets a 55-base read be partial for both lengths.
        settings = mp.dataclasses.replace(self.SETTINGS, length_rules=((LONG, 12, 46), (80, 16, 46)))
        result = self.run_sample([self.base[:55]] * 3, loci, settings)
        self.assertEqual(self.counted(result)[1], {0: 3, 1: 3})
        self.assertEqual((result.qc["reads_partial"], result.qc["partial_cross_length_extra_credits"]), (3, 3))

    def test_a_primer_longer_than_the_short_tag_is_still_found(self):
        loci = [marker(0, "short", changed(self.base, [2, 4, 6]), SHORT, 25),
                mp.dataclasses.replace(marker(1, "long", self.base, LONG, 50), left_primer=self.base[:45])]
        result = self.run_sample([self.base[:55]] * 5, loci)
        self.assertEqual(self.counted(result)[1], {1: 5})

    def test_a_marker_of_another_length_does_not_change_how_tiles_link(self):
        rng = random.Random(5)
        draw = lambda: "".join(rng.choice("ACGT") for _ in range(AMPLICON))
        tile = draw()
        short = [marker(0, "A40", tile, SHORT, 22), marker(1, "C40", tile, SHORT, 33)]
        long = [marker(2, "B60", draw(), LONG, 45, group="A40"), marker(3, "D60", draw(), LONG, 47, group="C40")]
        self.assertEqual(mp.tile_families(short, "auto"), ((0, 1),))
        self.assertEqual(mp.tile_families(short + long, "auto"), ((0, 1),))


class SharedReadTests(unittest.TestCase):
    """The pairs a run reports are the pairs that accepted the same reads, whatever the panel predicts."""

    def setUp(self):
        rng = random.Random(9)
        self.base = "".join(rng.choice("ACGT") for _ in range(AMPLICON))

    def run_sample(self, reads, loci):
        settings = ReadPassTests.SETTINGS
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s.fastq"
            write_fastq(fastq, reads)
            result = mp.process_sample(mp.Sample("s", "s", str(fastq), {}), loci, mp.PrimerIndex(loci), settings)
        return mp.shared_read_pairs([result], loci)

    def test_the_relation_of_two_markers(self):
        short = marker(0, "short", self.base, SHORT, 25)
        self.assertEqual(mp.cross_length_relation(short, marker(1, "long", self.base, LONG, 50)), "same_start")
        self.assertEqual(mp.cross_length_relation(short, marker(1, "long", self.base, LONG, 50, group="short")), "declared_group")
        self.assertEqual(mp.cross_length_relation(short, marker(1, "long", changed(self.base, (30,)), LONG, 50)), "different_start")

    def test_reads_of_the_long_markers_alt_allele_are_counted(self):
        # Nine differences from the short tag on the long Ref allele, eight on its Alt allele: only Alt reads reach both.
        long_ref = changed(self.base, (19, 20, 21, 22, 23, 26, 27, 28, 30))
        long_alt = long_ref[:30] + self.base[30] + long_ref[31:]
        loci = [marker(0, "short", self.base, SHORT, 25),
                mp.Locus(1, "long", long_ref[:PRIMER], "", long_ref[30], self.base[30], 30, long_ref[:LONG], long_alt[:LONG])]
        pairs = self.run_sample([long_ref] * 6 + [long_alt] * 4, loci)
        self.assertEqual([(pair["shorter"], pair["longer"], pair["relation"], pair["shared_reads"]) for pair in pairs],
                         [("short", "long", "different_start", 4)])

    def test_reads_of_the_short_locus_counted_by_the_long_marker(self):
        # Nine differences over the short tag: over the short limit of 8, within the long limit of 12.
        long = changed(self.base, (19, 20, 21, 22, 23, 27, 29, 31, 33))
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", long, LONG, 50)]
        reads = [self.base[:40] + long[40:]] * 5   # the short locus, reading on as the long one does past 40 bp
        self.assertEqual([pair["shared_reads"] for pair in self.run_sample(reads, loci)], [5])

    def test_degenerate_primers_that_accept_one_read(self):
        read = "AAAAAA" + self.base[6:]
        short = mp.dataclasses.replace(marker(0, "short", "AAARRR" + self.base[6:], SHORT, 25))
        long = mp.dataclasses.replace(marker(1, "long", "AAAWWW" + self.base[6:], LONG, 50))
        pairs = self.run_sample([read] * 3, [short, long])
        self.assertEqual([(pair["shared_reads"], pair["relation"]) for pair in pairs], [(3, "same_start")])

    def test_reads_with_an_n_count_on_both_sides_of_a_pair(self):
        # Forty of 45 reads carry an N at the long marker's target.  The read pass credits them to both markers
        # (the N is a mismatch), and both sides of the pair are counted there, before N reads are resolved.
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", self.base, LONG, 50)]
        n_read = self.base[:50] + "N" + self.base[51:]
        pairs = self.run_sample([self.base] * 5 + [n_read] * 40, loci)
        self.assertEqual([(pair["shared_reads"], pair["shorter_reads"], pair["longer_reads"]) for pair in pairs], [(45, 45, 45)])

    def test_marker_totals_include_the_samples_where_the_pair_shared_nothing(self):
        # Sample 1: ten full-length reads both markers accept.  Sample 2: ninety 35 base reads only the short marker takes.
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", self.base, LONG, 50)]
        settings = ReadPassTests.SETTINGS
        results = []
        with tempfile.TemporaryDirectory() as directory:
            for name, reads in (("s1", [self.base] * 10), ("s2", [self.base[:SHORT]] * 90)):
                fastq = Path(directory) / f"{name}.fastq"
                write_fastq(fastq, reads)
                cache = Path(directory) / f"{name}.json.gz"
                mp.process_sample(mp.Sample(name, name, str(fastq), {}), loci, mp.PrimerIndex(loci), settings, cache_path=cache)
                results.append(mp.process_sample(mp.Sample(name, name, str(fastq), {}), loci, mp.PrimerIndex(loci), settings, cache_path=cache))
        self.assertTrue(all(result.cache_hit for result in results))
        self.assertEqual(results[1].shared_reads, {})
        self.assertEqual(results[1].marker_credits, {0: [90, 0]})
        self.assertEqual([(pair["shared_reads"], pair["shorter_reads"], pair["longer_reads"]) for pair in mp.shared_read_pairs(results, loci)],
                         [(10, 100, 10)])

    def test_a_result_without_marker_credits_does_not_stop_the_report(self):
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", self.base, LONG, 50)]
        result = mp.SampleResult(mp.Sample("s", "s", "s.fastq", {}), {}, {}, {}, {}, {}, shared_reads={(0, 1): [3, 0]})
        self.assertEqual([(pair["shared_reads"], pair["shorter_reads"]) for pair in mp.shared_read_pairs([result], loci)], [(3, 0)])

    def test_pairs_that_shared_only_partial_reads(self):
        loci = [marker(0, "short", self.base, SHORT, 25), marker(1, "long", self.base, LONG, 50)]
        pairs = self.run_sample([self.base[:55]] * 10, loci)
        self.assertEqual([(pair["shared_reads"], pair["shared_partial_reads"], pair["longer_partial_reads"]) for pair in pairs], [(0, 10, 10)])
        with contextlib.redirect_stderr(io.StringIO()) as said:
            mp._report_shared_read_pairs(pairs)
        self.assertIn("short+long (0 full, 10 partial)", said.getvalue())
        self.assertIn("Partial credits count only if the partial-read stage accepts them", said.getvalue())
        # With partial reads off, a pair that shared only partial reads is not reported.
        settings = ReadPassTests.SETTINGS
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s.fastq"
            write_fastq(fastq, [self.base[:55]] * 10)
            result = mp.process_sample(mp.Sample("s", "s", str(fastq), {}), loci, mp.PrimerIndex(loci), settings)
        self.assertEqual(mp.shared_read_pairs([result], loci, partial_reads=False), [])

    def test_three_lengths_and_tiles_give_one_count_per_pair_and_read(self):
        loci = [marker(0, "s40", self.base, SHORT, 25), marker(1, "t60a", self.base, LONG, 50), marker(2, "t60b", self.base, LONG, 52),
                marker(3, "l80", self.base, 80, 70)]
        families = mp.tile_families(loci, "auto")
        self.assertEqual(families, ((1, 2),))
        settings = mp.AssignmentSettings(tag_length=80, max_offtarget_mismatches=16, primer_mismatches=1, partial_min_length=71, gap_band=0,
                                         tile_families=families, length_rules=((SHORT, 8, 31), (LONG, 12, 51), (80, 16, 71)))
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s.fastq"
            write_fastq(fastq, [self.base] * 5)
            result = mp.process_sample(mp.Sample("s", "s", str(fastq), {}), loci, mp.PrimerIndex(loci), settings)
        pairs = {(pair["shorter"], pair["longer"]): pair["shared_reads"] for pair in mp.shared_read_pairs([result], loci)}
        self.assertEqual(pairs, {("s40", "t60a"): 5, ("s40", "t60b"): 5, ("s40", "l80"): 5, ("t60a", "l80"): 5, ("t60b", "l80"): 5})
        self.assertEqual((result.qc["reads_assigned"], result.qc["reads_multiple_tag_lengths"], result.qc["cross_length_extra_credits"],
                          result.qc["tile_extra_credits"]), (5, 5, 10, 5))

    def test_a_single_length_panel_reports_nothing_and_keeps_no_pairs_in_its_cache(self):
        loci = [marker(0, "a", self.base, SHORT, 25), marker(1, "b", changed(self.base, (3, 5)), SHORT, 25)]
        settings = mp.AssignmentSettings(tag_length=SHORT, max_offtarget_mismatches=8, primer_mismatches=1,
                                         partial_min_length=SHORT - 9, gap_band=0)
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s.fastq"
            write_fastq(fastq, [self.base] * 4)
            cache = Path(directory) / "s.json.gz"
            result = mp.process_sample(mp.Sample("s", "s", str(fastq), {}), loci, mp.PrimerIndex(loci), settings, cache_path=cache)
            self.assertEqual(result.shared_reads, {})
            import gzip
            with gzip.open(cache, "rt") as handle:
                self.assertNotIn("shared_reads", json.load(handle))


class RightPrimerTests(unittest.TestCase):
    """--remove-primers on a mixed-length panel infers one amplicon length per tag length."""

    def test_each_tag_length_finds_its_own_amplicon_length(self):
        rng = random.Random(31)
        draw = lambda size: "".join(rng.choice("ACGT") for _ in range(size))
        complement = {"A": "T", "C": "G", "G": "C", "T": "A"}
        loci, reads = [], []
        for length, amplicon, position in ((SHORT, 45, 22), (LONG, 70, 30)):
            for _ in range(25):
                right = draw(18)
                sequence = draw(PRIMER) + draw(amplicon - 2 * PRIMER) + right
                tag = sequence[:length]
                alt = tag[:position] + another_base(tag[position]) + tag[position + 1:]
                loci.append(mp.Locus(len(loci), f"m{len(loci)}_{length}", tag[:PRIMER], "".join(complement[b] for b in reversed(right)),
                                     tag[position], alt[position], position, tag, alt))
                tail = draw(30)
                reads += [sequence + tail] * 12 + [sequence[:position] + alt[position] + sequence[position + 1:] + tail] * 8
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "fastq").mkdir()
            for sample in SAMPLES:
                write_fastq(root / "fastq" / f"{sample}.fastq", reads)
            tables = {}
            for name, subset in (("mixed", loci), (str(SHORT), loci[:25]), (str(LONG), loci[25:])):
                tags = root / f"{name}.csv"
                mp.write_reference_tags(tags, [mp.dataclasses.replace(locus, index=i) for i, locus in enumerate(subset)])
                output = root / f"{name}.out.csv"
                self.assertEqual(run_quietly(["generate", "--fastq-dir", root / "fastq", "--reference-tags", tags, "--jobs", 1,
                                              "--remove-primers", "on", "--output", output]), 0)
                tables[name] = output
            self.assertEqual(table_rows(tables["mixed"]), sorted(table_rows(tables[str(SHORT)]) + table_rows(tables[str(LONG)])))
            with open(str(tables["mixed"]) + ".qc.json") as handle:
                removal = json.load(handle)["output_summary"]["primer_removal"]
            self.assertEqual(removal["amplicon_length"], {str(SHORT): 45, str(LONG): 70})
            self.assertGreater(removal["rows_right_primer_removed"], 0)


class DesignTests(unittest.TestCase):
    def test_the_probe_design_can_state_a_markers_tag_length(self):
        rng = random.Random(3)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            primers, designs = root / "primers.csv", root / "designs.tsv"
            sequences = ["".join(rng.choice("ACGT") for _ in range(90)) for _ in range(3)]
            with primers.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["MarkerName", "LeftPrimerSequence", "RightPrimerSequence", "VariantRef", "VariantAlt", "VariantPositionInTagSequence"])
                for index, sequence in enumerate(sequences):
                    writer.writerow([f"m{index}", sequence[:PRIMER], "", sequence[25], another_base(sequence[25]), 26])
            with designs.open("w", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t")
                writer.writerow(["MarkerName", "TargetSequence", "TagLength"])
                for index, (sequence, stated) in enumerate(zip(sequences, ("", str(LONG), str(SHORT)))):
                    writer.writerow([f"m{index}", f"{sequence[:25]}[{sequence[25]}/{another_base(sequence[25])}]{sequence[26:]}", stated])
            loci = mp.build_panel(primers, designs, 50)
            self.assertEqual([len(locus.ref_tag) for locus in loci], [50, LONG, SHORT])
            self.assertEqual(mp._tag_length_note(loci, 50),
                             f" (1 of {SHORT} bp, 1 of 50 bp, 1 of {LONG} bp; 2 markers take their TagLength from the probe design instead of --tag-length 50)")
            self.assertEqual(mp._tag_length_note(loci[:1], 50), "")
            self.assertEqual([locus.ref_tag for locus in loci], [sequence[:length] for sequence, length in zip(sequences, (50, LONG, SHORT))])
            # The reference-tag CSV needs no length column: the tags carry it.
            tags = root / "tags.csv"
            mp.write_reference_tags(tags, loci)
            self.assertEqual([len(locus.ref_tag) for locus in mp.load_reference_tags(tags)], [50, LONG, SHORT])
            with designs.open("a", newline="") as handle:
                csv.writer(handle, delimiter="\t").writerow(["m9", "ACGT[A/C]ACGT", "long"])
            with primers.open("a", newline="") as handle:
                csv.writer(handle).writerow(["m9", "ACGT", "", "A", "C", 5])
            with self.assertRaisesRegex(mp.MadcError, "Invalid TagLength for m9"):
                mp.build_panel(primers, designs, 50)


if __name__ == "__main__":
    unittest.main()
