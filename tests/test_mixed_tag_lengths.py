"""A panel whose markers differ in tag length.

Every marker's tag has its own length, taken from the reference-tag CSV (or
from a ``TagLength`` column of the probe design).  ``generate`` cuts each read
to the length of the marker it goes to, and applies ``--min-identity`` and the
partial-read rule per length.  The reference for the whole file is what two
separate runs give, one per tag length: wherever no primer is shared between
the lengths, one run over the mixed panel must write the same rows.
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


def with_base(sequence, offset, base):
    return sequence[:offset] + base + sequence[offset + 1:]


def table_rows(path):
    """The table's allele rows, each as written."""
    with open(path, newline="") as handle:
        return [tuple(row) for row in csv.reader(handle) if row and "|" in row[0] and not row[0].startswith("*")]


def counts(path):
    """{(marker, sequence): reads per sample}."""
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle))
    header = next(index for index, row in enumerate(rows) if row and row[0] == "AlleleID")
    first = rows[header].index("RatioAvgCountRefAvgCountSnp") + 1
    return {(row[1], row[2]): [int(value) for value in row[first:]] for row in rows[header + 1:] if "|" in row[0]}


def write_fastq(path, reads):
    with open(path, "w") as handle:
        for number, read in enumerate(reads):
            handle.write(f"@r{number}\n{read}\n+\n{'I' * len(read)}\n")


class Panel:
    """Six unrelated markers, three of each tag length, on amplicons of their own."""

    def __init__(self, seed=7):
        rng = random.Random(seed)
        self.amplicons = ["".join(rng.choice("ACGT") for _ in range(AMPLICON)) for _ in range(6)]
        self.loci = []
        for index, amplicon in enumerate(self.amplicons):
            length = SHORT if index % 2 == 0 else LONG
            position = 25 + index
            ref_tag = amplicon[:length]
            alt_tag = with_base(ref_tag, position, another_base(ref_tag[position]))
            self.loci.append(mp.Locus(
                index, f"m{index}_{length}", amplicon[:PRIMER], "", ref_tag[position], alt_tag[position], position,
                ref_tag, alt_tag,
            ))

    def read(self, index, alt=False, length=AMPLICON, changes=()):
        """A read of marker ``index``: its amplicon with the Alt base or not, and any other bases changed."""
        locus = self.loci[index]
        sequence = self.amplicons[index]
        if alt:
            sequence = with_base(sequence, locus.variant_pos, locus.alt_base)
        for offset in changes:
            sequence = with_base(sequence, offset, another_base(sequence[offset]))
        return sequence[:length]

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
        fastq = cls.root / "fastq"
        fastq.mkdir()
        rng = random.Random(11)
        for sample in SAMPLES:
            reads = []
            for index in range(6):
                reads += [cls.panel.read(index)] * 30 + [cls.panel.read(index, alt=True)] * 20
                # A second haplotype of each allele side, in every sample, so it passes as a new row.
                reads += [cls.panel.read(index, changes=(20,))] * 15
            rng.shuffle(reads)
            write_fastq(fastq / f"{sample}.fastq", reads)
        cls.fastq = fastq
        cls.tags = cls.panel.write(cls.root)
        cls.mixed = cls.root / "mixed.csv"
        assert run_quietly(["generate", "--fastq-dir", fastq, "--reference-tags", cls.tags, "--jobs", 1, "--output", cls.mixed]) == 0

    @classmethod
    def tearDownClass(cls):
        cls.directory.cleanup()

    def test_one_run_writes_what_a_run_per_length_writes(self):
        rows = []
        for length in (SHORT, LONG):
            tags = self.panel.write(self.root, [locus for locus in self.panel.loci if len(locus.ref_tag) == length], f"tags_{length}.csv")
            output = self.root / f"only_{length}.csv"
            self.assertEqual(run_quietly([
                "generate", "--fastq-dir", self.fastq, "--reference-tags", tags, "--tag-length", length,
                "--jobs", 1, "--output", output,
            ]), 0)
            rows += table_rows(output)
        self.assertEqual(len(rows), 18)   # Ref, Alt and one RefMatch row for each of six markers
        self.assertEqual(sorted(table_rows(self.mixed)), sorted(rows))

    def test_each_row_has_its_markers_tag_length(self):
        for (marker, sequence), reads in counts(self.mixed).items():
            self.assertEqual(len(sequence), int(marker.split("_")[1]))
            self.assertGreater(sum(reads), 0)

    def test_the_run_records_both_lengths(self):
        with open(str(self.mixed) + ".qc.json") as handle:
            parameters = json.load(handle)["parameters"]
        self.assertEqual(parameters["tag_length"], [SHORT, LONG])
        self.assertEqual(parameters["maximum_offtarget_mismatches"], [8, 12])
        self.assertEqual(parameters["minimum_partial_length"], [SHORT - 9, LONG - 9])

    def test_a_tag_length_given_must_fit_every_marker(self):
        args = mp.build_parser().parse_args([
            "generate", "--fastq-dir", str(self.fastq), "--reference-tags", str(self.tags), "--tag-length", str(SHORT), "--output", "x.csv",
        ])
        with self.assertRaisesRegex(mp.MadcError, f"3 of 6 markers .* do not have {SHORT}-bp tags .* omit --tag-length"):
            mp._define_panel(args)

    def test_a_panel_of_one_length_keeps_its_settings_and_its_first_line(self):
        short = [locus for locus in self.panel.loci if len(locus.ref_tag) == SHORT]
        for stated in ([], ["--tag-length", str(SHORT)]):
            args = mp.build_parser().parse_args(["generate", "--fastq-dir", "f", "--reference-tags", "t", "--output", "o", *stated])
            mp._resolve_generate_defaults(args, short)
            settings = mp._assignment_settings(args)
            self.assertEqual((settings.tag_length, settings.max_offtarget_mismatches, settings.partial_min_length), (SHORT, 8, SHORT - 9))
            self.assertEqual(settings.length_rules, ())
            self.assertNotIn("length_rules", settings.cache_arguments())
            self.assertIn(f" tag_length={SHORT} ", mp._generate_provenance(args))
        mixed = mp.build_parser().parse_args(["generate", "--fastq-dir", "f", "--reference-tags", "t", "--output", "o"])
        with contextlib.redirect_stderr(io.StringIO()) as said:
            mp._resolve_generate_defaults(mixed, self.panel.loci)
        self.assertIn(f"the panel has tags of {SHORT} bp (3 markers), {LONG} bp (3 markers)", said.getvalue())
        settings = mp._assignment_settings(mixed)
        self.assertEqual(settings.length_rules, ((SHORT, 8, SHORT - 9), (LONG, 12, LONG - 9)))
        self.assertEqual(settings.cache_arguments()["length_rules"], [[SHORT, 8, SHORT - 9], [LONG, 12, LONG - 9]])
        provenance = mp._generate_provenance(mixed)
        self.assertIn(f" tag_length={SHORT},{LONG} ", provenance)
        self.assertIn(f" min_partial_length={SHORT - 9},{LONG - 9}", provenance)


class ReadPassTests(unittest.TestCase):
    """One sample through the read pass, with the rules of a panel of two lengths."""

    def setUp(self):
        self.panel = Panel()
        self.settings = mp.AssignmentSettings(
            tag_length=LONG, max_offtarget_mismatches=12, primer_mismatches=1, partial_min_length=LONG - 9, gap_band=0,
            length_rules=((SHORT, 8, SHORT - 9), (LONG, 12, LONG - 9)),
        )

    def run_sample(self, reads, loci=None, settings=None):
        with tempfile.TemporaryDirectory() as directory:
            fastq = Path(directory) / "s.fastq"
            write_fastq(fastq, reads)
            sample = mp.Sample("s", "s", str(fastq), {})
            loci = self.panel.loci if loci is None else loci
            return mp.process_sample(sample, loci, mp.PrimerIndex(loci), settings or self.settings)

    def test_the_mismatch_limit_grows_with_the_tag(self):
        # Nine substitutions: one more than a 40-base tag allows at 80% identity, three fewer than a 60-base tag allows.
        changed = (19, 20, 21, 22, 23, 32, 33, 34, 35)   # clear of both markers' variant positions
        result = self.run_sample([self.panel.read(0, changes=changed)] * 3 + [self.panel.read(1, changes=changed)] * 3)
        self.assertEqual({key[0] for key in result.counts}, {1})
        self.assertEqual(result.qc["reads_assigned"], 3)
        self.assertEqual(result.qc["reads_offtarget"], 3)

    def test_a_read_between_the_lengths_is_whole_for_one_marker_and_partial_for_another(self):
        middle = 55   # longer than the short tags, nine or fewer bases short of the long ones
        result = self.run_sample([self.panel.read(0, length=middle)] * 4 + [self.panel.read(1, length=middle)] * 5 + [self.panel.read(1, length=45)] * 2)
        self.assertEqual(result.counts, {(0, self.panel.loci[0].ref_tag): 4})
        self.assertEqual(result.partial_counts, {(1, self.panel.read(1, length=middle)): 5})
        self.assertEqual(result.qc["reads_assigned"], 4)
        self.assertEqual(result.qc["reads_partial"], 5)
        self.assertEqual(result.qc["reads_too_short"], 2)   # 45 bases: under the long tags' partial minimum of 51

    def shared(self, long_changes=()):
        """A short and a long marker under one primer.  Without ``long_changes`` they are one amplicon."""
        amplicon = self.panel.amplicons[0]
        other = amplicon
        for offset in long_changes:
            other = with_base(other, offset, another_base(other[offset]))
        short = mp.Locus(0, "short", amplicon[:PRIMER], "", amplicon[25], another_base(amplicon[25]), 25,
                         amplicon[:SHORT], with_base(amplicon[:SHORT], 25, another_base(amplicon[25])))
        long = mp.Locus(1, "long", other[:PRIMER], "", other[50], another_base(other[50]), 50,
                        other[:LONG], with_base(other[:LONG], 50, another_base(other[50])))
        return amplicon, other, [short, long]

    def test_two_lengths_on_one_amplicon_are_tiles_and_share_its_reads(self):
        amplicon, _, loci = self.shared()
        self.assertTrue(mp.same_tag_window(loci[0], loci[1]))
        self.assertEqual(mp.tile_families(loci, "auto"), ((0, 1),))
        linked = mp.dataclasses.replace(self.settings, tile_families=((0, 1),))
        long_alt = with_base(amplicon, 50, another_base(amplicon[50]))
        result = self.run_sample([amplicon] * 6 + [long_alt] * 4, loci, linked)
        self.assertEqual(result.counts, {
            (0, amplicon[:SHORT]): 10,          # the short tag ends before the long marker's variant
            (1, amplicon[:LONG]): 6,
            (1, long_alt[:LONG]): 4,
        })
        self.assertEqual((result.qc["reads_assigned"], result.qc["tile_extra_credits"]), (10, 10))
        # Not linked, the read fits both equally and goes to neither.
        result = self.run_sample([amplicon] * 6, loci)
        self.assertEqual(result.counts, {})
        self.assertEqual(result.qc["reads_ambiguous"], 6)

    def test_unlinked_markers_of_two_lengths_go_by_edits_per_base(self):
        # The long marker's locus differs from the short one's at three bases of the short tag.
        amplicon, other, loci = self.shared(long_changes=(20, 30, 35))
        self.assertFalse(mp.same_tag_window(loci[0], loci[1]))
        result = self.run_sample([amplicon] * 5 + [other] * 7, loci)
        self.assertEqual(result.counts, {(0, amplicon[:SHORT]): 5, (1, other[:LONG]): 7})
        # One substitution in each tag's own stretch: 1/40 for the short marker against 3/60 for the long one, and the reverse.
        limits = {SHORT: 8, LONG: 12}
        read = with_base(amplicon, 22, another_base(amplicon[22]))
        self.assertEqual(mp.select_markers_by_length(read[:LONG], [0, 1], loci, limits), (((read[:SHORT], (0,)),), "assigned"))
        # Equal fits are not guessed: 3 of 40 on one side, and 4.5 of 60 cannot happen, so use 2 of 40 and 3 of 60.
        tie = with_base(with_base(amplicon, 22, another_base(amplicon[22])), 23, another_base(amplicon[23]))
        self.assertEqual(mp.tag_mismatches(tie[:SHORT], loci[0].ref_tag), 2)
        self.assertEqual(mp.tag_mismatches(tie[:LONG], loci[1].ref_tag), 5)
        self.assertEqual(mp.select_markers_by_length(tie[:LONG], [0, 1], loci, limits)[0][0][1], (0,))
        even = with_base(with_base(other, 22, another_base(other[22])), 45, another_base(other[45]))
        self.assertEqual((mp.tag_mismatches(even[:SHORT], loci[0].ref_tag), mp.tag_mismatches(even[:LONG], loci[1].ref_tag)), (4, 2))
        self.assertEqual(mp.select_markers_by_length(even[:LONG], [0, 1], loci, limits)[0][0][1], (1,))
        self.assertEqual(mp.select_markers_by_length(amplicon[:LONG], [0, 1], [loci[0], mp.dataclasses.replace(loci[1], ref_tag=amplicon[:LONG], alt_tag=with_base(amplicon[:LONG], 50, "N"))], limits), ((), "ambiguous"))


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
