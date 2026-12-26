"""Tests of ``generate --remove-primers on``: where the primers are, the cut in each row, and the table.

The panels here are built the way a fixed-amplicon-length platform makes them:
every amplicon is left primer + insert + right primer, and a tag is its first
bases, so tags longer than left primer + insert end with the start of the
right primer.
"""
import csv
import random
import contextlib
import dataclasses
import hashlib
import io
import json
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
import importlib.util
from unittest import mock

import madcats as mp

HAS_NUMPY = importlib.util.find_spec("numpy") is not None

LEFT, INSERT, RIGHT = 20, 32, 18   # lengths of the three parts of an amplicon
TAG = 60                           # so a Ref tag holds the first 8 bases of its right primer
TARGET = 10                        # index of the target base in the insert
ADAPTER = "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC"   # what follows the right primer in a read
GAP_BAND = 10
EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "madcats-demo"


def dna(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def other_base(base):
    return "ACGT"[("ACGT".index(base) + 1) % 4]


def substituted(sequence, index):
    return sequence[:index] + other_base(sequence[index]) + sequence[index + 1 :]


def make_panel(markers=30, tag=TAG, seed=7, reverse=False):
    """Loci plus, per marker, the parts its tags were cut from: (left primer, insert, right primer)."""
    rng = random.Random(seed)
    loci, parts = [], {}
    for index in range(markers):
        left, insert, right = dna(rng, LEFT), dna(rng, INSERT), dna(rng, RIGHT)
        alt_insert = substituted(insert, TARGET)
        marker = f"m{index:02d}"
        parts[marker] = (left, insert, right)
        loci.append(
            mp.Locus(
                index, marker, left, mp.reverse_complement(right) if reverse else right,
                insert[TARGET], alt_insert[TARGET], LEFT + TARGET,
                (left + insert + right + ADAPTER)[:tag], (left + alt_insert + right + ADAPTER)[:tag],
            )
        )
    return loci, parts


def make_mixed_panel(markers=30, seed=5):
    """Build a panel with three amplicon lengths and a right-primer start for every marker: (loci, parts).

    The tags hold 8, 3 or 0 bases of the right primer.  Tags with 0 end 2 bases before it.
    """
    rng = random.Random(seed)
    loci, parts = [], {}
    for index in range(markers):
        left, insert, right = dna(rng, LEFT), dna(rng, INSERT + 5 * (index % 3)), dna(rng, RIGHT)
        alt_insert = substituted(insert, TARGET)
        marker = f"m{index:02d}"
        parts[marker] = (left, insert, right)
        loci.append(
            mp.Locus(
                index, marker, left, right, insert[TARGET], alt_insert[TARGET], LEFT + TARGET,
                (left + insert + right + ADAPTER)[:TAG], (left + alt_insert + right + ADAPTER)[:TAG],
                right_primer_start=LEFT + len(insert),
            )
        )
    return loci, parts


def tag_of(parts, insert, tag=TAG, left=None, right=None):
    """The tag a read of this insert gives: a fixed-length window of its amplicon."""
    return ((left or parts[0]) + insert + (right or parts[2]) + ADAPTER)[:tag]


def rebuild(ref, events):
    """Apply a row's events to its Ref row; every event reads "replace REF at POS by ALT".

    Plain replay, left to right: an event that starts on a Ref base an earlier event already
    used is an error, because a reader of the Variants column could not apply it either."""
    out, done = [], 0
    for kind, position, ref_allele, alt_allele in events:
        start = position - 1
        if start < done:
            raise AssertionError(f"two events use Ref base {position}: {mp.format_variants(events)}")
        if kind == "clip":
            out.append(ref[done:start])
            done = len(ref)
        elif kind == "overhang":
            out.append(ref[done:] + alt_allele)
            done = len(ref)
        elif kind == "unresolved":   # the Ref bases from here on are not read: the row's own bases stand there
            out.append(ref[done:start] + alt_allele)
            done = len(ref)
        else:
            out.append(ref[done:start] + alt_allele.replace(".", ""))
            done = start + len(ref_allele.replace(".", ""))
    return "".join(out) + ref[done:]


class GeometryTests(unittest.TestCase):
    def test_amplicon_length_is_read_from_the_tags(self):
        loci, _ = make_panel()
        self.assertEqual(mp.amplicon_geometry(loci), (LEFT + INSERT + RIGHT, False))
        site, reason = mp.right_primer_site(loci[0], mp.amplicon_geometry(loci))
        self.assertEqual((site, reason), ((LEFT + INSERT, loci[0].right_primer), "located"))

    def test_primers_listed_reverse_complemented(self):
        loci, parts = make_panel(reverse=True)
        geometry = mp.amplicon_geometry(loci)
        self.assertEqual(geometry, (LEFT + INSERT + RIGHT, True))
        self.assertEqual(mp.right_primer_site(loci[3], geometry)[0], (LEFT + INSERT, parts["m03"][2]))

    def test_no_amplicon_length_without_enough_tags_that_reach_the_primer(self):
        self.assertIsNone(mp.amplicon_geometry(make_panel(tag=LEFT + INSERT)[0]))        # tags stop at the primer
        self.assertIsNone(mp.amplicon_geometry(make_panel(markers=mp.AMPLICON_MIN_MARKERS - 1)[0]))
        no_primers = [dataclasses.replace(locus, right_primer="") for locus in make_panel()[0]]
        self.assertIsNone(mp.amplicon_geometry(no_primers))
        self.assertEqual(mp.right_primer_site(no_primers[0], None), (None, "no_right_primer"))

    def test_primer_past_the_tag_end_is_still_located(self):
        loci, _ = make_panel()
        geometry = mp.amplicon_geometry(loci)
        short = dataclasses.replace(loci[0], ref_tag=loci[0].ref_tag[:45], alt_tag=loci[0].alt_tag[:45])
        self.assertEqual(mp.right_primer_site(short, geometry)[0][0], LEFT + INSERT)

    def test_marker_that_cannot_be_cut_is_not_located(self):
        loci, parts = make_panel()
        geometry = mp.amplicon_geometry(loci)
        left, insert, right = parts["m00"]
        # The tag's last bases are not the start of the primer the panel lists.
        clash = dataclasses.replace(loci[0], right_primer=substituted(right, 2))
        self.assertEqual(mp.right_primer_site(clash, geometry), (None, "disagrees_with_amplicon_length"))
        # The target lies where the primer starts.
        in_primer = dataclasses.replace(loci[0], variant_pos=LEFT + INSERT)
        self.assertEqual(mp.right_primer_site(in_primer, geometry), (None, "target_in_right_primer"))
        # Without an amplicon length, only a primer that lies whole in the Ref tag is located.
        self.assertEqual(mp.right_primer_site(loci[0], None), (None, "no_amplicon_length"))
        whole = dataclasses.replace(loci[0], ref_tag=(left + insert[:22] + right + ADAPTER)[:TAG])
        self.assertEqual(mp.right_primer_site(whole, None), ((LEFT + 22, right), "located"))
        # With one, such a tag does not read as the primer where the panel's length puts it: the
        # marker's amplicon is another length, and its primer is the whole copy.
        self.assertEqual(mp.right_primer_site(whole, geometry), ((LEFT + 22, right), "located"))

    def test_copy_of_the_primer_in_the_insert_is_not_the_primer(self):
        loci, parts = make_panel()
        geometry = mp.amplicon_geometry(loci)
        left, insert, right = parts["m00"]
        # The insert repeats the marker's right primer after the target.  The tag still reads as the
        # primer where the panel's amplicon length puts it, so that is the primer.
        repeat = insert[: TARGET + 2] + right + insert[TARGET + 2 + RIGHT :]
        tags = lambda length: {
            "ref_tag": (left + repeat + right + ADAPTER)[:length],
            "alt_tag": (left + substituted(repeat, TARGET) + right + ADAPTER)[:length],
        }
        for what, length in (("tag with 8 bases of the primer", TAG), ("tag that stops at the primer", LEFT + INSERT)):
            with self.subTest(tag=what):
                locus = dataclasses.replace(loci[0], **tags(length))
                site, reason = mp.right_primer_site(locus, geometry)
                self.assertEqual((site, reason), ((LEFT + INSERT, right), "located"))
                # No row is cut at the copy: every row keeps its insert.
                for row_insert in (repeat, substituted(repeat, TARGET), substituted(repeat, 5)):
                    row = (left + row_insert + right + ADAPTER)[:length]
                    cut, kept = mp.right_primer_cut(locus, row, site, GAP_BAND)
                    self.assertEqual((row[LEFT:][:cut], kept), (row_insert, None))


class SuppliedStartTests(unittest.TestCase):
    """The RightPrimerStartInTagSequence column gives each marker's right-primer start."""

    @classmethod
    def setUpClass(cls):
        cls.loci, cls.parts = make_mixed_panel()

    def load(self, directory, **cells):
        """Load the first marker's reference tags with some cells replaced."""
        locus = self.loci[0]
        row = {
            "MarkerName": locus.marker, "LeftPrimerSequence": locus.left_primer,
            "RightPrimerSequence": locus.right_primer, "RefSequence": locus.ref_tag, "AltSequence": locus.alt_tag,
            "RightPrimerStartInTagSequence": str(LEFT + INSERT + 1), **cells,
        }
        path = Path(directory) / "tags.csv"
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(row))
            writer.writeheader()
            writer.writerow(row)
        return mp.load_reference_tags(path)[0]

    def test_start_is_written_and_read_back(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "tags.csv"
            some = [dataclasses.replace(locus, right_primer_start=None) if locus.index == 1 else locus for locus in self.loci]
            mp.write_reference_tags(path, some)
            self.assertEqual([locus.right_primer_start for locus in mp.load_reference_tags(path)],
                             [locus.right_primer_start for locus in some])
            with path.open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]["RightPrimerStartInTagSequence"], str(LEFT + INSERT + 1))   # 1-based
            self.assertEqual(rows[1]["RightPrimerStartInTagSequence"], "")
            # The writer omits the column when no marker has a start.
            mp.write_reference_tags(path, make_panel()[0])
            with path.open(newline="") as handle:
                self.assertNotIn("RightPrimerStartInTagSequence", next(csv.reader(handle)))

    def test_cache_key_includes_the_start_only_when_a_marker_has_one(self):
        arguments = {"gap_band": GAP_BAND}
        without = [dataclasses.replace(locus, right_primer_start=None) for locus in self.loci]
        # A panel without starts keeps the key it had before the field existed.
        fields = [dataclasses.asdict(locus) for locus in without]
        for locus_fields in fields:
            del locus_fields["right_primer_start"]
        payload = {"version": mp.CACHE_FORMAT_VERSION, "loci": fields, "arguments": arguments}
        before = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
        self.assertEqual(mp._cache_fingerprint(without, arguments), before)
        legacy = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
        self.assertEqual(mp.panel_fingerprint(without), legacy)
        self.assertNotEqual(mp.panel_fingerprint(self.loci), legacy)
        # Adding a start, or changing one, changes the key.
        self.assertNotEqual(mp._cache_fingerprint(self.loci, arguments), before)
        moved = [dataclasses.replace(self.loci[0], right_primer_start=self.loci[0].right_primer_start + 1)] + self.loci[1:]
        self.assertNotEqual(mp._cache_fingerprint(moved, arguments), mp._cache_fingerprint(self.loci, arguments))

    def test_start_is_checked_against_the_tag(self):
        locus = self.loci[0]
        left, insert, right = self.parts[locus.marker]
        with tempfile.TemporaryDirectory() as directory:
            self.assertEqual(self.load(directory).right_primer_start, LEFT + INSERT)
            self.assertIsNone(self.load(directory, RightPrimerStartInTagSequence=" ").right_primer_start)
            # A start past the end of the tag leaves no primer bases to compare.
            self.assertEqual(self.load(directory, RightPrimerStartInTagSequence=str(TAG + 12)).right_primer_start, TAG + 11)
            # A degenerate primer base is compatible with the tag's base.
            degenerate = "N" + right[1:]
            self.assertEqual(self.load(directory, RightPrimerSequence=degenerate).right_primer, degenerate)
            errors = {
                "Invalid RightPrimerStartInTagSequence": {"RightPrimerStartInTagSequence": "53.0"},
                "but no RightPrimerSequence": {"RightPrimerSequence": ""},
                "must begin after the variant": {"RightPrimerStartInTagSequence": str(LEFT + TARGET + 1)},
                "does not match RightPrimerSequence from position 54": {"RightPrimerStartInTagSequence": "54"},
                "must be in the same orientation as the tag": {"RightPrimerSequence": mp.reverse_complement(right)},
            }
            for message, cells in errors.items():
                with self.subTest(error=message), self.assertRaisesRegex(mp.MadcError, message):
                    self.load(directory, **cells)

    def test_panel_with_several_amplicon_lengths_is_cut_at_the_supplied_starts(self):
        inferred = [dataclasses.replace(locus, right_primer_start=None) for locus in self.loci]
        self.assertIsNone(mp.amplicon_geometry(inferred))
        for locus, without in zip(self.loci, inferred):
            left, insert, right = self.parts[locus.marker]
            site, how = mp.right_primer_site(locus, None)
            self.assertEqual((site, how), ((LEFT + len(insert), right), "supplied"))
            self.assertEqual(mp.right_primer_site(without, None), (None, "no_amplicon_length"))
            for row, row_insert in ((locus.ref_tag, insert), (locus.alt_tag, substituted(insert, TARGET))):
                with self.subTest(marker=locus.marker, primer_bases_in_tag=max(0, TAG - LEFT - len(insert))):
                    cut, kept = mp.right_primer_cut(locus, row, site, GAP_BAND)
                    self.assertEqual((row[LEFT:][:cut], kept), (row_insert[: TAG - LEFT], None))
                    # Without the start, the 3 or 8 primer bases stay in the row.
                    self.assertEqual(mp.right_primer_cut(without, row, None, GAP_BAND), (TAG - LEFT, None))
            # A deletion brings more of the primer into the row, including at markers whose Ref tag holds none of it.
            deleted = insert[:18] + insert[22:]
            cut, kept = mp.right_primer_cut(locus, tag_of(self.parts[locus.marker], deleted), site, GAP_BAND)
            self.assertEqual((cut, kept), (len(deleted), None))

    def test_insert_that_ends_like_the_primer_is_not_cut(self):
        # The primer starts 16 bases past the tag, and the insert's last 8 bases in the tag happen to
        # match the primer's first 8.  The reference tags say those bases are insert, so MADCATS keeps them.
        rng = random.Random(21)
        left, right = dna(rng, LEFT), "GATTACAGCTGGAACCTG"
        insert = dna(rng, TAG - LEFT - 8) + right[:8] + dna(rng, 16)
        parts = (left, insert, right)
        locus = mp.Locus(
            0, "m", left, right, insert[TARGET], other_base(insert[TARGET]), LEFT + TARGET,
            tag_of(parts, insert), tag_of(parts, substituted(insert, TARGET)), right_primer_start=LEFT + len(insert),
        )
        site = mp.right_primer_site(locus, None)[0]
        for row in (locus.ref_tag, locus.alt_tag, substituted(locus.ref_tag, LEFT + 20)):
            self.assertEqual(mp.right_primer_cut(locus, row, site, GAP_BAND), (TAG - LEFT, None))
        # A shorter product that ends in 8 primer bases somewhere else is still cut.
        short = tag_of(parts, insert[:30], LEFT + 30 + 8)
        self.assertEqual(mp.right_primer_cut(locus, short, site, GAP_BAND), (30, None))
        # Without a start in the reference tags, the same row end counts as the primer.
        inferred = dataclasses.replace(locus, right_primer_start=None)
        self.assertEqual(mp.right_primer_cut(inferred, locus.ref_tag, site, GAP_BAND), (TAG - LEFT - 8, None))

    def test_designed_deletion_longer_than_the_indel_limit_is_cut_when_the_limit_covers_it(self):
        # The primer starts 2 bases past the tag.  The designed deletion of 12 bases brings its first
        # 10 bases into the Alt tag.  With an indel limit of 10 the Alt row keeps them: the start is
        # given on the Ref tag, and nothing tells MADCATS that the Alt tag's end is not insert.  A
        # limit that covers the deletion reads it and cuts the row at its primer.
        rng = random.Random(33)
        left, insert, right = dna(rng, LEFT), dna(rng, TAG - LEFT + 2), dna(rng, RIGHT)
        parts = (left, insert, right)
        alt_insert = insert[:TARGET] + insert[TARGET + 12 :]
        self.assertNotEqual(insert[TARGET], alt_insert[TARGET])
        locus = mp.Locus(
            0, "m", left, right, insert[TARGET], alt_insert[TARGET], LEFT + TARGET,
            tag_of(parts, insert), tag_of(parts, alt_insert), right_primer_start=LEFT + len(insert),
        )
        site = mp.right_primer_site(locus, None)[0]
        self.assertEqual(locus.alt_tag[-10:], right[:10])
        self.assertEqual(mp.right_primer_cut(locus, locus.alt_tag, site, GAP_BAND), (TAG - LEFT, None))
        self.assertEqual(mp.right_primer_cut(locus, locus.alt_tag, site, 12), (len(alt_insert), None))
        for limit in (GAP_BAND, 12):
            self.assertEqual(mp.right_primer_cut(locus, locus.ref_tag, site, limit), (TAG - LEFT, None))

    def test_alt_tag_with_a_second_substitution_keeps_an_insert_that_ends_like_the_primer(self):
        # The primer starts 2 bases past the tag.  The Alt tag differs from the Ref tag at the target
        # and at one later base, and its last 8 insert bases in the tag match the primer's first 8.
        # Substitutions do not move the primer, so those bases are insert in the Alt row.
        rng = random.Random(4)
        left, right = dna(rng, LEFT), "GATTACAGCTGGAACCTG"
        insert = dna(rng, TAG - LEFT - 8) + other_base(right[0]) + right[1:8] + dna(rng, 2)
        alt_insert = substituted(insert, TARGET)[: TAG - LEFT - 8] + right[:8] + insert[TAG - LEFT :]
        parts = (left, insert, right)
        locus = mp.Locus(
            0, "m", left, right, insert[TARGET], alt_insert[TARGET], LEFT + TARGET,
            tag_of(parts, insert), tag_of(parts, alt_insert), right_primer_start=LEFT + len(insert),
        )
        self.assertEqual(mp.tag_mismatches(locus.ref_tag, locus.alt_tag), 2)
        site = mp.right_primer_site(locus, None)[0]
        for row in (locus.alt_tag, locus.ref_tag):
            self.assertEqual(mp.right_primer_cut(locus, row, site, GAP_BAND), (TAG - LEFT, None))

    def test_start_far_past_the_tag_needs_no_long_template(self):
        locus = dataclasses.replace(self.loci[2], right_primer_start=10**15)   # a tag that holds no primer base
        site = mp.right_primer_site(locus, None)[0]
        self.assertEqual(mp.right_primer_cut(locus, locus.ref_tag, site, GAP_BAND), (TAG - LEFT, None))

    def test_markers_with_a_start_do_not_stop_inference_for_the_others(self):
        # Forty markers share one amplicon length.  Ten have another length and a start in the
        # reference tags.  Counted together, the ten contradict the shared length.
        uniform, _ = make_panel(markers=40)
        others = [locus for locus in self.loci if len(self.parts[locus.marker][1]) == INSERT + 5][:10]
        others = [dataclasses.replace(locus, index=40 + i, marker=f"x{i:02d}") for i, locus in enumerate(others)]
        loci = uniform + others
        self.assertIsNone(mp.amplicon_geometry(loci))
        results = [
            mp.SampleResult(
                mp.Sample("s0", "s0", "unused.fastq", {}),
                {(locus.index, tag): 20 for locus in loci for tag in (locus.ref_tag, locus.alt_tag)}, {}, {}, {}, {},
            )
        ]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "madc.csv"
            options = mp.OutputOptions(variants_path=output.with_suffix(".variants.csv"), remove_primers=True)
            summary = mp.write_madc(output, loci, results, mp.EvidenceRule(1, 20, 0, 0, 0, 5, 0.0), options, GAP_BAND)
        removal = summary["primer_removal"]
        self.assertEqual(removal["amplicon_length"], LEFT + INSERT + RIGHT)
        self.assertEqual(removal["markers_by_right_primer"], {"located": 40, "supplied": 10})
        self.assertEqual(removal["rows_right_primer_removed"], 2 * len(loci))

    def test_qc_and_notice_report_supplied_starts(self):
        results = [
            mp.SampleResult(
                mp.Sample("s0", "s0", "unused.fastq", {}),
                {(locus.index, tag): 20 for locus in self.loci for tag in (locus.ref_tag, locus.alt_tag)}, {}, {}, {}, {},
            )
        ]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "madc.csv"
            options = mp.OutputOptions(variants_path=output.with_suffix(".variants.csv"), remove_primers=True)
            summary = mp.write_madc(output, self.loci, results, mp.EvidenceRule(1, 20, 0, 0, 0, 5, 0.0), options, GAP_BAND)
            with open(output, newline="") as handle:
                table = list(csv.DictReader(handle))
        removal = summary["primer_removal"]
        self.assertEqual(removal["markers_by_right_primer"], {"supplied": len(self.loci)})
        self.assertIsNone(removal["amplicon_length"])
        self.assertEqual(
            {row["AlleleSequence"] for row in table},
            {(insert if which == "ref" else substituted(insert, TARGET))[: TAG - LEFT]
             for _, insert, _ in self.parts.values() for which in ("ref", "alt")},
        )
        notice = mp.primer_removal_notice(removal, len(self.loci))
        self.assertIn(f"located at {len(self.loci)} of {len(self.loci)} markers (from RightPrimerStartInTagSequence)", notice)
        mixed = {**removal, "markers_by_right_primer": {"supplied": 4, "no_amplicon_length": 26}}
        self.assertIn(
            "located at 4 of 30 markers (4 from RightPrimerStartInTagSequence; for the others, the panel shows "
            "no single amplicon length)",
            mp.primer_removal_notice(mixed, 30),
        )

    def test_starts_past_the_tag_are_reported_as_unchecked(self):
        # A third of the panel's tags end 2 bases before the right primer, so no tag base shows its orientation.
        past = sum(1 for locus in self.loci if locus.right_primer_start >= TAG)
        self.assertEqual(past, len(self.loci) // 3)
        self.assertIn(f"starts past the tag at {past} markers,", mp.unchecked_starts_notice(self.loci))
        one = [locus for locus in self.loci if locus.right_primer_start >= TAG][:1]
        self.assertIn("starts past the tag at 1 marker,", mp.unchecked_starts_notice(one))
        inside = [locus for locus in self.loci if locus.right_primer_start < TAG]
        self.assertEqual(mp.unchecked_starts_notice(inside), "")
        self.assertEqual(mp.unchecked_starts_notice(make_panel()[0]), "")


class CutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.loci, cls.parts = make_panel()
        cls.geometry = mp.amplicon_geometry(cls.loci)

    def trimmed(self, locus, row, site="panel"):
        if site == "panel":
            site = mp.right_primer_site(locus, self.geometry)[0]
        cut, kept = mp.right_primer_cut(locus, row, site, GAP_BAND)
        return row[len(locus.left_primer) :][:cut], kept

    def test_rows_are_cut_where_their_primer_begins(self):
        for locus in self.loci[:10]:
            parts = self.parts[locus.marker]
            left, insert, right = parts
            inserts = {
                "the Ref tag": insert,
                "a substitution": substituted(insert, 25),
                "a deletion, which brings more of the primer in": insert[:18] + insert[21:],
                "an insertion, which pushes the primer toward the end": insert[:18] + "TTG" + insert[18:],
                "an insertion that pushes the primer out of the row": insert[:14] + "TTGACGTCA" + insert[14:],
            }
            for what, row_insert in inserts.items():
                with self.subTest(marker=locus.marker, row=what):
                    expected = row_insert[: TAG - LEFT]   # the last case fills the row
                    self.assertEqual(self.trimmed(locus, tag_of(parts, row_insert)), (expected, None))
            with self.subTest(marker=locus.marker, row="substitutions in the primer copies"):
                row = tag_of(parts, insert, left=substituted(left, 4), right=substituted(right, 1))
                self.assertEqual(self.trimmed(locus, row), (insert, None))

    def test_indel_next_to_the_primer_is_read_from_the_primer(self):
        # Four primer bases in the tag, and a primer whose third and fourth bases repeat its first two:
        # an indel of two bases right before it costs the same as two substitutions.
        left, insert, right = dna(random.Random(3), LEFT), "GCTTAGGCTAACCGGTTACTTAGCAGTTCAGT", "ACACGGTCTGAACTGGAT"
        parts = (left, insert, right)
        tag = LEFT + INSERT + 4
        locus = mp.Locus(0, "m", left, right, insert[TARGET], "T", LEFT + TARGET, tag_of(parts, insert, tag),
                         tag_of(parts, substituted(insert, TARGET), tag))
        site = (LEFT + INSERT, right)
        deletion = tag_of(parts, insert[:-2], tag)
        self.assertEqual(self.trimmed(locus, deletion, site), (insert[:-2], None))
        insertion = tag_of(parts, insert + "TG", tag)
        self.assertEqual(self.trimmed(locus, insertion, site), (insert + "TG", None))
        self.assertEqual(self.trimmed(locus, locus.alt_tag, site), (substituted(insert, TARGET), None))

    def end_locus(self, insert, right, tag):
        """Build a marker whose tag is the first ``tag`` bases of left primer + insert + right primer: (locus, parts, site)."""
        left = dna(random.Random(11), LEFT)
        parts = (left, insert, right)
        locus = mp.Locus(0, "m", left, right, insert[TARGET], other_base(insert[TARGET]), LEFT + TARGET,
                         tag_of(parts, insert, tag), tag_of(parts, substituted(insert, TARGET), tag))
        return locus, parts, (LEFT + len(insert), right)

    def test_primer_past_the_row_is_not_found_at_its_end(self):
        # The primer starts ten bases past the tag.  The row's last three bases differ from the Ref tag
        # and happen to match the primer's first three.  MADCATS does not cut it, because a deletion
        # would have to remove thirteen bases to bring the primer there, more than the indel limit.
        insert = "GCTTAGGCTAACCGGTTACTTAGCAGTTCAGTCCATGAGCATGCTAAGCT"
        locus, parts, site = self.end_locus(insert, "TGAACGGTCTGAACTGGA", LEFT + 40)
        row = locus.ref_tag[:-3] + "TGA"
        self.assertGreaterEqual(mp.tag_mismatches(row[-3:], locus.ref_tag[-3:]), 2)
        self.assertEqual(self.trimmed(locus, row, site), (row[LEFT:], None))

    def test_deletion_at_the_end_needs_three_primer_bases(self):
        # The primer starts one base past the tag.  Two bases that match its start are too few to
        # indicate a deletion.  Three are enough.
        insert = "GCTTAGGCTAACCGGTTACTTAGCAGTTCAGTCCATGAGCA"
        locus, parts, site = self.end_locus(insert, "TTGACGGTCTGAACTGGA", LEFT + 40)
        self.assertEqual(mp.PRIMER_SHIFT_MIN, 3)
        two = locus.ref_tag[:-2] + "TT"
        self.assertEqual(mp.tag_mismatches(two[-2:], locus.ref_tag[-2:]), 2)
        self.assertEqual(self.trimmed(locus, two, site), (two[LEFT:], None))
        three = tag_of(parts, insert[:-4], LEFT + 40)   # four bases deleted right before the primer
        self.assertEqual(three[-3:], "TTG")
        self.assertEqual(self.trimmed(locus, three, site), (insert[:-4], None))

    def test_deletion_at_the_end_is_found_when_the_reading_puts_the_primer_past_the_row(self):
        # The primer starts one base past the tag.  The row has six fewer bases before the primer and
        # ends in seven primer bases.  The alignment explains the row's end as insertions, which puts
        # the primer past the row, so MADCATS also measures the deletion from the design's position.
        insert = "ATATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCT"
        locus, parts, site = self.end_locus(insert, "AATCCTGCGCTAGGGGTT", LEFT + len(insert) + 1)
        short = insert[:32] + "GC"
        row = tag_of(parts, short, LEFT + len(insert) + 1)
        self.assertEqual(row[-7:], "AATCCTG")
        self.assertEqual(self.trimmed(locus, row, site), (short, None))

    def test_deletion_is_not_read_from_a_row_whose_last_base_it_leaves_unread(self):
        # The primer starts where the tag ends.  Two substitutions at the row's end look like one
        # deletion only if the alignment skips the row's last base.  Compared against the primer, that
        # base makes the deletion cost as much as the substitutions, so MADCATS does not cut the row.
        insert = "GCTTAGGCTAACCGGTTACTTAGCAGTTCAGTCCTCAATATAGA"
        locus, parts, site = self.end_locus(insert, "GGTTCACGTCTGAACTGG", LEFT + len(insert))
        row = locus.ref_tag[:-3] + "GAA"
        self.assertEqual(self.trimmed(locus, row, site), (row[LEFT:], None))
        # A row with a real deletion there ends in the primer's first base, and MADCATS cuts it.
        deleted = insert[:-3] + insert[-2:]
        self.assertEqual(self.trimmed(locus, tag_of(parts, deleted, LEFT + len(insert)), site), (deleted, None))

    def test_primer_bases_at_the_cut_do_not_hide_a_primer_found_earlier(self):
        # The tag holds 2 primer bases.  The row has 12 fewer bases before the primer, more than the
        # indel limit, and ends in 14 primer bases.  Its last 2 bases match the primer's first 2 at
        # the design's position by chance.  The row does not read as the Ref tag there, so MADCATS
        # cuts it at the 14 bases.
        insert = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCC"
        right = "TGAGTCCGAGGATGGGGT"
        locus, parts, site = self.end_locus(insert, right, LEFT + len(insert) + 2)
        short = insert[:14] + insert[26:]
        row = tag_of(parts, short, LEFT + len(insert) + 2)
        self.assertEqual((row[-14:], row[-2:]), (right[:14], right[:2]))
        self.assertEqual(self.trimmed(locus, row, site), (short, None))
        # An insert that ends like the primer's start: the Ref tag reads as primer from 5 bases
        # before the site too.  The row reads as the Ref tag, so the cut stays at the site.
        insert, right = "GCTTAGGCTAACCGGTTACTTAGCAGTTCAGTCACGTT", "ACGTTACGGTCTGAACTG"
        locus, parts, site = self.end_locus(insert, right, LEFT + len(insert) + 3)
        self.assertEqual(locus.ref_tag[-8:], right[:8])
        for row in (locus.ref_tag, locus.alt_tag, substituted(locus.ref_tag, LEFT + 20)):
            self.assertEqual(self.trimmed(locus, row, site), (row[LEFT:-3], None))

    def test_short_product_is_found_without_a_site(self):
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        left, insert, right = parts
        # The whole primer lies in the row, 17 bases earlier than the indel limit could explain.
        self.assertEqual(self.trimmed(locus, tag_of(parts, insert[:15]), None), (insert[:15], None))
        self.assertEqual(self.trimmed(locus, tag_of(parts, insert[:15])), (insert[:15], None))
        # The same with the primer listed on the other strand.
        flipped = dataclasses.replace(locus, right_primer=mp.reverse_complement(right))
        self.assertEqual(self.trimmed(flipped, tag_of(parts, insert[:15]), None), (insert[:15], None))
        # A row that ends in the first 10 bases of the primer, with no site to say so.
        tail = (left + insert + right)[: LEFT + INSERT + mp.PRIMER_TAIL_UNLOCATED]
        self.assertEqual(self.trimmed(locus, tail, None), (insert, None))
        # Nine bases could be chance there.  With a site, eight are enough.
        self.assertEqual(self.trimmed(locus, tail[:-1], None), (tail[LEFT:-1], None))
        elsewhere = (LEFT + INSERT + 14, right)   # a site too far for the alignment to reach
        self.assertEqual(self.trimmed(locus, tail[:-2], elsewhere), (insert, None))
        self.assertEqual(self.trimmed(locus, tail[:-3], elsewhere), (tail[LEFT:-3], None))

    def test_degenerate_right_primer_is_found_whole(self):
        # One marker, so no amplicon length: the primer is looked for itself, and the panel lists
        # it with an N where the tag holds a base.
        locus = self.loci[0]
        left, insert, right = self.parts[locus.marker]
        degenerate = dataclasses.replace(
            locus, right_primer=right[:5] + "N" + right[6:],
            ref_tag=(left + insert + right + ADAPTER)[:80], alt_tag=(left + substituted(insert, TARGET) + right + ADAPTER)[:80],
        )
        site = mp.right_primer_site(degenerate, mp.amplicon_geometry([degenerate]))
        self.assertEqual(site, ((LEFT + INSERT, degenerate.right_primer), "located"))
        self.assertEqual(self.trimmed(degenerate, degenerate.ref_tag, site[0]), (insert, None))
        self.assertEqual(self.trimmed(degenerate, degenerate.ref_tag, None), (insert, None))
        flipped = dataclasses.replace(degenerate, right_primer=mp.reverse_complement(degenerate.right_primer))
        self.assertEqual(self.trimmed(flipped, flipped.ref_tag, None), (insert, None))

    def test_canonical_rows_never_merge(self):
        locus = self.loci[0]
        rows = [(0, "Ref", locus.ref_tag), (1, "Alt", locus.alt_tag)]
        counts = {locus.ref_tag: [3], locus.alt_tag: [4]}
        tally = Counter()
        with mock.patch.object(mp, "right_primer_cut", return_value=(TARGET - 2, None)):   # a cut that loses the target
            shown, trimmed, reads, _ = mp.trim_locus_rows(locus, rows, counts, None, GAP_BAND, tally)
        self.assertEqual(tally["markers_right_primer_kept"], 1)
        self.assertEqual((shown.ref_tag, shown.alt_tag), (locus.ref_tag[LEFT:], locus.alt_tag[LEFT:]))
        self.assertEqual([row[1:] for row in trimmed], [("Ref", locus.ref_tag[LEFT:]), ("Alt", locus.alt_tag[LEFT:])])
        self.assertEqual(reads, {locus.ref_tag[LEFT:]: [3], locus.alt_tag[LEFT:]: [4]})

    def test_row_keeps_its_primer_rather_than_lose_the_target_or_most_of_itself(self):
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        whole = lambda row: row[LEFT:]
        before_target = tag_of(parts, parts[1][: TARGET - 2])
        self.assertEqual(self.trimmed(locus, before_target), (whole(before_target), "target"))
        early_target = dataclasses.replace(locus, variant_pos=LEFT + 2)
        few_bases = tag_of(parts, parts[1][: mp.TRIM_MIN_BASES - 1])
        self.assertEqual(self.trimmed(early_target, few_bases), (whole(few_bases), "short"))

    def test_row_keeps_the_base_its_category_was_read_from(self):
        # A diverged haplotype: seven substitutions, and two bases missing shortly before the
        # target, which is the last insert base but one.  Seven substitutions are too many for a
        # gapped reading, so the row is read at the fixed offsets.  There its first primer base
        # stands on the target, and that base is the Alt base.  The alignment that finds the
        # primer reads the deletion and places the target two bases earlier, so it would cut
        # the primer off together with the base the category was read from.
        rng = random.Random(2)
        parts = left, insert, right = dna(rng, LEFT), dna(rng, INSERT), dna(rng, RIGHT)
        target = INSERT - 2
        alt_insert = insert[:target] + right[0] + insert[target + 1 :]
        locus = mp.Locus(0, "m", left, right, insert[target], right[0], LEFT + target, tag_of(parts, insert), tag_of(parts, alt_insert))
        diverged = insert
        for index in range(1, 20, 3):
            diverged = substituted(diverged, index)
        row = tag_of(parts, diverged[:26] + diverged[28:])
        site = (LEFT + INSERT, right)
        self.assertIsNone(mp.row_reading(locus, row, GAP_BAND))
        self.assertEqual(mp.classify_sequence(locus, row, GAP_BAND), "AltMatch")
        self.assertTrue(right.startswith(row[LEFT + target :]))   # the primer begins on the base that was read
        self.assertEqual(self.trimmed(locus, row, site), (row[LEFT:], "target"))
        # On a marker with its target elsewhere, the same row is cut where its primer begins.
        early = dataclasses.replace(locus, variant_pos=LEFT + TARGET, alt_tag=tag_of(parts, substituted(insert, TARGET)))
        self.assertEqual(self.trimmed(early, row, site), (row[LEFT : LEFT + INSERT - 2], None))

    def test_row_that_ends_before_its_target_has_no_category_base(self):
        # generate never writes such a row: a row is a whole tag.  The functions still answer for
        # one.  It shows no base on the target, so it is Other and no primer is kept for it.
        locus = self.loci[0]
        short = locus.ref_tag[: locus.variant_pos]
        for gap_band in (GAP_BAND, 0):
            self.assertIsNone(mp.category_base(locus, short, gap_band))
            self.assertEqual(mp.classify_sequence(locus, short, gap_band), "Other")
        self.assertEqual(self.trimmed(locus, short), (short[LEFT:], None))


class DescriptionTests(unittest.TestCase):
    """Events of rows of another length than their Ref row, as a table without primers has them."""

    REF = "TTACGGATCCTTAGCATGCAAGTCGGATTACA"

    def events(self, row, whole=False):
        locus = mp.Locus(0, "m", "", "", "G", "C", 5, self.REF, substituted(self.REF, 5))
        events = mp._describe(self.REF, row, GAP_BAND, mp._read_through_gaps(locus, row, GAP_BAND), whole)
        if not whole:
            self.assertEqual(events, mp.variant_events(locus, row, GAP_BAND))
        self.assertEqual(rebuild(self.REF, events), row)
        self.assertEqual(mp.parse_variants(mp.format_variants(events), self.REF, row), events)
        return mp.format_variants(events)

    def test_rows_of_another_length_are_aligned(self):
        for whole in (False, True):
            self.assertEqual(self.events(self.REF[:12] + self.REF[15:], whole), "12:TAGC>T")
            self.assertEqual(self.events(self.REF[:12] + "GGA" + self.REF[12:], whole), "12:T>TGGA")
            self.assertEqual(self.events(self.REF[:12] + self.REF[15:20] + "T" + self.REF[21:], whole), "12:TAGC>T;21:A>T")

    def test_end_of_a_row_cut_at_its_primer_is_an_indel_and_of_any_other_row_is_not_shown(self):
        self.assertEqual(self.events(self.REF[:-2], whole=True), "29:TAC>T")   # the last two bases, left-normalized
        self.assertEqual(self.events(self.REF + "GT", whole=True), "32:A>AGT")
        self.assertEqual(self.events(self.REF[:-2]), "clip=2")
        self.assertEqual(self.events(self.REF + "GT"), "overhang=2")
        # A deletion that brought in bases past the end of the Ref row.
        self.assertEqual(self.events(self.REF[:12] + self.REF[15:] + "G"), "12:TAGC>T;overhang=1")

    def test_shared_end_is_never_inferred_from_the_lengths(self):
        # Two tags of different lengths need not end at the same place: the shorter may be cut at
        # its primer while an insertion pushed the primer out of the longer one.
        self.assertEqual(mp._designed_events(self.REF, self.REF[:12] + self.REF[15:], GAP_BAND), (("del", 12, "TAGC", "T"),))
        self.assertEqual(mp.format_variants(mp._designed_events(self.REF, self.REF[:-2], GAP_BAND)), "clip=2")
        pushed_out = self.REF[:12] + "GGACCTTGAC" + self.REF[12:-2]
        self.assertEqual(mp.format_variants(mp._designed_events(self.REF, pushed_out, GAP_BAND)), "12:T>TGGACCTTGAC;clip=2")

    def test_gap_on_the_first_base_is_written_without_an_anchor(self):
        for whole in (False, True):
            self.assertEqual(self.events(self.REF[1:], whole), "1:T>.")
            self.assertEqual(self.events("GG" + self.REF, whole), "1:.>GG")
            # A change on the base after the gap is its own event.
            self.assertEqual(self.events("C" + self.REF[2:], whole), "1:T>.;2:T>C")

    def test_no_two_events_use_the_same_ref_base(self):
        # Each of these put two events on base 1, or on the base after a first-base deletion, when
        # the gap was written from the base after it; replaying them repeated that base.
        ref = self.REF
        cases = {
            "an insertion before base 1 and one after it": ("G" + ref[0] + "G" + ref[1:], "1:.>G;1:T>TG"),
            "a longer insertion before base 1 and one after it": ("CAAC" + ref[0] + "GCC" + ref[1:], "1:.>CAAC;1:T>TGCC"),
            "bases 1-2 deleted, then a deletion after base 3": (ref[2] + ref[4:], "1:TT>.;3:AC>A"),
        }
        for what, (row, expected) in cases.items():
            for whole in (False, True):
                with self.subTest(case=what, whole=whole):
                    self.assertEqual(self.events(row, whole), expected)   # events() replays them too

    def test_rows_too_different_in_length_are_compared_from_the_start(self):
        short = self.REF[:14]
        self.assertEqual(self.events(short), "clip=18")
        self.assertEqual(self.events(substituted(short, 3)), f"4:C>{other_base('C')};clip=18")
        self.assertEqual(self.events(self.REF + "ACGTACGTACGT"), "overhang=12")

    def test_rows_of_the_ref_length_are_described_as_before(self):
        self.assertEqual(self.events(substituted(self.REF, 20)), "21:A>C")
        self.assertEqual(self.events(self.REF[:8] + self.REF[11:] + "GGT"), "7:ATCC>A;overhang=3")


class TableTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.loci, cls.parts = make_panel()

    def write(self, rows_by_marker, remove_primers, directory, gap_band=GAP_BAND, **options):
        """Write a two-sample table; ``rows_by_marker`` maps a marker to {tag: (reads, reads)}."""
        results = []
        index_of = {locus.marker: locus.index for locus in self.loci}
        for sample in range(2):
            counts = {
                (index_of[marker], tag): reads[sample]
                for marker, rows in rows_by_marker.items()
                for tag, reads in rows.items()
                if reads[sample]
            }
            results.append(mp.SampleResult(mp.Sample(f"s{sample}", f"s{sample}", "unused.fastq", {}), counts, {}, {}, {}, {}))
        output = Path(directory) / f"madc_{'on' if remove_primers else 'off'}.csv"
        rule = mp.EvidenceRule(1, 20, 0, 0, 0, 5, 0.0)   # a row needs 5 reads in one sample
        summary = mp.write_madc(
            output, self.loci, results, rule,
            mp.OutputOptions(variants_path=output.with_suffix(".variants.csv"), remove_primers=remove_primers, **options),
            gap_band,
        )
        with open(output, newline="") as handle:
            table = list(csv.DictReader(handle))
        return summary, table

    def test_table_without_primers(self):
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        left, insert, right = parts
        alt_insert = substituted(insert, TARGET)
        rows = {
            locus.ref_tag: (40, 0),
            locus.alt_tag: (0, 30),
            tag_of(parts, insert, left=substituted(left, 3)): (7, 0),          # a miscopied left primer
            tag_of(parts, alt_insert, right=substituted(right, 2)): (0, 6),   # a miscopied right primer
            tag_of(parts, substituted(insert, 25)): (9, 8),
            tag_of(parts, insert[:18] + insert[21:]): (5, 11),
        }
        with tempfile.TemporaryDirectory() as directory:
            summary, table = self.write({locus.marker: rows}, True, directory)
            _, untrimmed = self.write({locus.marker: rows}, False, directory)
        marker_rows = [row for row in table if row["CloneID"] == locus.marker]
        self.assertEqual(len([row for row in untrimmed if row["CloneID"] == locus.marker]), 6)
        shown = [
            (row["AlleleID"].split("|")[1], row["AlleleSequence"], row["Variants"], row["MarkerType"], row["s0"], row["s1"])
            for row in marker_rows
        ]
        deleted = insert[:18] + insert[21:]
        self.assertEqual(
            sorted(shown),
            sorted([
                ("Ref", insert, ".", ".", "47", "0"),
                ("Alt", alt_insert, f"{TARGET + 1}:{insert[TARGET]}>{alt_insert[TARGET]}", "snp", "0", "36"),
                ("RefMatch", substituted(insert, 25), f"26:{insert[25]}>{other_base(insert[25])}", "snp", "9", "8"),
                ("RefMatch", deleted, mp.format_variants(mp._describe(insert, deleted, GAP_BAND, True)), "indel", "5", "11"),
            ]),
        )
        for row in marker_rows:
            canonical = row["AlleleID"].endswith(("|Ref", "|Alt"))
            self.assertEqual(row["ClusterConsensusSequence"], row["AlleleSequence"] if canonical else insert)
        # Every marker's rows lose their primers, with or without reads.
        for row in table:
            if row["CloneID"] != locus.marker:
                insert = self.parts[row["CloneID"]][1]
                self.assertIn(row["AlleleSequence"], (insert, substituted(insert, TARGET)))
        self.assertEqual(
            summary["primer_removal"],
            {
                "amplicon_length": LEFT + INSERT + RIGHT,
                "right_primers_reverse_complemented": False,
                "markers_by_right_primer": {"located": len(self.loci)},
                "rows_merged": 2,
                "rows_merged_across_allele_groups": 0,
                "rows_right_primer_removed": 2 * len(self.loci) + 4,
                "rows_right_primer_kept_target": 0,
                "rows_right_primer_kept_short": 0,
                "rows_right_primer_kept_collision": 0,
                "markers_right_primer_kept": 0,
                "rows_right_primer_kept": [],
            },
        )
        self.assertEqual(summary["rows"], 2 * len(self.loci) + 2)
        self.assertEqual(summary["reads_in_emitted_rows"], sum(sum(reads) for reads in rows.values()))

    def variants_of(self, table, sequence):
        return next(row["Variants"] for row in table if row["AlleleSequence"] == sequence)

    def test_known_target_alleles_and_events_before_and_after_primer_removal(self):
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        insert = parts[1]
        # Fixed simulated truth: the target is G/T at full position 31, insert
        # position 11. Expected events are literal Ref coordinates, independent
        # of the aligner and annotation helpers being tested.
        self.assertEqual(insert, "ATACACGTCAGCACGAAACTTGTTGGCCCAGT")
        alt = substituted(insert, TARGET)
        cases = [
            (insert[:4] + insert[6:], "RefMatch", "22:TAC>T;overhang=2", "2:TAC>T", "indel"),
            (alt[:4] + alt[6:], "AltMatch", "22:TAC>T;31:G>T;overhang=2", "2:TAC>T;11:G>T", "indel"),
            (insert[:4] + "AG" + insert[4:], "RefMatch", "24:C>CAG;clip=2", "4:C>CAG", "indel"),
            (alt[:4] + "AG" + alt[4:], "AltMatch", "24:C>CAG;31:G>T;clip=2", "4:C>CAG;11:G>T", "indel"),
            (insert[:10] + insert[11:], "Other", "30:AG>A;overhang=1", "10:AG>A", "indel"),
            (alt[:17] + alt[19:], "AltMatch", "31:G>T;37:AAC>A;overhang=2", "11:G>T;17:AAC>A", "indel"),
            (substituted(insert, 25), "RefMatch", "46:G>T", "26:G>T", "snp"),
        ]
        counts = {locus.ref_tag: (40, 0), locus.alt_tag: (0, 30)}
        counts.update({tag_of(parts, row): (9, 11) for row, *_ in cases})
        with tempfile.TemporaryDirectory() as directory:
            for trimmed in (False, True):
                with self.subTest(remove_primers=trimmed):
                    summary, table = self.write({locus.marker: counts}, trimmed, directory)
                    by_sequence = {row["AlleleSequence"]: row for row in table if row["CloneID"] == locus.marker}
                    for insert_row, category, full_events, trimmed_events, marker_type in cases:
                        sequence = insert_row if trimmed else tag_of(parts, insert_row)
                        row = by_sequence[sequence]
                        self.assertEqual(row["AlleleID"], f"{locus.marker}|{category}")
                        self.assertEqual(row["Variants"], trimmed_events if trimmed else full_events)
                        self.assertEqual(row["MarkerType"], marker_type)
                        self.assertEqual((row["s0"], row["s1"]), ("9", "11"))
                    self.assertEqual(summary["reads_in_emitted_rows"], 70 + 20 * len(cases))
                    if trimmed:
                        self.assertEqual(summary["primer_removal"]["rows_merged_across_allele_groups"], 0)

    def test_rescue_off_can_misclassify_an_indel_that_passes_assignment(self):
        # A known Alt haplotype has an insertion upstream of its target. The
        # base at the old offset happens to be Ref, despite passing the default
        # 80% identity filter. Primer removal cannot repair this fixed-offset
        # interpretation. Exercise all four switch combinations through FASTQ.
        ref = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACT"
        target = 65
        alt = ref[:target] + "A" + ref[target + 1:]
        indel = (alt[:60] + "C" + alt[60:])[:len(ref)]
        self.assertEqual((ref[target], indel[target], indel[target + 1]), ("T", "T", "A"))
        locus = mp.Locus(0, "late", ref[:20], "", "T", "A", target, ref, alt)
        self.assertEqual(mp.select_marker(indel, [0], [locus], 16, gap_band=0), (0, "assigned"))
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            tags = root / "tags.csv"
            mp.write_reference_tags(tags, [locus])
            fastqs = root / "fastq"
            fastqs.mkdir()
            with (fastqs / "sample.fastq").open("w") as handle:
                for number, sequence in enumerate([ref] * 40 + [alt] * 40 + [indel] * 40):
                    handle.write(f"@r{number}\n{sequence}\n+\n{'I' * len(sequence)}\n")
            for rescue in ("on", "off"):
                for trimmed in ("on", "off"):
                    with self.subTest(gapped_rescue=rescue, remove_primers=trimmed):
                        output = root / "madc.csv"
                        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                            mp.main([
                                "generate", "--fastq-dir", str(fastqs), "--reference-tags", str(tags),
                                "--output", str(output), "--jobs", "1", "--gapped-rescue", rescue,
                                "--remove-primers", trimmed,
                            ])
                        with output.open(newline="") as handle:
                            rows = list(csv.DictReader(handle))
                        row = next(row for row in rows if row["AlleleSequence"] == (indel[20:] if trimmed == "on" else indel))
                        self.assertEqual(row["AlleleID"], "late|AltMatch" if rescue == "on" else "late|RefMatch")
                        self.assertEqual(row["sample"], "40")
                        self.assertEqual(sum(int(row["sample"]) for row in rows), 120)
                        if rescue == "on":
                            self.assertEqual(row["Variants"], "40:A>AC;46:T>A;clip=1" if trimmed == "on" else "60:A>AC;66:T>A;clip=1")
                            self.assertEqual(row["MarkerType"], "indel")
                        else:
                            self.assertEqual(row["MarkerType"], "snp")
                            self.assertNotIn("clip=", row["Variants"])
                            self.assertNotIn("46:T>A" if trimmed == "on" else "66:T>A", row["Variants"])

    def test_gapped_reading_of_the_full_tag_is_kept_after_the_primer_that_verified_it_is_cut(self):
        # A deletion and an insertion of three bases each: the row keeps the Ref length.  On the full
        # tag the primer bases after the insertion verify the reading; the trimmed row has too few
        # bases left to verify it again, so the decision made on the full tag is the one used.
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        insert = parts[1]
        row_insert = insert[:12] + insert[15:21] + "TGA" + insert[21:]
        tag = tag_of(parts, row_insert)
        rows = {locus.marker: {locus.ref_tag: (40, 0), locus.alt_tag: (0, 30), tag: (9, 9)}}
        with tempfile.TemporaryDirectory() as directory:
            _, on = self.write(rows, True, directory)
            _, off = self.write(rows, False, directory)
        full = mp.variant_events(locus, tag, GAP_BAND)
        self.assertEqual([event[0] for event in full], ["del", "ins"])
        self.assertEqual(self.variants_of(off, tag), mp.format_variants(full))
        moved = [(kind, position - LEFT, ref_allele, alt_allele) for kind, position, ref_allele, alt_allele in full]
        self.assertEqual(self.variants_of(on, row_insert), mp.format_variants(moved))
        self.assertEqual(len(row_insert), INSERT)

    def test_designed_insertion_that_pushes_the_alt_primer_out_of_the_tag(self):
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        insert = parts[1]
        alt_insert = insert[:TARGET] + "ACGTTGCAAT" + insert[TARGET:]
        design = dataclasses.replace(locus, alt_tag=tag_of(parts, alt_insert), alt_base=alt_insert[TARGET])
        self.assertNotEqual(design.ref_base, design.alt_base)
        loci = [design] + self.loci[1:]
        results = [
            mp.SampleResult(mp.Sample(name, name, "unused.fastq", {}), counts, {}, {}, {}, {})
            for name, counts in (("s0", {(0, design.ref_tag): 40}), ("s1", {(0, design.alt_tag): 30}))
        ]
        with tempfile.TemporaryDirectory() as directory:
            madc = Path(directory) / "madc.csv"
            mp.write_madc(madc, loci, results, mp.EvidenceRule(1, 20, 0, 0, 0, 5, 0.0), mp.OutputOptions(remove_primers=True), GAP_BAND)
            with open(madc, newline="") as handle:
                ref_row, alt_row = [row for row in csv.DictReader(handle) if row["CloneID"] == design.marker]
            # The Ref row is cut at its primer; the Alt row fills the tag and stops two bases short of its own.
            self.assertEqual(ref_row["AlleleSequence"], insert)
            self.assertEqual(alt_row["AlleleSequence"], alt_insert[: TAG - LEFT])
            expected = mp.format_variants(mp._describe(insert, alt_insert[: TAG - LEFT], GAP_BAND, True))
            self.assertEqual((alt_row["Variants"], alt_row["MarkerType"]), (expected, "indel"))
            self.assertRegex(alt_row["Variants"], r"^\d+:[ACGT]>[ACGT]{11};clip=2$")
            self.assertIsNone(mp.events_either_way(insert, alt_insert[: TAG - LEFT], GAP_BAND))
            if not HAS_NUMPY:
                self.skipTest("the rest runs call: numpy not installed (pip install 'madcats[call]')")
            # call finds the designed insertion as the target, from the table alone and with the panel.
            tags = Path(directory) / "tags.csv"
            mp.write_reference_tags(tags, loci)
            for options in ([], ["--reference-tags", str(tags)]):
                prefix = Path(directory) / "calls"
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    mp.main(["call", "--madc", str(madc), "--output-prefix", str(prefix), "--jobs", "1", *options])
                with open(str(prefix) + ".targets.vcf") as handle:
                    records = [line.split("\t") for line in handle if line.startswith(design.marker + "\t")]
                self.assertEqual(len(records), 1, options)
                position, anchor, inserted = alt_row["Variants"].split(";")[0].replace(">", ":").split(":")
                self.assertEqual(records[0][1:5], [position, design.marker, anchor, inserted])
            # Without the Variants column the two tags' lengths alone do not say where they end:
            # no target record, and the QC file says why.
            plain = Path(directory) / "plain.csv"
            mp.write_madc(plain, loci, results, mp.EvidenceRule(1, 20, 0, 0, 0, 5, 0.0),
                          mp.OutputOptions(remove_primers=True, annotations=False), GAP_BAND)
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                mp.main(["call", "--madc", str(plain), "--output-prefix", str(prefix), "--jobs", "1"])
            with open(str(prefix) + ".targets.vcf") as handle:
                self.assertEqual([line for line in handle if line.startswith(design.marker + "\t")], [])
            with open(str(prefix) + ".qc.json") as handle:
                self.assertEqual(json.load(handle)["vcfs"]["target"]["targets_skipped_tags_differ_in_length"], 1)

    def test_low_count_unresolved_row_cannot_poison_merged_clean_or_canonical_row(self):
        left = "ACGTACGTACGTACGTACGT"
        body = "GCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTATTTAAA"
        right = "CCCGGGTTTAAACCCGGGT"
        ref = left + body + right
        alt = left + body[:15] + ("C" if body[15] != "C" else "G") + body[16:] + right
        locus = mp.Locus(0, "m1", left, right, ref[35], alt[35], 35, ref, alt)
        site = (len(left) + len(body), right)
        clean_ins = ref[:40] + "A" + ref[40:80]
        noisy_ins = ref[:40] + "A" + ref[40:72] + "T" + ref[72:79]
        rows = [(0, "Ref", ref), (1, "Alt", alt), (2, "RefMatch", clean_ins), (2, "RefMatch", noisy_ins)]
        counts = {ref: [100], alt: [100], clean_ins: [500], noisy_ins: [3]}
        shown, _, trimmed_counts, readings = mp.trim_locus_rows(locus, rows, counts, site, GAP_BAND, Counter())
        trimmed = clean_ins[len(left) : len(left) + mp.right_primer_cut(locus, clean_ins, site, GAP_BAND)[0]]
        self.assertEqual(trimmed_counts[trimmed], [503])
        self.assertIsNone(readings[trimmed][2])
        events = mp._describe(shown.ref_tag, trimmed, GAP_BAND, *readings[trimmed])
        self.assertEqual(mp.marker_type_label(shown, trimmed, GAP_BAND, events), "indel")
        # Designed-indel marker: an Other row colliding with the canonical Alt row keeps its right primer
        # while the canonical Alt row stays cleanly trimmed and uncorrupted.
        alt_ins = ref[:35] + "A" + ref[35:80]
        locus_di = mp.Locus(0, "m2", left, right, ref[35], "A", 35, ref, alt_ins)
        noisy_alt = alt_ins[:72] + "T" + alt_ins[72:80]
        tally_di = Counter()
        shown_di, tr_di, trimmed_counts_di, readings_di = mp.trim_locus_rows(
            locus_di,
            [(0, "Ref", ref), (1, "Alt", alt_ins), (3, "AltMatch", noisy_alt)],
            {ref: [100], alt_ins: [500], noisy_alt: [3]},
            site,
            GAP_BAND,
            tally_di,
        )
        # Same allele group ("alt"): merges into canonical Alt cleanly without marking Alt unresolved.
        self.assertEqual(trimmed_counts_di[shown_di.alt_tag], [503])
        self.assertIsNone(readings_di[shown_di.alt_tag][2])
        alt_events = mp._describe(shown_di.ref_tag, shown_di.alt_tag, GAP_BAND, *readings_di[shown_di.alt_tag])
        self.assertEqual(mp.marker_type_label(shown_di, shown_di.alt_tag, GAP_BAND, alt_events), "indel")
        # Different allele groups (e.g. AltMatch and Other) that would become the same insert keep
        # their right primer and stay two separate rows so no read changes allele group.
        snp_body = body[:10] + ("A" if body[10] != "A" else "T") + body[11:]
        s_alt = left + snp_body + right[:-1] + "A"
        s_other = left + snp_body + right[:-1] + "C"
        tally_col = Counter()
        kept_col = {}
        _, tr_col, counts_col, _ = mp.trim_locus_rows(
            locus,
            [(0, "Ref", ref), (1, "Alt", alt), (3, "AltMatch", s_alt), (4, "Other", s_other)],
            {ref: [100], alt: [100], s_alt: [15], s_other: [80]},
            site,
            GAP_BAND,
            tally_col,
            kept=kept_col,
        )
        self.assertEqual(tally_col["rows_merged_across_allele_groups"], 0)
        self.assertEqual(tally_col["rows_right_primer_kept_collision"], 2)
        self.assertEqual(kept_col, {s_alt[len(left):]: "collision", s_other[len(left):]: "collision"})
        col_by_seq = {seq: (cat, counts_col[seq]) for _, cat, seq in tr_col}
        self.assertEqual(col_by_seq[s_alt[len(left):]], ("AltMatch", [15]))
        self.assertEqual(col_by_seq[s_other[len(left):]], ("Other", [80]))

    def test_rows_that_keep_their_right_primer_are_listed_in_the_qc_and_counted_in_the_notice(self):
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        kept = tag_of(parts, parts[1][: TARGET - 2])   # a short product: the cut would remove the base its category came from
        canonical = {locus.ref_tag: (40, 0), locus.alt_tag: (0, 30)}
        with tempfile.TemporaryDirectory() as directory:
            summary, table = self.write({locus.marker: {**canonical, kept: (12, 9)}}, True, directory)
            clean, _ = self.write({locus.marker: canonical}, True, directory)
        removal = summary["primer_removal"]
        row = next(row for row in table if row["AlleleSequence"] == kept[LEFT:])
        self.assertEqual(
            removal["rows_right_primer_kept"],
            [{"marker": locus.marker, "allele_id": row["AlleleID"], "sequence": kept[LEFT:], "reason": "target"}],
        )
        self.assertEqual(removal["rows_right_primer_kept_target"], 1)
        notice = mp.primer_removal_notice(removal, len(self.loci))
        self.assertIn("rows that kept their right primer: 1 (1 to keep the target base, 0 too short to cut, 0 to stay", notice)
        self.assertIn("primer_removal.rows_right_primer_kept", notice)
        # A table whose rows all lost their primers says nothing about kept primers.
        self.assertEqual(clean["primer_removal"]["rows_right_primer_kept"], [])
        self.assertNotIn("kept", mp.primer_removal_notice(clean["primer_removal"], len(self.loci)))

    def test_off_is_the_default_and_adds_nothing_to_the_table_or_its_first_line(self):
        arguments = ["generate", "--fastq-dir", "fastq", "--output", "madc.csv", "--reference-tags", "tags.csv"]
        args = mp.build_parser().parse_args(arguments)
        self.assertEqual(args.remove_primers, "off")
        mp._resolve_generate_defaults(args, self.loci)
        self.assertNotIn("remove_primers", mp._generate_provenance(args))
        args.remove_primers = "on"
        self.assertIn(" remove_primers=on ", mp._generate_provenance(args))
        self.assertFalse(mp.OutputOptions().remove_primers)
        locus = self.loci[0]
        rows = {locus.marker: {locus.ref_tag: (40, 0), locus.alt_tag: (0, 30)}}
        with tempfile.TemporaryDirectory() as directory:
            summary, table = self.write(rows, False, directory)
        self.assertNotIn("primer_removal", summary)
        self.assertEqual(table[0]["AlleleSequence"], locus.ref_tag)

    @unittest.skipUnless(EXAMPLE.is_dir(), "example data not present")
    def test_generate_refuses_a_table_without_primers_and_without_variants(self):
        with tempfile.TemporaryDirectory() as directory:
            tags, table = Path(directory) / "tags.csv", Path(directory) / "madc.csv"
            arguments = ["generate", "--fastq-dir", str(EXAMPLE / "fastq"), "--reference-tags", str(tags), "--jobs", "1",
                         "--output", str(table), "--remove-primers", "on"]
            captured = io.StringIO()
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(captured):
                mp.main(["design", "--primers", str(EXAMPLE / "primers.csv"), "--probe-design",
                         str(EXAMPLE / "probe_design.tsv"), "--output", str(tags)])
                with self.assertRaises(SystemExit):
                    mp.main(arguments + ["--annotations", "off"])
                self.assertFalse(table.exists())
                self.assertIn("cannot be combined with --annotations off", captured.getvalue())
                mp.main(arguments)                       # annotations are on by default
            with open(table, newline="") as handle:
                self.assertIn("Variants", next(csv.reader(handle)))
        self.assertIn("Removed primers:", captured.getvalue())

    def test_every_row_rebuilds_from_its_ref_row_and_variants_and_no_read_changes_allele(self):
        rng = random.Random(11)
        rows_by_marker = {}
        for locus in self.loci[:12]:
            parts = self.parts[locus.marker]
            rows = {locus.ref_tag: (rng.randint(5, 40), rng.randint(0, 40)), locus.alt_tag: (rng.randint(0, 40), rng.randint(5, 40))}
            for _ in range(25):
                insert = substituted(parts[1], TARGET) if rng.random() < 0.5 else parts[1]
                for _ in range(rng.randint(0, 2)):
                    insert = substituted(insert, rng.randrange(INSERT))
                kind = rng.choice(("none", "none", "deletion", "insertion"))
                at = rng.randrange(0, INSERT - 3)
                size = rng.randint(1, 4)
                if kind == "deletion":
                    insert = insert[:at] + insert[at + size :]
                elif kind == "insertion":
                    insert = insert[:at] + dna(rng, size) + insert[at:]
                left = substituted(parts[0], rng.randrange(LEFT)) if rng.random() < 0.2 else parts[0]
                rows.setdefault(tag_of(parts, insert, left=left), (rng.randint(5, 30), rng.randint(0, 30)))
            rows_by_marker[locus.marker] = rows
        with tempfile.TemporaryDirectory() as directory:
            summary, on = self.write(rows_by_marker, True, directory)
            _, off = self.write(rows_by_marker, False, directory)
            with open(Path(directory) / "madc_on.variants.csv", newline="") as handle:
                sidecar = defaultdict(list)
                for line in csv.DictReader(handle):
                    event = (line["Type"], int(line["Position"]), line["Ref"], line["Alt"])
                    sidecar[(line["CloneID"], line["AlleleSequence"])].append(event)
        ref_rows = {row["CloneID"]: row["AlleleSequence"] for row in on if row["AlleleID"].endswith("|Ref")}
        for row in on:
            events = sidecar[(row["CloneID"], row["AlleleSequence"])]
            self.assertEqual(rebuild(ref_rows[row["CloneID"]], events), row["AlleleSequence"], row["Variants"])
            self.assertEqual(mp.format_variants(events), row["Variants"])
            # The Variants cell alone gives the events back.
            self.assertEqual(mp.parse_variants(row["Variants"], ref_rows[row["CloneID"]], row["AlleleSequence"]), events)

        def reads_by_allele(table):
            totals = defaultdict(int)
            for row in table:
                group = mp.ALLELE_GROUP[mp.allele_type(row["AlleleID"])]
                for sample in ("s0", "s1"):
                    totals[(row["CloneID"], group, sample)] += int(row[sample])
            return totals

        self.assertEqual(summary["primer_removal"]["rows_merged_across_allele_groups"], 0)
        self.assertEqual(reads_by_allele(on), reads_by_allele(off))
        self.assertGreater(summary["primer_removal"]["rows_merged"], 5)
        self.assertLess(len(on), len(off))


if __name__ == "__main__":
    unittest.main()
