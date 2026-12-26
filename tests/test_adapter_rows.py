"""Tests of ``generate --adapter``: the rows that contain the adapter are listed, and nothing else changes."""
import tempfile
import unittest

import madcats as mp
import test_remove_primers as rp

ADAPTER = rp.ADAPTER[:8]   # the shortest --adapter accepts


class AdapterRowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.loci, cls.parts = rp.make_panel()

    write = rp.TableTests.write

    def rows(self):
        """One marker's rows: its Ref and Alt tags and three products that run into the adapter.

        ``no_primer`` reaches the adapter 4 bases into the insert, before the target.  ``in_primer`` is a short
        product whose right primer covers the target position.  ``after_target`` is a short product that
        holds the target.
        """
        locus = self.loci[0]
        parts = self.parts[locus.marker]
        no_primer = (parts[0] + parts[1][:4] + rp.ADAPTER + parts[1])[: rp.TAG]
        in_primer = rp.tag_of(parts, parts[1][: rp.TARGET - 2])
        after_target = rp.tag_of(parts, parts[1][: rp.TARGET + 3])
        rows = {locus.ref_tag: (40, 0), locus.alt_tag: (0, 30), no_primer: (5, 6), in_primer: (12, 9), after_target: (7, 8)}
        return locus, {locus.marker: rows}, no_primer, in_primer, after_target

    def test_rows_with_the_adapter_are_listed_with_primers_kept(self):
        locus, rows, no_primer, in_primer, after_target = self.rows()
        with tempfile.TemporaryDirectory() as directory:
            summary, table = self.write(rows, False, directory, adapter=ADAPTER)
            plain_summary, plain_table = self.write(rows, False, directory)
        found = summary["adapter_rows"]
        self.assertEqual((found["adapter"], found["rows"], found["reads"], found["markers"]), (ADAPTER, 3, 47, 1))
        self.assertEqual((found["rows_target_not_before_adapter"], found["reads_target_not_before_adapter"]), (1, 11))
        self.assertEqual(found["markers_with_adapter_in_design"], [])
        listed = {row["sequence"]: row for row in found["rows_listed"]}
        self.assertEqual(set(listed), {no_primer, in_primer, after_target})
        for sequence, row in listed.items():
            written = next(line for line in table if line["AlleleSequence"] == sequence)
            self.assertEqual((row["marker"], row["allele_id"]), (locus.marker, written["AlleleID"]))
            self.assertEqual(row["position"], sequence.index(ADAPTER) + 1)
        self.assertFalse(listed[no_primer]["target_before_adapter"])
        # The target position of this row lies in its misplaced right primer, which is still before the adapter.
        self.assertTrue(listed[in_primer]["target_before_adapter"])
        self.assertTrue(listed[after_target]["target_before_adapter"])
        # The option only lists rows: the table is the one generate writes without it.
        self.assertEqual(table, plain_table)
        self.assertNotIn("adapter_rows", plain_summary)

    def test_rows_are_searched_as_the_table_shows_them(self):
        # With primers removed, MADCATS cuts ``after_target`` at its primer, so that row no longer holds the adapter.
        _, rows, _, _, after_target = self.rows()
        with tempfile.TemporaryDirectory() as directory:
            summary, table = self.write(rows, True, directory, adapter=ADAPTER)
        found = summary["adapter_rows"]
        with_adapter = [line["AlleleSequence"] for line in table if ADAPTER in line["AlleleSequence"]]
        self.assertEqual(sorted(row["sequence"] for row in found["rows_listed"]), sorted(with_adapter))
        cut = after_target[rp.LEFT : rp.LEFT + rp.TARGET + 3]
        self.assertIn(cut, [line["AlleleSequence"] for line in table])
        self.assertNotIn(cut, with_adapter)
        for row in found["rows_listed"]:
            self.assertEqual(row["position"], row["sequence"].index(ADAPTER) + 1)

    def test_marker_whose_design_holds_the_sequence_is_not_searched(self):
        locus, rows, _, _, _ = self.rows()
        from_the_insert = self.parts[locus.marker][1][12:24]
        with tempfile.TemporaryDirectory() as directory:
            summary, _ = self.write(rows, False, directory, adapter=from_the_insert)
        found = summary["adapter_rows"]
        self.assertEqual((found["rows"], found["markers_with_adapter_in_design"]), (0, [locus.marker]))
        self.assertEqual(mp.adapter_rows_notice(found), f"Found adapter {from_the_insert} in 0 rows. Skipped 1 markers whose Ref or Alt row holds it.")

    def test_notice(self):
        _, rows, _, _, _ = self.rows()
        with tempfile.TemporaryDirectory() as directory:
            summary, _ = self.write(rows, False, directory, adapter=ADAPTER)
        notice = mp.adapter_rows_notice(summary["adapter_rows"])
        self.assertEqual(
            notice,
            f"Found adapter {ADAPTER} in 3 rows at 1 markers (47 reads; target not before the adapter in 1 rows). "
            "See adapter_rows in the QC file.",
        )

    def test_no_adapter_is_the_default_and_adds_nothing_to_the_first_line(self):
        arguments = ["generate", "--fastq-dir", "fastq", "--output", "madc.csv", "--reference-tags", "tags.csv"]
        args = mp.build_parser().parse_args(arguments)
        self.assertIsNone(args.adapter)
        mp._resolve_generate_defaults(args, self.loci)
        self.assertNotIn("adapter", mp._generate_provenance(args))
        self.assertEqual(mp.OutputOptions().adapter, "")
        args.adapter = ADAPTER.lower()
        self.assertIn(f" adapter={ADAPTER} ", mp._generate_provenance(args))

    def test_generate_refuses_an_adapter_that_is_too_short_or_not_dna(self):
        arguments = ["generate", "--fastq-dir", "fastq", "--output", "madc.csv", "--reference-tags", "tags.csv", "--adapter"]
        for adapter in ("ACCGATC", "ACCGATCTN"):
            with self.assertRaises(mp.MadcError):
                mp.run_generate(mp.build_parser().parse_args(arguments + [adapter]))


if __name__ == "__main__":
    unittest.main()
