"""``madcats call``: genotype calls and VCFs from a MADC count table.

The command reads a MADC (from ``generate``, a vendor delivery or HapApp),
estimates each sample's genotype at every marker, and writes one VCF per
requested type:

``target``     one record per marker for the variant the panel was designed
               for.  Reads of the Ref and RefMatch rows count for the
               reference allele, and reads of the Alt and AltMatch rows
               count for the alternate allele.  Reads of Other rows are
               left out.
``all``        the target records plus one record for every other position
               of the tag where a row shows a base substitution.
``haplotype``  one record per marker whose alleles are the complete tag
               sequences (microhaplotypes).

By default, coordinates are marker-local: CHROM is the marker (CloneID) and
POS is a 1-based position on its Ref tag.  ``--genome-positions`` takes a
table of each marker's chromosome, target position and strand, and the
command then writes the records on the forward strand of the genome
(``genome_frame``).

The model
---------
One model calls every record, whatever its number of alleles and whatever
the ploidies of the samples.  The user gives the ploidy, and the command
learns the rest from the table.  The model has four parts, and each part is
a section of this file.  The references are at the end of this docstring.

One marker.  A marker has two or more alleles, and a genotype is one dosage
per allele.

    Reads follow a Dirichlet-multinomial distribution.  At two alleles this
    is the beta-binomial read model of updog (Gerard et al. 2018).  polyRAD
    (Clark et al. 2019) also uses a beta-binomial, without an allelic bias
    and with a contamination rate in place of the background rate.
    The background rate is the chance that a read shows an allele that the
    sample does not carry.  It does what the sequencing-error rate does in
    other genotype callers.
    A two-allele marker has an allelic bias in the form of Gerard et al.
    (2018).  A bias h changes an expected read share s into
    s / (h (1 - s) + s), and it is applied after the background rate.
    A sample whose reads fit no genotype is an outlier.  The outlier class
    is a second mixture component under which every split of the reads is
    equally likely.
    The genotype prior is the Dirichlet-multinomial with an inbreeding
    coefficient F (Balding and Nichols 1995).  It is written as a Polya urn
    (Eggenberger and Polya 1923) so that negative F can be sampling without
    replacement.  At F = 0 it is Hardy-Weinberg.
    Values are fitted by expectation-maximization (Dempster et al. 1977).
    Two parts are new here.  ``sum_over_genotypes`` is an exact sum over
    all genotypes by convolution over the alleles.  It works because the
    read model and the prior are both products of one factor per allele.
    The scale of negative F (``urn_step``) is chosen so that one value
    means the same at every ploidy.
    ``PRIOR_FLOOR``, ``OUTLIER_SHARE`` and ``LOG_BIAS_LIMIT`` are set by
    hand.  Varying each of them in tests had little effect.

Values learned from the table (``learn_table_model``).  The command learns
the overdispersion, the background rate, the spread of the allelic bias
over markers and the typical F with its width.  A spread of 0 means the
table shows no bias.  Each value is the one under which the reads of the
two-allele markers that pass 1 kept are most probable, with every marker's
genotypes, frequencies, F and bias summed or fitted out.  This is empirical
Bayes.  F is learned only from markers where both alleles are among the
most probable genotypes of samples of ploidy 2 and more with two reads or
more.

    The log-bias and the F of a marker are taken to be normally distributed
    over the markers of a table, which is new here.
    The lists of values searched, the numbers of markers and samples used,
    and the tolerance to which a marker's evidence is integrated over its
    bias (``bias_profile``) are numerical choices and not part of the
    model.

Neighbors (``find_neighbors``, ``call_marker_with_neighbors``).  In a
table that mixes families, groups or a cline, one allele frequency per
marker fits no sample well.  A sample's frequency at a marker is the mean
expected share of the allele among its neighbors, which are the samples
most similar to it across markers.

    Borrowing from the most similar samples is k-nearest-neighbor
    imputation (Money et al. 2015, for genotypes).  Giving each sample its
    own allele frequencies is the usual way to allow for population
    structure.  polyRAD and PCAngsd get them from principal components.
    The number of neighbors is chosen by likelihood on markers that played
    no part in ranking the neighbors, which is cross-validation.  Choosing
    it for each sample, and not once for the table, is new here.
    Each sample's frequencies are set once, from the first call of the
    marker, and only F is fitted again, without the table's typical F.
    Recomputing the frequencies on every pass could cycle without settling.
    The table's frequency counts as one more neighbor, which keeps a
    frequency away from 0 when no neighbor carries an allele.  This weight
    is set by hand.  Counting it as 0, 1 or 2 neighbors changed accuracy by
    0.2 points at most.  ``NEIGHBOR_COUNTS`` are the numbers a sample may
    choose from.

Effective ploidy.  ``effective_ploidy`` calls a two-allele marker at each
even ploidy that divides the samples' ploidy and reports the one under
which its reads are most probable.  A tag that reads one subgenome of an
allopolyploid behaves as a marker of lower ploidy.  polyRAD chooses among
``possiblePloidies`` per locus in a similar way (Clark et al. 2019).

The per-sample work is done on numpy arrays with one row per sample, one
block of samples of the same ploidy at a time.  The sums over genotypes
are done on the log scale, because on the plain scale a sample with a few
thousand reads over three or more alleles can underflow to zero.

The model was compared with updog 2.1.7 and polyRAD 2.0.1 on simulated and
real tables.  docs/DEVELOPMENT.md has the results.

Two passes over the MADC
------------------------
The command reads the table twice and never holds all of it, so memory
depends on the number of samples and not on the number of markers.

Pass 1  reads every marker once and keeps the target read counts of a fixed
        number of them (``--learning-markers``), chosen by a hash of the marker
        ID so that the choice does not depend on the order of the table.  The
        read model and each sample's neighbors are learned from those.
Pass 2  reads the table again, calls a batch of markers at a time in worker
        processes and writes the batch before reading the next.

When a marker's rows are not together in the MADC, the command cannot read
one marker at a time.  It holds the table in memory instead and prints a
note.

What a record carries
---------------------
Every sample with reads gets its most probable genotype at its own ploidy
(GT).  GQ and MPP say how probable it is that the whole genotype is right, DS
is the posterior mean number of copies of each alternate allele, and OP is
the probability that the sample's reads at the record fit no genotype at all.
Records with two alleles also carry GP and PL.  INFO carries the allele
counts of the called genotypes (AC, AN), the reads of each allele (AD, DP),
the allele frequencies from the samples' dosages (AF), the inbreeding F and
the number of probable outliers (NOUT), and for target and other two-allele
records the allelic bias (BIAS) and the effective ploidy (EP, EPQ).

Reading map
-----------
Input                       ``madc_layout``, ``markers_in_file_order``,
                            ``read_ploidy_table``, ``read_genome_positions``
What each VCF type counts   ``resolve_target``, ``RowReading``,
                            ``genome_frame``
The model of one marker     ``call_marker``
Values learned              ``learn_table_model``
Neighbors                   ``find_neighbors``
Effective ploidy            ``effective_ploidy``
Pass 1                      ``scan_table``, ``learn_table``
VCF records                 ``process_marker``, ``format_record``,
                            ``vcf_header``
Command line                ``run_call``, ``add_call_command``

This module needs numpy.  The MADC readers and the tag alignment shared with
``generate`` stay in ``madcats``.

References
----------
Balding DJ, Nichols RA (1995) Genetica 96:3-12.
Clark LV, Lipka AE, Sacks EJ (2019) G3 9(3):663-673.
    doi:10.1534/g3.118.200913
Dempster AP, Laird NM, Rubin DB (1977) J R Stat Soc B 39:1-38.
Eggenberger F, Polya G (1923) Z Angew Math Mech 3:279-289.
Gerard D, Ferrao LFV, Garcia AAF, Stephens M (2018) Genetics
    210(3):789-807.  doi:10.1534/genetics.118.301468
Money D, Gardner K, Migicovsky Z, Schwaninger H, Zhong G-Y, Myles S (2015)
    G3 5(11):2383-2390.  doi:10.1534/g3.115.021667
Schwarz G (1978) Ann Stat 6(2):461-464.
Tan A, Abecasis GR, Kang HM (2015) Bioinformatics 31(13):2202-2204.
    doi:10.1093/bioinformatics/btv112
"""

from __future__ import annotations

import argparse
import array
import csv
import dataclasses
import datetime as dt
import functools
import hashlib
import heapq
import itertools
import math
import os
import re
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
from typing import (
    Callable, Dict, Iterable, Iterator, List, NamedTuple, Optional, Sequence, Set, Tuple, Union,
)

import numpy as np

from madcats import (
    ANNOTATION_COLUMNS,
    GAP_BAND_DEFAULT,
    IUPAC_BASES,
    VARIANTS_COLUMN,
    CountOverflowCheck,
    Locus,
    MadcError,
    __version__,
    _default_jobs,
    _designed_events,
    _write_json,
    allele_type,
    events_either_way,
    is_madc_header,
    load_reference_tags,
    madc_identity_columns,
    madc_read_counts,
    madc_sample_start,
    nonnegative_int,
    open_text,
    parse_variants,
    positive_int,
    read_dict_rows,
    require_columns,
    reverse_complement,
    variant_events,
)


# ---------------------------------------------------------------------------
# Input: the MADC count table and the ploidy table
# ---------------------------------------------------------------------------

VARIANTS_HEADER = ANNOTATION_COLUMNS[VARIANTS_COLUMN]   # the MADC column that holds each row's events
VCF_TARGET = "target"
VCF_ALL = "all"
VCF_HAPLOTYPE = "haplotype"
VCF_TYPES = (VCF_TARGET, VCF_ALL, VCF_HAPLOTYPE)
VCF_FILE_SUFFIX = {VCF_TARGET: ".targets.vcf", VCF_ALL: ".all.vcf", VCF_HAPLOTYPE: ".haplotypes.vcf"}

REFERENCE_CATEGORIES = ("Ref", "RefMatch")
ALTERNATE_CATEGORIES = ("Alt", "AltMatch")
CONCRETE_BASES = frozenset("ACGT")
VCF_BASES = frozenset("ACGTN")  # the bases VCF allows in an allele (VCF 4.3, section 1.6.1)

DEFAULT_PLOIDY = 2
# By default no genotype with reads is filtered.  In thinned tables the mean MPP matched the share of genotypes
# that agree with the full-depth call down to one read, and a floor on GQ removed heterozygotes far more often
# than homozygotes.
DEFAULT_MIN_DEPTH = 1
DEFAULT_MIN_GENOTYPE_QUALITY = 0
MAX_GENOTYPE_QUALITY = 99
MAX_PHRED_LIKELIHOOD = 99999
# A record is listed in the QC report when at least this share of its reads was left out.
NOTABLE_EXCLUDED_READ_SHARE = 0.10


class MadcRow(NamedTuple):
    """One allele row of a MADC: its ID, category (Ref, Alt, RefMatch, AltMatch or Other),
    tag sequence and read count in each sample.  ``variants`` is the row's Variants cell
    when the table has that column (one written by ``generate`` with annotations)."""

    allele_id: str
    category: str
    sequence: str
    counts: Tuple[int, ...]
    variants: Optional[str] = None


class GenomePosition(NamedTuple):
    """Where a marker's target lies on the genome: one line of ``--genome-positions``.

    ``position`` is 1-based.  ``reverse`` is True for a marker whose tags are
    the reverse complement of the genome's forward strand.
    """

    chromosome: str
    position: int
    reverse: bool


@dataclasses.dataclass
class MarkerTask:
    """Everything needed to call one marker.

    ``design_ref_tag``, ``design_alt_tag`` and ``declared_target_position``
    (1-based) come from ``--reference-tags`` and are empty or None when the
    marker has no entry there.  The Ref and Alt rows are then used instead.
    ``genome_position`` is the marker's line of ``--genome-positions``, or
    None.
    """

    clone_id: str
    rows: List[MadcRow]
    design_ref_tag: str = ""
    design_alt_tag: str = ""
    declared_target_position: Optional[int] = None
    genome_position: Optional[GenomePosition] = None


MarkerRows = Tuple[str, List[MadcRow]]


@dataclasses.dataclass
class MadcLayout:
    """Where a MADC keeps what ``call`` reads: the sample names and the positions of the columns.

    ``sample_columns`` holds the column of each name in ``sample_names``, and
    ``column_count`` is the width of the header row.
    """

    sample_names: List[str]
    allele_column: int
    clone_column: int
    sequence_column: int
    sample_columns: List[int]
    column_count: int
    variants_column: Optional[int]


def madc_layout(path: Path) -> MadcLayout:
    """Read a MADC's header row (it may follow a vendor's starred preamble)."""
    with open_text(path, "rt") as handle:
        header = next((cells for cells in csv.reader(handle) if is_madc_header(cells)), None)
    if header is None:
        raise MadcError("Could not find an AlleleID header row in MADC file")
    header = [cell.strip() for cell in header]
    allele_column, clone_column, sequence_column = madc_identity_columns(header, path)
    sample_start = madc_sample_start(header)
    sample_names = header[sample_start:]
    if not sample_names or any(not name for name in sample_names):
        raise MadcError(f"MADC has no sample columns, or a sample column without a name: {path}")
    broken = [name for name in sample_names if re.search(r"[\t\r\n]", name)]
    if broken:
        raise MadcError(f"MADC sample names hold a tab or a line break, which a VCF cannot: {broken[0]!r} in {path}")
    repeated = sorted(name for name, occurrences in Counter(sample_names).items() if occurrences > 1)
    if repeated:
        raise MadcError(f"MADC has repeated sample names ({', '.join(repeated[:5])}): {path}")
    variants_column = header.index(VARIANTS_HEADER) if VARIANTS_HEADER in header[:sample_start] else None
    sample_columns = list(range(sample_start, len(header)))
    return MadcLayout(
        sample_names, allele_column, clone_column, sequence_column, sample_columns, len(header), variants_column
    )


# Excel starts a file saved as "CSV UTF-8" with this character.  It is not white space, so it has to be
# removed by name, or it becomes part of the first sample's name.
BYTE_ORDER_MARK = "\ufeff"


def read_sample_list(path: Path) -> List[str]:
    """Read sample names from a file with one name on each line.

    Spaces around a name and empty lines are skipped, and a name listed more
    than once counts once.
    """
    if not path.is_file():
        raise MadcError(f"Sample list not found: {path}")
    with open_text(path, "rt") as handle:
        names = [line.strip() for line in handle.read().lstrip(BYTE_ORDER_MARK).splitlines()]
    return list(dict.fromkeys(name for name in names if name))


def layout_of_samples(layout: MadcLayout, names: Iterable[str], keep: bool) -> MadcLayout:
    """The layout with only the samples in ``names`` (``keep``) or without them.

    The samples stay in the order of the MADC's columns.
    """
    names = set(names)
    chosen = [
        (name, column)
        for name, column in zip(layout.sample_names, layout.sample_columns)
        if (name in names) == keep
    ]
    return dataclasses.replace(
        layout, sample_names=[name for name, _ in chosen], sample_columns=[column for _, column in chosen]
    )


def allele_rows(path: Path, layout: MadcLayout) -> Iterator[Tuple[str, MadcRow]]:
    """Every allele row of a MADC with its marker's ID, in the order of the file.

    A row's category comes from its AlleleID as ``madcats.allele_type`` reads
    it.  Rows with an empty sequence are kept, so that a marker with only empty
    rows is still seen.  A row's counts are those of the layout's samples.
    """
    column_count = layout.column_count
    with open_text(path, "rt") as handle:
        table = csv.reader(handle)
        for cells in table:
            if is_madc_header(cells):
                break
        for cells in table:
            if len(cells) <= layout.allele_column or not cells[layout.allele_column].strip():
                continue
            cells = cells + [""] * (column_count - len(cells))
            allele_id = cells[layout.allele_column].strip()
            variants = None
            if layout.variants_column is not None:
                variants = cells[layout.variants_column].strip() or None
            counts = madc_read_counts([cells[column] for column in layout.sample_columns], path)
            sequence = cells[layout.sequence_column].strip().upper()
            yield cells[layout.clone_column].strip(), MadcRow(
                allele_id, allele_type(allele_id), sequence, tuple(counts), variants
            )


def markers_in_file_order(path: Path, layout: MadcLayout) -> Iterator[MarkerRows]:
    """Each run of consecutive rows of one marker.  A marker whose rows are apart comes more than once."""
    for clone_id, rows in itertools.groupby(allele_rows(path, layout), key=lambda id_and_row: id_and_row[0]):
        yield clone_id, [row for _, row in rows]


def markers_held_in_memory(path: Path, layout: MadcLayout) -> List[MarkerRows]:
    """Every marker with all its rows, for a MADC whose markers' rows are not together.

    Markers keep the order in which they first appear.
    """
    rows_by_marker: Dict[str, List[MadcRow]] = {}
    for clone_id, row in allele_rows(path, layout):
        rows_by_marker.setdefault(clone_id, []).append(row)
    return list(rows_by_marker.items())


def read_ploidy_table(path: Path) -> Dict[str, int]:
    """Read sample ploidies from a two-column table: sample name, ploidy.

    Columns are separated by a tab or a comma.  A first line whose second
    column is ``ploidy`` or ``ploidy level``, in any case, is a header and
    skipped.  Any other ploidy that is not a whole number of 1 or more is
    an error, so that a typo such as ``6x``, ``NA``, ``ploidy=4`` or an
    empty cell is not mistaken for a header.
    """
    ploidy_by_sample: Dict[str, int] = {}
    first_line = True
    with open_text(path, "rt") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line_number == 1:
                line = line.lstrip(BYTE_ORDER_MARK)
            fields = [field.strip() for field in re.split(r"[\t,]", line.rstrip("\r\n"))]
            if not any(fields):
                continue
            if len(fields) < 2:
                raise MadcError(f"{path} line {line_number}: expected a sample name and a ploidy")
            name, value = fields[0], fields[1]
            is_header = first_line and value.lower() in ("ploidy", "ploidy level")
            first_line = False
            if is_header:
                continue
            if not re.fullmatch(r"\d+", value):
                raise MadcError(f"{path} line {line_number}: ploidy {value!r} is not a whole number")
            if int(value) < 1:
                raise MadcError(f"{path} line {line_number}: ploidy must be at least 1")
            if name in ploidy_by_sample:
                raise MadcError(f"{path} lists sample {name!r} more than once")
            ploidy_by_sample[name] = int(value)
    return ploidy_by_sample


GENOME_POSITION_COLUMNS = ("CloneID", "Chrom", "Pos", "Strand")
# A name VCF 4.3 allows as CHROM (section 1.4.7).  An ID may hold anything but whitespace and semicolons.
VCF_CHROMOSOME_NAME = re.compile(r"[0-9A-Za-z!#$%&+./:;?@^_|~-][0-9A-Za-z!#$%&*+./:;=?@^_|~-]*")


def vcf_name_problem(name: str, as_chromosome: bool) -> Optional[str]:
    """Why a marker or chromosome name cannot be written in a VCF, or None when it can."""
    if as_chromosome and not VCF_CHROMOSOME_NAME.fullmatch(name):
        return "VCF does not allow it as CHROM (no commas, brackets, quotes or whitespace, and no * or = at the start)"
    if not name or ";" in name or any(character.isspace() for character in name):
        return "VCF does not allow it as ID (no whitespace or semicolons)"
    return None


def read_genome_positions(path: Path) -> Dict[str, GenomePosition]:
    """Read ``--genome-positions``: a table of CloneID, Chrom, Pos and Strand, tab- or comma-separated.

    Pos is the 1-based position of the marker's target on the forward strand
    of the genome, as a VCF of the design gives it: the base of a
    substitution, or the base before an insertion or deletion, which in a
    repeat is in its leftmost place (as ``bcftools norm`` writes it).  Strand is
    ``+`` when the marker's tags read along the forward strand and ``-`` when
    they are its reverse complement.
    """
    rows = read_dict_rows(path)
    require_columns(rows, GENOME_POSITION_COLUMNS, path)
    positions: Dict[str, GenomePosition] = {}
    for row in rows:
        clone_id, chromosome = row["CloneID"], row["Chrom"]
        if clone_id in positions:
            raise MadcError(f"{path} lists marker {clone_id!r} more than once")
        if not VCF_CHROMOSOME_NAME.fullmatch(chromosome):
            raise MadcError(
                f"{path}: Chrom {chromosome!r} of marker {clone_id!r} cannot be written in a VCF: "
                + vcf_name_problem(chromosome, as_chromosome=True)
            )
        if not row["Pos"].isdigit() or int(row["Pos"]) < 1:
            raise MadcError(f"{path}: Pos of marker {clone_id!r} must be a whole number of 1 or more")
        if row["Strand"] not in ("+", "-"):
            raise MadcError(f"{path}: Strand of marker {clone_id!r} is {row['Strand']!r}, but it must be + or -")
        positions[clone_id] = GenomePosition(chromosome, int(row["Pos"]), row["Strand"] == "-")
    return positions


# ---------------------------------------------------------------------------
# What each VCF type counts
# ---------------------------------------------------------------------------


class TargetVariant(NamedTuple):
    """The designed variant of a marker: 1-based position on the Ref tag and its two alleles.

    A substitution has single-base alleles.  An insertion or deletion is
    written the VCF way, starting at the base before it (``C`` > ``CAAAA``),
    or ending at the base after it when it is on the first base of the tag
    (position 1, ``A`` > ``GGA``).
    """

    position: int
    ref_allele: str
    alt_allele: str


def _is_concrete(sequence: str) -> bool:
    return bool(sequence) and set(sequence) <= CONCRETE_BASES


def resolve_target(
    ref_tag: str, alt_tag: str, declared_position: Optional[int], gap_band: int, designed=None
) -> Tuple[Optional[TargetVariant], Optional[str]]:
    """Find the designed variant from the marker's Ref and Alt tags.

    Returns ``(target, None)``, or ``(None, reason)`` when the target cannot be
    identified with certainty.  It is certain when the two tags differ by
    exactly one substitution, insertion or deletion, or when they differ by
    more but ``declared_position`` (``VariantPositionInTagSequence`` of the
    reference tags) names one of the substitutions.  The target is never
    guessed among several differences.  ``designed`` is the Alt row's events
    when the table states them (``table_events``).  Otherwise they are derived
    from the two tags.  Two tags of different lengths come from a MADC written
    without primers, and their sequences alone do not show whether both end at
    the right primer.  Without stated events the design is read only if it is
    the same either way (``events_either_way``).  Otherwise the marker gets no
    target record.
    """
    if not alt_tag:
        return None, "no_alt_row"
    if designed is None and len(ref_tag) != len(alt_tag):
        designed = events_either_way(ref_tag, alt_tag, gap_band)
        if designed is None:
            return None, "tags_differ_in_length"
    if designed is None:
        designed = _designed_events(ref_tag, alt_tag, gap_band)
    differences = [event for event in designed if event[0] in ("snp", "ins", "del")]
    if len(differences) != 1 and declared_position is not None:
        differences = [event for event in differences if event[0] == "snp" and event[1] == declared_position]
    if len(differences) != 1:
        return None, "ambiguous_design"
    _, position, ref_allele, alt_allele = differences[0]
    if position == 1 and "." in (ref_allele, alt_allele):
        # No base precedes an insertion or deletion on the first base, and Variants writes it
        # without one (1:.>GG, 1:AC>.).  VCF then takes the base after it into both alleles.
        removed, added = ref_allele.strip("."), alt_allele.strip(".")
        after = ref_tag[len(removed) : len(removed) + 1]
        ref_allele, alt_allele = removed + after, added + after
    if not _is_concrete(ref_allele) or not _is_concrete(alt_allele):
        return None, "ambiguous_design"
    return TargetVariant(position, ref_allele, alt_allele), None


class RowReading:
    """Which base a row's tag shows at each position of the marker's Ref tag.

    Built from the row's events against the Ref tag (``read_row``): those of
    the MADC's Variants column when the table has one, otherwise
    ``madcats.variant_events``, the reading that fills that column.  A position
    is not shown when the row deleted it or when an insertion pushed it out of
    the fixed-length window, or when ``generate`` left the row's end
    unresolved.  A row that is not ``comparable`` shows no position at all.
    This is a row whose length differs from the Ref tag's when the table does
    not state its events or when the difference is more than the gap limit, or
    a row whose Variants cell this version cannot read (not ``understood``).
    """

    def __init__(self, ref_tag: str, events, comparable: bool = True, understood: bool = True) -> None:
        self.ref_tag = ref_tag
        self.comparable = comparable and understood
        self.understood = understood
        self.substitutions: Dict[int, str] = {}
        self.positions_not_shown: Set[int] = set()
        for kind, position, ref_allele, alt_allele in events:
            if kind == "snp":
                self.substitutions[position] = alt_allele
            elif kind == "del":
                # Written from the base before the deleted ones: that base is still shown.
                # A deletion without that base (alt ".") starts on its own first base: one at
                # the very start of the tag, or one right after a substituted base, which a
                # substitution already uses.  Older tables wrote a deletion at the start of the
                # tag from the base after it.  The two forms cannot always be told apart there,
                # so the whole span is treated as not shown.
                anchored = position != 1 and alt_allele.strip(".") != ""
                first_missing = position + 1 if anchored else position
                self.positions_not_shown.update(range(first_missing, position + len(ref_allele)))
            elif kind in ("clip", "unresolved"):
                # Pushed out of the window by an insertion, or left unread by ``generate``
                # because the row's end has two explanations (madcats.row_decision).
                self.positions_not_shown.update(range(position, len(ref_tag) + 1))

    def base_at(self, position: int) -> Optional[str]:
        """The base at a 1-based Ref-tag position, or None when the row does not show one
        (including an N or other ambiguous base in the read)."""
        if not self.comparable or position in self.positions_not_shown:
            return None
        base = self.substitutions.get(position, self.ref_tag[position - 1])
        return base if base in CONCRETE_BASES else None


NOT_UNDERSTOOD = "variants cell not understood"   # table_events' answer for a cell this version cannot read


def table_events(row: MadcRow, ref_tag: str):
    """The events of a row's Variants cell, or None when the row has no cell.

    A cell that cannot be read gives NOT_UNDERSTOOD.  It may hold a token a
    later version of ``generate`` writes, which says something about the row
    this version does not know, so the events are not derived from the
    sequences in its place: that would put another reading where the table
    stated one.  The caller leaves such a row unread and counts it.
    """
    if row.variants is None:
        return None
    try:
        events = parse_variants(row.variants, ref_tag, row.sequence)
    except ValueError:
        return NOT_UNDERSTOOD
    if not events_fit(events, ref_tag, row.sequence):
        return NOT_UNDERSTOOD
    return events


def events_fit(events, ref_tag: str, sequence: str) -> bool:
    """Whether the events of a Variants cell fit the Ref tag and the row they were read against.

    Each event must sit on the tag (an insertion may also follow the last
    base), its reference bases must be the tag's own there, and it must
    change something.  A substitution's new base must be the row's, at the
    place the insertions and deletions before it have moved it to.  A cell
    that does not fit was written against other sequences or edited by
    hand, and reading it would put reads on the wrong bases.
    """
    shift = 0  # how much longer the row is than the tag up to this event
    for kind, position, ref_allele, alt_allele in events:
        if kind == "clip":
            if not 1 <= position <= len(ref_tag) + 1:
                return False
            continue
        if kind in ("overhang", "unresolved"):
            continue  # parse_variants checks an unresolved end against the row.  An overhang is not read.
        removed, added = ref_allele.strip("."), alt_allele.strip(".")
        last_place = len(ref_tag) + (1 if not removed else 0)
        if not 1 <= position <= last_place or ref_allele == alt_allele:
            return False
        if ref_tag[position - 1 : position - 1 + len(removed)] != removed:
            return False
        if kind == "snp" and sequence[position - 1 + shift : position + shift] != added:
            return False
        shift += len(added) - len(removed)
    return True


def read_row(locus: Locus, row: MadcRow, gap_band: int, use_variants: bool = True) -> RowReading:
    """What a row shows at each position of the marker's Ref tag.

    The MADC's Variants cell is taken when the row has one and
    ``use_variants`` (the Variants were written against the table's own Ref
    row).  ``generate`` knows more than the sequences show: which rows it
    read through a gap and, in a table without primers, which rows end at
    their right primer.  Without the cell, a row of the Ref tag's length is
    read from the two sequences.  A row of another length comes from a table
    without primers, and whether it ends at its right primer cannot be told
    from its sequence: it is read only if its events are the same either way
    (``events_either_way``).  Otherwise its reads are left out of every
    off-target record.  So are those of a row whose Variants cell cannot be
    read (``table_events``).
    """
    events = table_events(row, locus.ref_tag) if use_variants else None
    difference = abs(len(row.sequence) - len(locus.ref_tag))
    if events is NOT_UNDERSTOOD:
        return RowReading(locus.ref_tag, [], understood=False)
    if events is not None:
        return RowReading(locus.ref_tag, events, comparable=difference <= gap_band)
    if difference:
        events = events_either_way(locus.ref_tag, row.sequence, gap_band)
        return RowReading(locus.ref_tag, events or [], comparable=events is not None)
    return RowReading(locus.ref_tag, variant_events(locus, row.sequence, gap_band))


def vcf_sequence(tag: str, reverse: bool = False) -> str:
    """A Ref tag as VCF writes a reference, read on the reverse strand when ``reverse``.

    VCF allows only A, C, G, T and N in REF, and says to replace any other
    ambiguity code by the alphabetically first base it stands for (VCF 4.3,
    section 1.6.1).  The base is chosen on the strand the VCF is written
    on, so ``R`` (A or G) of a tag on the reverse strand is read as ``Y``
    and written ``C``.
    """
    if reverse:
        tag = reverse_complement(tag)
    return "".join(
        base if base in CONCRETE_BASES or base == "N" else min(IUPAC_BASES.get(base, "N")) for base in tag
    )


def left_aligned(sequence: str, index: int, alleles: Sequence[str]) -> Optional[Tuple[int, List[str]]]:
    """An insertion or deletion in its leftmost place on ``sequence``, written from the base before it.

    ``index`` is the 0-based place of the alleles' first base.  This is the
    normalization of Tan et al. (2015).  While all alleles end in the same
    base, that base is dropped, and when dropping it would empty an allele, all
    alleles are extended by the base before.  Shared first bases are then
    dropped down to one.  Returns None when the event reaches the start of
    ``sequence`` and would need the base before it: whether it moves further
    left depends on bases that are not there.
    """
    alleles = list(alleles)
    while len({allele[-1] for allele in alleles}) == 1:
        if min(map(len, alleles)) == 1:
            if index == 0:
                return None
            index -= 1
            alleles = [sequence[index] + allele for allele in alleles]
        alleles = [allele[:-1] for allele in alleles]
    while min(map(len, alleles)) > 1 and len({allele[0] for allele in alleles}) == 1:
        index += 1
        alleles = [allele[1:] for allele in alleles]
    return index, alleles


class GenomeFrame(NamedTuple):
    """A marker's Ref tag laid on the forward strand of the genome (``--genome-positions``).

    ``forward_tag`` is the tag as the forward strand reads it (its reverse
    complement for a marker on the reverse strand) and ``first_base`` the
    genome position of its first base.  ``target_position`` and
    ``target_alleles`` are the target's record on the genome.
    """

    chromosome: str
    forward_tag: str
    reverse: bool
    first_base: int
    target_position: int
    target_alleles: List[str]

    def record(self, position: int, alleles: Sequence[str]) -> Tuple[int, List[str]]:
        """A record of the tag (1-based position and alleles) as a record of the genome."""
        index, alleles = forward_record(self.forward_tag, self.reverse, position, alleles)
        return self.first_base + index, alleles


def forward_record(forward_tag: str, reverse: bool, position: int, alleles: Sequence[str]) -> Tuple[int, List[str]]:
    """A record of a tag as the forward strand reads it: the 0-based place of its first base, and its alleles.

    On the reverse strand every allele is reverse-complemented, and the
    record starts where its reference allele ended on the tag.
    """
    if not reverse:
        return position - 1, list(alleles)
    index = len(forward_tag) - (position - 1 + len(alleles[0]))
    return index, [reverse_complement(allele) for allele in alleles]


def genome_frame(place: GenomePosition, ref_tag: str, target: TargetVariant) -> Tuple[Optional[GenomeFrame], str]:
    """Lay a marker's Ref tag on the genome so that its target falls on the position given for it.

    A target that is an insertion or deletion is first put in its leftmost
    place, where a VCF of the design has it (``left_aligned``).  On the reverse
    strand it would otherwise sit at the other end of a repeat and carry the
    base after it.  Returns ``(frame, "")``, or ``(None, reason)`` when the tag
    cannot be placed: the target's leftmost place depends on bases before the
    tag (``target_needs_bases_before_the_tag``), or the tag would start before
    the chromosome (``tag_before_chromosome_start``), which means the position
    or strand given does not fit the marker.
    """
    forward_tag = vcf_sequence(ref_tag, place.reverse)
    index, alleles = forward_record(forward_tag, place.reverse, target.position, [target.ref_allele, target.alt_allele])
    if len(alleles[0]) != len(alleles[1]):
        aligned = left_aligned(forward_tag, index, alleles)
        if aligned is None:
            return None, "target_needs_bases_before_the_tag"
        index, alleles = aligned
    first_base = place.position - index
    if first_base < 1:
        return None, "tag_before_chromosome_start"
    return GenomeFrame(place.chromosome, forward_tag, place.reverse, first_base, place.position, alleles), ""


def record_place(
    clone_id: str, frame: Optional[GenomeFrame], position: int, alleles: Sequence[str]
) -> Tuple[str, int, List[str]]:
    """CHROM, POS and alleles of a record: the marker's own, or the genome's when the marker has a frame."""
    if frame is None:
        return clone_id, position, list(alleles)
    return (frame.chromosome, *frame.record(position, alleles))


def _summed_counts(counts_by_row: Sequence[Sequence[int]], row_indices: Sequence[int], sample_count: int) -> List[int]:
    """Per-sample read totals over the given rows."""
    totals = [0] * sample_count
    for row_index in row_indices:
        for sample, count in enumerate(counts_by_row[row_index]):
            totals[sample] += count
    return totals


def target_allele_depths(
    rows: Sequence[MadcRow], counts_by_row: Sequence[Sequence[int]], sample_count: int
) -> Tuple[List[List[int]], List[int]]:
    """Reads for and against the designed variant, and the reads that show neither.

    Returns ``[sample][allele]`` depths of the reference allele (Ref and
    RefMatch rows) and the alternate allele (Alt and AltMatch rows), and the
    per-sample depth of every other row.
    """
    reference_rows = [index for index, row in enumerate(rows) if row.category in REFERENCE_CATEGORIES]
    alternate_rows = [index for index, row in enumerate(rows) if row.category in ALTERNATE_CATEGORIES]
    other_rows = [
        index for index, row in enumerate(rows) if row.category not in REFERENCE_CATEGORIES + ALTERNATE_CATEGORIES
    ]
    reference_depth = _summed_counts(counts_by_row, reference_rows, sample_count)
    alternate_depth = _summed_counts(counts_by_row, alternate_rows, sample_count)
    depths = [list(pair) for pair in zip(reference_depth, alternate_depth)]
    return depths, _summed_counts(counts_by_row, other_rows, sample_count)


def _without_negative_cells(rows: Sequence[MadcRow]) -> Tuple[List[List[int]], int]:
    """The rows' counts with every sample that has a negative count at the marker set to zero.

    A negative read count (signed 8-bit overflow in some vendor MADCs) makes
    the sample's depth at the marker unknown, so the sample is treated as
    having no reads there.  Returns the counts and the number of samples
    cleared.
    """
    counts_by_row = [list(row.counts) for row in rows]
    samples_with_negative = {
        sample for counts in counts_by_row for sample, count in enumerate(counts) if count < 0
    }
    for counts in counts_by_row:
        for sample in samples_with_negative:
            counts[sample] = 0
    return counts_by_row, len(samples_with_negative)


# ---------------------------------------------------------------------------
# The model of one marker
# ---------------------------------------------------------------------------

# Inbreeding F runs from fixed heterozygosity (-1) to nearly fully inbred.
LOWEST_INBREEDING = -1.0
HIGHEST_INBREEDING = 0.98
INBREEDING_TOLERANCE = 0.005  # how closely F is fitted
# No dosage is ever given a prior of exactly zero: the urn's weight for one
# more copy of an allele never falls below this share of the allele's frequency.
PRIOR_FLOOR = 1e-3
# Prior probability that a sample's reads follow no genotype.  It is not
# fitted, because a fitted share grew to 3-13% on clean simulated tables.
OUTLIER_SHARE = 1e-3
# The log-bias is searched between -LOG_BIAS_LIMIT and LOG_BIAS_LIMIT (a
# 7.4-fold bias either way), first on a grid with this step.
LOG_BIAS_LIMIT = 2.0
LOG_BIAS_GRID_STEP = 0.5
# The search is then refined around this many of the best grid points.  One
# is not enough: when reads have little overdispersion the right bias, lying
# between two grid points, can score below a wrong assignment of genotypes
# that happens to sit on a grid point.  On the simulation of Gerard et al.
# (2018) without overdispersion, refining around one point left a fifth of
# the markers at a wrong bias.  Refining around two found the right one.
GRID_POINTS_REFINED = 2
# A table whose bias spread is below this is called without a bias.
SMALLEST_BIAS_SD = 0.025
# A step of the allele frequencies that would make the fit worse is halved
# up to this many times (to 1/1024 of the step) before it is not taken.
STEP_HALVINGS = 10

Depths = Union[np.ndarray, Sequence[Sequence[int]]]  # read counts as [sample][allele]
Factors = List[List[float]]  # a row per allele, indexed [allele][dosage]


@dataclasses.dataclass(frozen=True)
class NormalPrior:
    """A normal distribution of a per-marker value over the markers of a table."""

    center: float
    width: float


@dataclasses.dataclass(frozen=True)
class TableModel:
    """What the markers of one table share (see ``learn_table_model``).

    Both the overdispersion and the background rate must be above zero.

    overdispersion: how tightly read fractions follow the expected fraction;
        the Dirichlet-multinomial's parameters add up to this value, and
        larger values mean less spread.
    background_rate: probability that a read shows one allele although it
        came from another.
    log_bias_sd: standard deviation of the log allelic bias over markers.
        Zero means the table shows no bias and none is fitted.
    inbreeding_prior: the typical inbreeding F of a marker and how much
        markers differ in it, or None for no pull on F.
    """

    overdispersion: float
    background_rate: float
    log_bias_sd: float = 0.0
    inbreeding_prior: Optional[NormalPrior] = None

    def __post_init__(self) -> None:
        if self.overdispersion <= 0 or self.background_rate <= 0:
            raise ValueError("the overdispersion and the background rate must be above zero")


@dataclasses.dataclass
class BlockReads:
    """The samples of one ploidy that have reads at a marker, and all of their read model that no bias changes.

    ``samples`` holds the samples' positions in the table.  An allele's read
    factors depend on a sample only through its depth of that allele, so
    they are worked out per distinct depth: ``distinct_depths[allele]``
    lists the depths and ``depth_position[allele][sample]`` says which of
    them the sample has.  ``log_constants`` and ``outlier_log_likes`` have
    one entry per sample.
    """

    ploidy: int
    samples: np.ndarray
    distinct_depths: List[List[int]]
    depth_position: List[np.ndarray]
    log_constants: np.ndarray
    outlier_log_likes: np.ndarray


@dataclasses.dataclass
class Block:
    """The samples of one ploidy that have reads at a marker, and their reads as the model sees them at one bias.

    ``samples`` holds the samples' positions in the table.  The other arrays
    have one row for each of them.
    ``log_read_factors[sample, allele, dosage]`` is the logarithm of the
    allele's part of the Dirichlet-multinomial probability of the sample's
    reads when it carries ``dosage`` copies of the allele, and
    ``log_constants`` the logarithm of the part that does not depend on the
    genotype.
    """

    ploidy: int
    samples: np.ndarray
    log_read_factors: np.ndarray
    log_constants: np.ndarray
    outlier_log_likes: np.ndarray


@dataclasses.dataclass
class GenotypeSum:
    """Result of ``sum_over_genotypes`` for a block of samples.

    ``log_totals[sample]`` is the logarithm of the sample's sum.
    ``dosage_posteriors[sample, allele, dosage]`` is each allele's share of the
    sum by dosage.  ``genotypes[sample, allele]`` is the genotype with the
    largest product and ``genotype_shares[sample]`` its share of the sum.  Both
    are None unless asked for.
    """

    dosage_posteriors: np.ndarray
    log_totals: np.ndarray
    genotypes: Optional[np.ndarray] = None
    genotype_shares: Optional[np.ndarray] = None


@dataclasses.dataclass
class BlockPosterior:
    """Every sample of a block under its prior (see ``posterior_pass``).

    ``weights[sample]`` is the sample's share that is a genotype and not an
    outlier.
    ``log_evidences[sample]`` is the log-probability of the sample's reads,
    genotype or outlier.
    """

    genotype_sum: GenotypeSum
    outlier_probabilities: np.ndarray
    weights: np.ndarray
    log_evidences: np.ndarray


@dataclasses.dataclass
class PriorSums:
    """What the samples under one prior add up to, with their outlier shares left out.

    ``dosage_sums[allele][dosage]`` adds up the samples' dosage posteriors
    and ``sample_weight`` counts the samples.  The next estimates of the
    allele frequencies and of the inbreeding need nothing else.
    """

    ploidy: int
    dosage_sums: Factors
    sample_weight: float


@dataclasses.dataclass
class MarkerCall:
    """The model's result for one marker.  Arrays hold one row per sample.

    Every sample with reads gets a genotype.  ``genotypes[sample, allele]`` is
    the most probable one (a dosage per allele; -1 without reads) and
    ``genotype_posteriors[sample]`` the probability that the whole genotype is
    right (NaN without reads).  ``dosage_posteriors[sample, allele, dosage]``
    has a column for every dosage up to the highest ploidy and is zero without
    reads.  Each allele's row adds up to 1.  Both posteriors assume that the
    sample is not an outlier.  ``outlier_probabilities[sample]`` (NaN without
    reads) reports separately how probable it is that the sample's reads fit no
    genotype, and the user of the call decides what to do with a probable
    outlier.  ``log_evidence`` is the log-probability of the marker's reads
    with the genotypes summed out.
    """

    genotypes: np.ndarray
    genotype_posteriors: np.ndarray
    dosage_posteriors: np.ndarray
    outlier_probabilities: np.ndarray
    log_evidence: float
    allele_frequencies: List[float]
    inbreeding: float
    log_bias: float


def log_gamma(values: np.ndarray) -> np.ndarray:
    """The log-gamma function of every entry.

    numpy has none, so ``math.lgamma`` is called once per distinct value.  Read
    depths repeat a great deal between samples.
    """
    distinct, position = np.unique(values, return_inverse=True)
    return np.array([math.lgamma(value) for value in distinct.tolist()])[position].reshape(np.shape(values))


def log_read_terms(
    distinct_depths: Sequence[int], fraction: float, allele_count: int, model: TableModel, bias: float = 1.0
) -> List[float]:
    """One allele's part of the Dirichlet-multinomial log-probability, for each depth of the allele.

    ``fraction`` is the allele's share of the sample's copies.  The background
    rate moves the expected share of the reads toward an equal share for every
    allele.  The allelic bias then changes it as in updog, where a share s
    becomes s / (bias (1 - s) + s).
    """
    misread_share = model.background_rate * allele_count / (allele_count - 1)
    share = fraction * (1.0 - misread_share) + misread_share / allele_count
    if bias != 1.0:
        share = share / (bias * (1.0 - share) + share)
    expected = share * model.overdispersion
    unseen = math.lgamma(expected)
    return [math.lgamma(depth + expected) - unseen for depth in distinct_depths]


def outlier_log_likelihood(depths: np.ndarray) -> np.ndarray:
    """Log-probability of each sample's reads when every split over the alleles is equally likely.

    It leaves out the same multinomial coefficient that the read factors
    leave out, so the two can be compared.
    """
    allele_count = depths.shape[1]
    return (
        math.lgamma(allele_count) - log_gamma(depths.sum(axis=1) + allele_count) + log_gamma(depths + 1).sum(axis=1)
    )


def marker_reads(depths: Depths, ploidies: Sequence[int], model: TableModel) -> List[BlockReads]:
    """A marker's samples with reads, as one ``BlockReads`` per ploidy in ascending order.

    This is the work that is the same at every allelic bias, so a marker
    whose bias is searched does it once.
    """
    depths = np.asarray(depths)
    ploidies = np.asarray(ploidies)
    allele_count = depths.shape[1]
    if allele_count < 2:
        raise ValueError("a marker needs at least two alleles")
    has_reads = depths.sum(axis=1) > 0
    reads = []
    for ploidy in np.unique(ploidies[has_reads]).tolist():
        samples = np.flatnonzero(has_reads & (ploidies == ploidy))
        block_depths = depths[samples]
        distinct_depths, depth_position = [], []
        for allele in range(allele_count):
            distinct, position = np.unique(block_depths[:, allele], return_inverse=True)
            distinct_depths.append(distinct.tolist())
            depth_position.append(position)
        log_constants = math.lgamma(model.overdispersion) - log_gamma(block_depths.sum(axis=1) + model.overdispersion)
        reads.append(
            BlockReads(
                ploidy, samples, distinct_depths, depth_position, log_constants, outlier_log_likelihood(block_depths)
            )
        )
    return reads


def block_at_bias(reads: BlockReads, model: TableModel, log_bias: float) -> Block:
    """A block's read factors at one allelic bias.

    A positive ``log_bias`` raises the expected read share of the first allele
    and lowers that of the last.  It is meant for two-allele markers, where the
    two shares still add up to 1.
    """
    ploidy = reads.ploidy
    allele_count = len(reads.distinct_depths)
    log_factors = np.empty((len(reads.samples), allele_count, ploidy + 1))
    for allele, (distinct_depths, position) in enumerate(zip(reads.distinct_depths, reads.depth_position)):
        bias = math.exp(-log_bias if allele == 0 else log_bias) if log_bias else 1.0
        terms = np.empty((len(distinct_depths), ploidy + 1))
        for dosage in range(ploidy + 1):
            terms[:, dosage] = log_read_terms(distinct_depths, dosage / ploidy, allele_count, model, bias)
        log_factors[:, allele, :] = terms[position]
    return Block(ploidy, reads.samples, log_factors, reads.log_constants, reads.outlier_log_likes)


def read_blocks(depths: Depths, ploidies: Sequence[int], model: TableModel, log_bias: float = 0.0) -> List[Block]:
    """A marker's samples with reads, as one ``Block`` per ploidy in ascending order, at one allelic bias."""
    return [block_at_bias(reads, model, log_bias) for reads in marker_reads(depths, ploidies, model)]


def urn_step(inbreeding: float, ploidy: int) -> float:
    """How much one drawn copy of an allele changes the chance of drawing it again.

    The copies of a genotype are drawn one at a time.  A copy is allele k with
    probability proportional to (frequency of k) + step x (copies of k already
    drawn).  A step of 0 is Hardy-Weinberg.

    Positive inbreeding F gives step F / (1 - F) at every ploidy: a repeat of
    the same allele is more likely, as under inbreeding, selfing or a mix of
    groups.

    Negative inbreeding makes a repeat less likely, as when the copies are
    drawn without replacement from a small pool: with a pool of n x ploidy
    copies the step is -1 / (n x ploidy).  Writing it as
    F / (1 - F) x 2 / ploidy makes F = -1 / (2n - 1) at every ploidy, and
    F = -1 (n = 1) the smallest pool, one genotype's worth of copies.

    On the negative side F is therefore a measure of how evenly a sample's
    copies are spread over the alleles, the same at every ploidy.  How even the
    spread can be depends on the allele frequencies and on the floor.  It is
    not a model of a family.  Drawing two copies from the pool of an AA x BB
    cross gives AB two times in three, while every child of that cross is AB.
    The coefficient defined through the variance of the dosage at ploidy P
    would be -1 / (n x P - 1), which differs between ploidies.
    """
    step = inbreeding / (1.0 - inbreeding)
    if inbreeding < 0:
        step *= 2.0 / ploidy
    return step


def log_prior_factors(allele_frequencies: Sequence[float], inbreeding: float, ploidy: int) -> Factors:
    """The genotype prior as a product of one factor per allele, given by the factors' logarithms.

    ``factors[allele][dosage]`` is the logarithm of the urn's weight for
    drawing the allele ``dosage`` times, divided by ``dosage`` factorial.
    The product over alleles is proportional to the prior probability of
    the genotype.  At F of 0 and above the expected share of an allele is
    its frequency.  Below 0 it is not quite, where ``PRIOR_FLOOR`` holds up
    the weight of a dosage for which the urn has run out of the allele: at
    ploidy 4, F of -1 and frequency 0.1 the expected share is 0.18.  So
    below 0 the frequency is the urn's own and F a measure of how evenly the
    copies are spread, not a model of any one kind of family.

    The factors are kept as logarithms, so that the small weights of a high
    ploidy do not round to zero.
    """
    step = urn_step(inbreeding, ploidy)
    factors: Factors = []
    for frequency in allele_frequencies:
        row = [0.0]
        for copies_drawn in range(ploidy):
            weight = max(frequency + copies_drawn * step, PRIOR_FLOOR * frequency)
            row.append(row[-1] + math.log(weight / (copies_drawn + 1)))
        factors.append(row)
    return factors


def log_prior_total(log_factors: Factors, ploidy: int, inbreeding: float) -> float:
    """The logarithm of the sum of a prior's products over all genotypes: what turns them into probabilities.

    At F of 0 and above the sum has a closed form, the same for every set of
    allele frequencies (``log_prior_total_at_or_above_zero``).  Below 0 the
    floor changes the sum, and it is made by convolution: ``through[used]``
    is the total over the alleles so far when they use ``used`` copies
    between them.  Of the last allele only the total that uses all
    ``ploidy`` copies is needed.  Every factor is then at most 1, and the
    sum at least PRIOR_FLOOR ** ploidy / ploidy!, so it cannot round to zero.
    """
    if inbreeding >= 0.0:
        return log_prior_total_at_or_above_zero(inbreeding, ploidy)
    rows = [[math.exp(value) for value in row] for row in log_factors]
    through = rows[0]
    for row in rows[1:-1]:
        through = [
            sum(through[used - dosage] * row[dosage] for dosage in range(used + 1)) for used in range(ploidy + 1)
        ]
    if len(rows) == 1:
        return math.log(through[ploidy])
    return math.log(sum(through[ploidy - dosage] * rows[-1][dosage] for dosage in range(ploidy + 1)))


def log_prior_total_at_or_above_zero(inbreeding: float, ploidy: int) -> float:
    """``log_prior_total`` at F of 0 and above, where the floor never acts.

    Drawing ``ploidy`` copies from the urn, whatever the alleles' shares,
    gives the sum over genotypes as the product of 1 + j x step over the
    draws j, divided by ``ploidy``!  (the Chu-Vandermonde identity for
    rising factorials).
    """
    step = urn_step(inbreeding, ploidy)
    return math.fsum(math.log1p(draw * step) - math.log(draw + 1) for draw in range(ploidy))


def log_sum(log_values: np.ndarray, axis: int) -> np.ndarray:
    """The logarithm of a sum of values given by their logarithms, along one axis."""
    largest = log_values.max(axis=axis, keepdims=True)
    largest = np.where(np.isfinite(largest), largest, 0.0)
    with np.errstate(divide="ignore"):  # a sum of zero has a logarithm of minus infinity
        total = np.log(np.exp(log_values - largest).sum(axis=axis, keepdims=True)) + largest
    return total.squeeze(axis)


def sum_over_genotypes(log_factors: np.ndarray, want_genotype: bool = False) -> GenotypeSum:
    """Sum, over all genotypes, the product of the factors of ``[sample, allele, dosage of the allele]``.

    The factors are given by their logarithms.  The genotypes are never
    listed.  ``through[k][sample, c]`` is the log of the total over the
    first k + 1 alleles when they use c copies between them, and
    ``after[k][sample, c]`` that over the alleles after k when c copies are
    used through k.  Both are built by one convolution per allele, so the
    work grows linearly with the number of alleles.

    The ploidy is the number of dosage columns less one.
    """
    sample_count, allele_count, width = log_factors.shape
    last = allele_count - 1
    used = np.arange(width)[:, None]
    dosage = np.arange(width)[None, :]
    # A table of [copies used, dosage of one allele]: where the other side's
    # copies would fall outside 0..ploidy the entry does not exist.
    copies_before = np.where(dosage <= used, used - dosage, 0)
    copies_after = np.where(used + dosage < width, used + dosage, 0)
    missing_before = np.where(dosage <= used, 0.0, -np.inf)
    missing_after = np.where(used + dosage < width, 0.0, -np.inf)

    through = [log_factors[:, 0, :]]
    for allele in range(1, last):
        terms = through[-1][:, copies_before] + log_factors[:, allele, None, :] + missing_before
        through.append(log_sum(terms, axis=2))
    after: List[Optional[np.ndarray]] = [None] * last
    after[-1] = log_factors[:, last, ::-1]
    for allele in range(last - 2, -1, -1):
        terms = after[allele + 1][:, copies_after] + log_factors[:, allele + 1, None, :] + missing_after
        after[allele] = log_sum(terms, axis=2)
    # Split by the copies used before the last allele, the sum is over ploidy + 1 terms.
    split = through[-1] + after[-1]
    largest = split.max(axis=1, keepdims=True)
    shares = np.exp(split - largest)
    totals = shares.sum(axis=1, keepdims=True)
    shares /= totals
    log_totals = (largest + np.log(totals))[:, 0]

    dosage_posteriors = np.empty_like(log_factors)
    dosage_posteriors[:, last, :] = shares[:, ::-1]
    if last == 1:
        dosage_posteriors[:, 0, :] = shares
    else:
        dosage_posteriors[:, 0, :] = np.exp(log_factors[:, 0, :] + after[0] - log_totals[:, None])
    for allele in range(1, last):
        # For each dosage of this allele (rows), the other alleles' total over the copies used before it (columns).
        others = log_sum(through[allele - 1][:, None, :] + after[allele][:, copies_after.T] + missing_after.T, axis=2)
        dosage_posteriors[:, allele, :] = np.exp(log_factors[:, allele, :] + others - log_totals[:, None])
    if not want_genotype:
        return GenotypeSum(dosage_posteriors, log_totals)

    # The same pass with "largest" in place of "sum" finds the best genotype.
    # ``best[sample, c]`` is the largest product over the alleles so far when
    # they use c copies, and ``choices`` remembers the dosage that gave it.
    # On a tie the later allele gets the copies, except the last allele.
    every_sample = np.arange(sample_count)
    best = log_factors[:, 0, :]
    choices = []
    for allele in range(1, last):
        terms = best[:, copies_before] + log_factors[:, allele, None, :] + missing_before
        choice = width - 1 - np.argmax(terms[:, :, ::-1], axis=2)
        choices.append(choice)
        best = np.take_along_axis(terms, choice[:, :, None], axis=2)[:, :, 0]
    complete = best + after[-1]
    used_before_last = width - 1 - np.argmax(complete[:, ::-1], axis=1)
    genotypes = np.zeros((sample_count, allele_count), dtype=int)
    genotypes[:, last] = width - 1 - used_before_last
    genotype_shares = np.exp(complete[every_sample, used_before_last] - log_totals)
    copies_left = used_before_last
    for allele in range(last - 1, 0, -1):
        genotypes[:, allele] = choices[allele - 1][every_sample, copies_left]
        copies_left = copies_left - genotypes[:, allele]
    genotypes[:, 0] = copies_left
    return GenotypeSum(dosage_posteriors, log_totals, genotypes, genotype_shares)


def golden_section_maximum(function: Callable[[float], float], low: float, high: float, tolerance: float) -> float:
    """The argument between ``low`` and ``high`` at which a single-peaked function is highest."""
    ratio = (math.sqrt(5) - 1) / 2
    left = high - ratio * (high - low)
    right = low + ratio * (high - low)
    value_left = function(left)
    value_right = function(right)
    while high - low > tolerance:
        if value_left < value_right:
            low, left, value_left = left, right, value_right
            right = low + ratio * (high - low)
            value_right = function(right)
        else:
            high, right, value_right = right, left, value_left
            left = high - ratio * (high - low)
            value_left = function(left)
    return (low + high) / 2


def outlier_probability(
    genotype_log_likes: np.ndarray, outlier_log_likes: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Each sample's posterior probabilities of being an outlier and of not being one, and of its reads.

    The second is worked out on its own, not as one minus the first, so
    that a small chance of being a genotype is not lost to rounding.
    """
    largest = np.maximum(genotype_log_likes, outlier_log_likes)
    as_genotype = (1.0 - OUTLIER_SHARE) * np.exp(genotype_log_likes - largest)
    as_outlier = OUTLIER_SHARE * np.exp(outlier_log_likes - largest)
    either = as_genotype + as_outlier
    return as_outlier / either, as_genotype / either, largest + np.log(either)


def posterior_pass(
    block: Block, log_prior: np.ndarray, log_prior_totals: Union[float, np.ndarray], want_genotype: bool
) -> BlockPosterior:
    """Compute the posterior of every sample of a block.

    ``log_prior`` holds the logarithms of prior factors as ``[allele, dosage]``
    when the block's samples share one prior, or as
    ``[sample, allele, dosage]`` when each has its own.  ``log_prior_totals``
    holds the logarithm of the matching total or totals.
    """
    genotype_sum = sum_over_genotypes(block.log_read_factors + log_prior, want_genotype)
    genotype_log_likes = genotype_sum.log_totals - log_prior_totals + block.log_constants
    return BlockPosterior(genotype_sum, *outlier_probability(genotype_log_likes, block.outlier_log_likes))


def prior_sums(ploidy: int, posterior: BlockPosterior) -> PriorSums:
    """Add up a block's posteriors when all its samples share one prior."""
    weighted = posterior.genotype_sum.dosage_posteriors * posterior.weights[:, None, None]
    return PriorSums(ploidy, weighted.sum(axis=0).tolist(), float(posterior.weights.sum()))


def allele_copies(sums: Sequence[PriorSums]) -> float:
    """Allele copies carried by the samples behind the sums."""
    return sum(group.ploidy * group.sample_weight for group in sums)


def expected_allele_shares(sums: Sequence[PriorSums], lowest_frequency: float) -> List[float]:
    """Allele frequencies as the alleles' expected share of copies, kept above ``lowest_frequency``."""
    copies = allele_copies(sums)
    frequencies = []
    for allele in range(len(sums[0].dosage_sums)):
        expected_copies = sum(
            dosage * probability for group in sums for dosage, probability in enumerate(group.dosage_sums[allele])
        )
        frequencies.append(max(expected_copies / copies, lowest_frequency))
    return [frequency / sum(frequencies) for frequency in frequencies]


def inbreeding_log_prior(inbreeding: float, inbreeding_prior: Optional[NormalPrior]) -> float:
    """The log-density of F under the table's typical F, less its constant; 0 without one."""
    if inbreeding_prior is None:
        return 0.0
    return -(((inbreeding - inbreeding_prior.center) / inbreeding_prior.width) ** 2) / 2


def expected_log_prior(
    sums: Sequence[PriorSums],
    frequencies_of_sums: Sequence[Sequence[float]],
    inbreeding: float,
    inbreeding_prior: Optional[NormalPrior],
) -> float:
    """What one pass of the fit maximizes: the expected log-prior of the posterior genotypes, plus that of F.

    This is the part of EM's Q function (Dempster et al. 1977) that the allele
    frequencies and F change.  The read model is fixed.
    ``frequencies_of_sums`` gives the allele frequencies of each entry of
    ``sums``.
    """
    total = inbreeding_log_prior(inbreeding, inbreeding_prior)
    for group, frequencies in zip(sums, frequencies_of_sums):
        if not group.sample_weight:
            continue
        candidate = log_prior_factors(frequencies, inbreeding, group.ploidy)
        total -= group.sample_weight * log_prior_total(candidate, group.ploidy, inbreeding)
        total += sum(
            probability * log_factor
            for sums_row, factor_row in zip(group.dosage_sums, candidate)
            for probability, log_factor in zip(sums_row, factor_row)
            if probability
        )
    return total


def most_probable_inbreeding(
    sums: Sequence[PriorSums],
    frequencies_of_sums: Sequence[Sequence[float]],
    inbreeding_prior: Optional[NormalPrior],
) -> float:
    """The inbreeding F at which the priors make the posterior genotypes most probable (``expected_log_prior``).

    With ``inbreeding_prior``, F is also pulled toward the table's typical F.

    The search assumes one peak.  Below 0 the quantity has a corner at every F
    where the urn runs out of an allele, and in polyploids about a quarter of
    searches have more than one peak.  The search then stops at a lower peak
    about 1 time in 200.  The caller keeps its current F when the F found is
    worse.
    """
    return golden_section_maximum(
        lambda inbreeding: expected_log_prior(sums, frequencies_of_sums, inbreeding, inbreeding_prior),
        LOWEST_INBREEDING,
        HIGHEST_INBREEDING,
        tolerance=INBREEDING_TOLERANCE,
    )


def step_that_does_not_lower(
    objective: Callable[[List[float]], float], current: Sequence[float], proposed: Sequence[float]
) -> List[float]:
    """The proposed values, or the nearest point toward them from ``current`` that does not lower ``objective``.

    A generalized EM step (Dempster et al. 1977): when every step keeps or
    raises the expected log-prior, every pass keeps or raises the probability
    of the reads times the prior on F.  The step toward the proposal is halved
    up to ``STEP_HALVINGS`` times before the current values are kept.
    """
    lowest = objective(list(current))
    share = 1.0
    for _ in range(STEP_HALVINGS + 1):
        candidate = [old + share * (new - old) for old, new in zip(current, proposed)]
        if objective(candidate) >= lowest:
            return candidate
        share /= 2
    return list(current)


def marker_call(
    sample_count: int,
    blocks: Sequence[Block],
    posteriors: Sequence[BlockPosterior],
    allele_frequencies: Sequence[float],
    inbreeding: float,
    log_bias: float,
) -> MarkerCall:
    """Turn the final pass into the marker's result."""
    allele_count = len(allele_frequencies)
    highest_ploidy = max(block.ploidy for block in blocks)
    call = MarkerCall(
        genotypes=np.full((sample_count, allele_count), -1),
        genotype_posteriors=np.full(sample_count, np.nan),
        dosage_posteriors=np.zeros((sample_count, allele_count, highest_ploidy + 1)),
        outlier_probabilities=np.full(sample_count, np.nan),
        log_evidence=float(sum(posterior.log_evidences.sum() for posterior in posteriors)),
        allele_frequencies=list(allele_frequencies),
        inbreeding=inbreeding,
        log_bias=log_bias,
    )
    for block, posterior in zip(blocks, posteriors):
        genotype_sum = posterior.genotype_sum
        call.outlier_probabilities[block.samples] = posterior.outlier_probabilities
        call.genotypes[block.samples] = genotype_sum.genotypes
        call.genotype_posteriors[block.samples] = genotype_sum.genotype_shares
        call.dosage_posteriors[block.samples, :, : block.ploidy + 1] = genotype_sum.dosage_posteriors
    return call


def call_marker_at_bias(
    depths: Depths,
    ploidies: Sequence[int],
    model: TableModel,
    log_bias: float = 0.0,
    fixed_inbreeding: Optional[float] = None,
    start: Optional[Tuple[Sequence[float], float]] = None,
    tolerance: float = 1e-4,
    max_passes: int = 100,
    reads: Optional[List[BlockReads]] = None,
) -> Optional[MarkerCall]:
    """Call one marker at a given allelic bias.

    Each pass computes every sample's posterior under the current allele
    frequencies and inbreeding F, then re-estimates both: the frequencies
    toward the alleles' expected share of copies, and F as the value at which
    the prior makes the posterior genotypes most probable (with the table's
    typical F as a prior, if the model has one).  A new value is taken only
    where it does not lower ``expected_log_prior``, so no pass lowers the
    probability of the reads times the prior on F.  Samples of one ploidy share
    a prior.  Outliers carry no weight in either estimate.

    ``fixed_inbreeding`` holds F at a value instead of fitting it.  ``start``
    gives starting allele frequencies and F.  ``reads`` is what
    ``marker_reads`` returns for the marker, when it has been computed
    already.  Returns None for a marker without reads.
    """
    depths = np.asarray(depths)
    if reads is None:
        reads = marker_reads(depths, ploidies, model)
    if not reads:
        return None
    blocks = [block_at_bias(block_reads, model, log_bias) for block_reads in reads]
    lowest_frequency = 0.5 / sum(block.ploidy * len(block.samples) for block in blocks)

    if start:
        frequencies, inbreeding = start
    else:
        allele_totals = depths.sum(axis=0).tolist()
        frequencies = [max(total / sum(allele_totals), lowest_frequency) for total in allele_totals]
        frequencies = [frequency / sum(frequencies) for frequency in frequencies]
        inbreeding = 0.0
    if all(block.ploidy == 1 for block in blocks):
        fixed_inbreeding = 0.0  # a haploid carries one copy, so F has nothing to act on
    if fixed_inbreeding is not None:
        inbreeding = fixed_inbreeding

    change = math.inf
    for pass_number in range(max_passes + 1):
        final = pass_number == max_passes or (pass_number > 0 and change < tolerance)
        posteriors = []
        for block in blocks:
            log_prior = log_prior_factors(frequencies, inbreeding, block.ploidy)
            log_total = log_prior_total(log_prior, block.ploidy, inbreeding)
            posteriors.append(posterior_pass(block, np.array(log_prior), log_total, want_genotype=final))
        sums = [prior_sums(block.ploidy, posterior) for block, posterior in zip(blocks, posteriors)]
        if final:
            break
        if allele_copies(sums) <= 0.0:  # every sample is an outlier, so there is nothing to estimate from
            change = 0.0
            continue

        def objective(candidate_frequencies: Sequence[float], candidate_inbreeding: float) -> float:
            frequencies_of_sums = [candidate_frequencies] * len(sums)
            return expected_log_prior(sums, frequencies_of_sums, candidate_inbreeding, model.inbreeding_prior)

        # The expected share of copies is the best frequency when F is 0.  At other F it is only a proposal.
        proposed = expected_allele_shares(sums, lowest_frequency)
        new_frequencies = step_that_does_not_lower(
            lambda candidate: objective(candidate, inbreeding), frequencies, proposed
        )
        new_inbreeding = inbreeding
        if fixed_inbreeding is None:
            found = most_probable_inbreeding(sums, [new_frequencies] * len(sums), model.inbreeding_prior)
            if objective(new_frequencies, found) >= objective(new_frequencies, inbreeding):
                new_inbreeding = found
        change = max(
            abs(new_inbreeding - inbreeding) / 10,
            max(abs(new - old) for new, old in zip(new_frequencies, frequencies)),
        )
        frequencies, inbreeding = new_frequencies, new_inbreeding
    return marker_call(len(depths), blocks, posteriors, frequencies, inbreeding, log_bias)


def penalized_log_evidence(fit: MarkerCall, model: TableModel) -> float:
    """What two fits of one marker are compared by: the log-evidence plus the log-priors of its F and bias.

    This is the same quantity that the fit at one bias maximizes, so fits at
    different biases or ploidies are judged as each was fitted.
    """
    score = fit.log_evidence + inbreeding_log_prior(fit.inbreeding, model.inbreeding_prior)
    if model.log_bias_sd >= SMALLEST_BIAS_SD:
        score -= fit.log_bias**2 / (2 * model.log_bias_sd**2)
    return score


def call_marker(depths: Depths, ploidies: Sequence[int], model: TableModel) -> Optional[MarkerCall]:
    """Call one marker, fitting its allelic bias where the table shows bias.

    A marker with more than two alleles, or any marker of a table without bias,
    is called at no bias.  Otherwise the log-bias is scored on a coarse grid,
    with each point fitted from scratch.  The search is then refined around the
    best grid points (``GRID_POINTS_REFINED``), with each new value fitted from
    the nearest fit so far.  The marker is called at the value with the highest
    ``penalized_log_evidence``.
    """
    depths = np.asarray(depths)
    if depths.shape[1] != 2 or model.log_bias_sd < SMALLEST_BIAS_SD:
        return call_marker_at_bias(depths, ploidies, model)
    reads = marker_reads(depths, ploidies, model)
    fits: Dict[float, Tuple[float, MarkerCall]] = {}

    def score(log_bias: float, warm_start: bool = True) -> float:
        if log_bias not in fits:
            start = None
            if warm_start and fits:
                nearest = fits[min(fits, key=lambda tried: abs(tried - log_bias))][1]
                start = (nearest.allele_frequencies, nearest.inbreeding)
            fit = call_marker_at_bias(depths, ploidies, model, log_bias, start=start, reads=reads)
            if fit is None:
                return -math.inf
            fits[log_bias] = (penalized_log_evidence(fit, model), fit)
        return fits[log_bias][0]

    steps = int(LOG_BIAS_LIMIT / LOG_BIAS_GRID_STEP)
    grid = [step * LOG_BIAS_GRID_STEP for step in range(-steps, steps + 1)]
    best_first = sorted(grid, key=lambda log_bias: score(log_bias, warm_start=False), reverse=True)
    if not fits:
        return None
    for grid_point in best_first[:GRID_POINTS_REFINED]:
        golden_section_maximum(
            score,
            max(-LOG_BIAS_LIMIT, grid_point - LOG_BIAS_GRID_STEP),
            min(LOG_BIAS_LIMIT, grid_point + LOG_BIAS_GRID_STEP),
            tolerance=0.05,
        )
    return fits[max(fits, key=lambda log_bias: fits[log_bias][0])][1]


# ---------------------------------------------------------------------------
# Values learned from the table
# ---------------------------------------------------------------------------

SAMPLES_SAMPLED = 150
# A table whose sample holds fewer genotypes (samples with two reads or more at
# a marker) than this is too small to learn from, and gets the default model.
# Simulated tables of 300 genotypes and more gave back an overdispersion of 61
# to 156 for a true 100.  Tables of 32 and 96 gave 10 to 165.
MIN_GENOTYPES_TO_LEARN = 300
# The genotypes must also come from at least this many samples.  One sample
# reaches 300 genotypes at 300 markers.  A simulated table of one tetraploid
# then learned an overdispersion of 227 to 1,060 for a true 50 and a typical F
# of -1, and stated 99% certainty for genotypes that were right 85% of the time.
MIN_SAMPLES_TO_LEARN = 3
# The default: an overdispersion and a background rate in the middle of what
# DArTag tables have shown (39 to 101, and 0.0005 to 0.004), no allelic bias,
# and markers near Hardy-Weinberg proportions.
DEFAULT_MODEL = TableModel(50.0, 0.002, log_bias_sd=0.0, inbreeding_prior=NormalPrior(0.0, 0.2))
BACKGROUND_RATES = (0.0003, 0.0005, 0.001, 0.002, 0.003, 0.005, 0.01, 0.02)
STARTING_BACKGROUND_RATE = 0.003
OVERDISPERSION_RANGE = (3.0, 1500.0)
LOG_BIAS_SDS = (0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1.0, 1.25, 1.5)
INBREEDING_VALUES = (-1.0, -0.7, -0.5, -0.33, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.75, 0.9, 0.98)
INBREEDING_WIDTHS = (0.02, 0.05, 0.1, 0.2, 0.4, 1.0, 10.0)
# A marker's evidence is traced over its log-bias every 0.5, then halfway
# between the best point and each neighbor until the evidence averaged over
# the bias stops changing, and read off every 0.0125.  At high depth the
# evidence peaks more sharply than a 0.5 grid shows.
BIAS_PROFILE_STEP = 0.5
BIAS_PROFILE_TOLERANCE = 0.01
BIAS_PROFILE_MAX_REFINEMENTS = 8
BIAS_PROFILE_READ_STEP = 0.0125
INBREEDING_PROFILE_READ_STEP = 0.02

Profile = Tuple[List[float], List[float]]  # a grid of values and the marker's log-evidence at each


@dataclasses.dataclass(frozen=True)
class NormalFit:
    """Result of ``most_probable_normal``."""

    center: float
    width: float
    log_likelihood: float


def interpolate(points: Sequence[float], values: Sequence[float], step: float) -> Profile:
    """Straight lines through ``(points, values)``, read off every ``step`` from the first point to the last."""
    read_points = []
    read_values = []
    segment = 0
    for index in range(int(round((points[-1] - points[0]) / step)) + 1):
        point = min(points[0] + index * step, points[-1])
        while segment < len(points) - 2 and point > points[segment + 1]:
            segment += 1
        slope = (values[segment + 1] - values[segment]) / (points[segment + 1] - points[segment])
        read_points.append(point)
        read_values.append(values[segment] + slope * (point - points[segment]))
    return read_points, read_values


def most_probable_normal(
    grid: Sequence[float],
    log_evidences: Sequence[Sequence[float]],
    centers: Sequence[float],
    widths: Sequence[float],
) -> NormalFit:
    """The normal distribution of a per-marker value under which the markers' reads are most probable.

    ``log_evidences[marker][i]`` is the marker's log-evidence with the value
    at ``grid[i]``.  For each candidate center and width, a marker's
    likelihood is its evidence averaged over the grid with the normal
    density as weights.  A width of 0 means every marker has the center value.
    """
    largest = [max(marker) for marker in log_evidences]
    scaled = [[math.exp(value - top) for value in marker] for marker, top in zip(log_evidences, largest)]
    best: Optional[NormalFit] = None
    for center in centers:
        nearest = min(range(len(grid)), key=lambda index: abs(grid[index] - center))
        for width in widths:
            if width == 0:
                weights = [float(index == nearest) for index in range(len(grid))]
            else:
                weights = [math.exp(-(((point - center) / width) ** 2) / 2) for point in grid]
            weight_total = sum(weights)
            log_likelihood = 0.0
            for marker, top in zip(scaled, largest):
                average = sum(weight * evidence for weight, evidence in zip(weights, marker)) / weight_total
                log_likelihood += top + math.log(max(average, 1e-300))
            if best is None or log_likelihood > best.log_likelihood:
                best = NormalFit(center, width, log_likelihood)
    return best


def bias_spread(grid: Sequence[float], log_evidences: Sequence[Sequence[float]]) -> NormalFit:
    """The spread of the log-bias over markers, or 0 where the table cannot tell.

    A spread above 0 is one more fitted value than no bias at all.  It is kept
    only if it makes the reads more probable by more than half the logarithm of
    the number of markers, the usual penalty for one extra value (Schwarz
    1978).  In inbred lines nearly every sample is homozygous, the reads say
    next to nothing about bias, and the unpenalized spread is noise.
    """
    with_bias = most_probable_normal(grid, log_evidences, centers=[0.0], widths=LOG_BIAS_SDS)
    without_bias = most_probable_normal(grid, log_evidences, centers=[0.0], widths=[0.0])
    penalty = math.log(len(log_evidences)) / 2
    if with_bias.log_likelihood - without_bias.log_likelihood > penalty:
        return with_bias
    return without_bias


def no_bias_profile(depths: Depths, ploidies: Sequence[int], model: TableModel) -> Optional[Profile]:
    """One marker's log-evidence at no allelic bias, as a profile of that one point.  None without reads."""
    fit = call_marker_at_bias(depths, ploidies, model)
    return None if fit is None else ([0.0], [fit.log_evidence])


def log_mean(log_values: Sequence[float]) -> float:
    """Logarithm of the mean of values given by their logarithms."""
    largest = max(log_values)
    return largest + math.log(sum(math.exp(value - largest) for value in log_values) / len(log_values))


def bias_profile(depths: Depths, ploidies: Sequence[int], model: TableModel) -> Optional[Profile]:
    """One marker's log-evidence over the log allelic bias.

    The marker is fitted at each bias outward from 0, each fit started from its
    inner neighbor's.  Points are then added halfway between the best point and
    each of its neighbors until the evidence averaged over the bias changes by
    less than ``BIAS_PROFILE_TOLERANCE`` on the log scale.  This is numerical
    integration on a grid that is refined where the evidence peaks.  Returns
    None for a marker without reads.
    """
    reads = marker_reads(depths, ploidies, model)  # the same at every bias
    center = call_marker_at_bias(depths, ploidies, model, reads=reads)
    if center is None:
        return None
    fits = {0.0: center}
    for direction in (1, -1):
        inner = center
        for step in range(1, int(round(LOG_BIAS_LIMIT / BIAS_PROFILE_STEP)) + 1):
            log_bias = direction * step * BIAS_PROFILE_STEP
            inner = call_marker_at_bias(
                depths, ploidies, model, log_bias, start=(inner.allele_frequencies, inner.inbreeding), reads=reads
            )
            fits[log_bias] = inner

    def profile() -> Profile:
        tried = sorted(fits)
        return interpolate(tried, [fits[log_bias].log_evidence for log_bias in tried], BIAS_PROFILE_READ_STEP)

    averaged = log_mean(profile()[1])
    for _ in range(BIAS_PROFILE_MAX_REFINEMENTS):
        tried = sorted(fits)
        best = max(range(len(tried)), key=lambda index: fits[tried[index]].log_evidence)
        best_fit = fits[tried[best]]
        for neighbor in (best - 1, best + 1):
            if 0 <= neighbor < len(tried):
                log_bias = (tried[best] + tried[neighbor]) / 2
                fits[log_bias] = call_marker_at_bias(
                    depths,
                    ploidies,
                    model,
                    log_bias,
                    start=(best_fit.allele_frequencies, best_fit.inbreeding),
                    reads=reads,
                )
        refined = log_mean(profile()[1])
        if abs(refined - averaged) < BIAS_PROFILE_TOLERANCE:
            break
        averaged = refined
    return profile()


def inbreeding_profile(depths: Depths, ploidies: Sequence[int], model: TableModel) -> Optional[Profile]:
    """One marker's log-evidence over the inbreeding F, at the marker's own best bias.

    Returns None for a marker without reads, and for a marker where the
    most probable genotypes of the samples F is learned from (of ploidy 2
    and more with two reads or more, ``informative_samples``) carry only
    one allele.  Taken as they are, those genotypes give the other allele a
    best frequency of 0, and then every F gives them the same probability.
    Once that frequency is above 0, homozygotes alone favor the highest F: a
    diploid is homozygous with probability (1 - p)^2 at F = 0 but 1 - p at
    F = 1.  The frequency is above 0 at every such marker, from the half
    copy the fit keeps for each allele, a sample with one read of the other
    allele, or a haploid that carries it.

    Deciding by the most probable genotypes is a rule of thumb: a marker can
    hold some evidence of a rare allele that no single genotype shows.
    """
    fit = call_marker(depths, ploidies, model)
    if fit is None:
        return None
    called = fit.genotypes[informative_samples(depths, ploidies, lowest_ploidy=2)]
    if (called > 0).any(axis=0).sum() < 2:
        return None
    reads = marker_reads(depths, ploidies, model)  # the same at every F
    log_evidences = [
        call_marker_at_bias(
            depths,
            ploidies,
            model,
            fit.log_bias,
            fixed_inbreeding=inbreeding,
            start=(fit.allele_frequencies, inbreeding),
            reads=reads,
        ).log_evidence
        for inbreeding in INBREEDING_VALUES
    ]
    return interpolate(INBREEDING_VALUES, log_evidences, INBREEDING_PROFILE_READ_STEP)


def profiles_of_markers(
    profile: Callable[..., Optional[Profile]],
    markers: Sequence[Depths],
    ploidies: Sequence[int],
    model: TableModel,
    pool,
) -> Tuple[List[float], List[List[float]], List[int]]:
    """Run ``profile`` on every marker in the worker processes of ``pool``.

    Returns the shared grid (empty when no marker has a profile), one row per
    marker with a profile, and the positions of those markers in ``markers``.
    """
    found = pool.map(functools.partial(profile, ploidies=ploidies, model=model), markers, chunksize=4)
    profiled = [index for index, marker in enumerate(found) if marker]
    grid = found[profiled[0]][0] if profiled else []
    return grid, [found[index][1] for index in profiled], profiled


def name_priority(name: str) -> int:
    """A number that depends on a marker's or sample's name alone and is spread evenly over names."""
    return int.from_bytes(hashlib.blake2b(name.encode(), digest_size=8).digest(), "big")


def order_of_names(names: Sequence[str]) -> List[int]:
    """Positions of ``names`` by their ``name_priority``: an order that does not depend on the order given.

    Two names with the same priority are ordered by the names themselves.
    """
    return sorted(range(len(names)), key=lambda index: (name_priority(names[index]), names[index]))


def informative_samples(depths: Depths, ploidies: Sequence[int], lowest_ploidy: int = 1) -> np.ndarray:
    """Which samples of a marker are of ``lowest_ploidy`` or more and have at least two reads.

    One read says next to nothing about the overdispersion or F.  Its chance of
    showing an allele depends on neither, except through the allelic bias and,
    below F = 0, through ``PRIOR_FLOOR``.  F has nothing to act on at ploidy 1,
    so what F is learned from counts samples of ploidy 2 and more.
    """
    return (np.asarray(ploidies) >= lowest_ploidy) & (np.asarray(depths).sum(axis=1) >= 2)


def enough_to_learn(depths_by_marker: Sequence[Depths], ploidies: Sequence[int], lowest_ploidy: int = 1) -> bool:
    """Whether the markers hold enough genotypes, from enough samples, to learn from.

    A genotype is a sample at a marker where it is one of
    ``informative_samples``.  The markers need ``MIN_GENOTYPES_TO_LEARN`` of
    them, from ``MIN_SAMPLES_TO_LEARN`` different samples or more.
    """
    markers_per_sample = np.zeros(len(ploidies), dtype=int)
    for depths in depths_by_marker:
        markers_per_sample += informative_samples(depths, ploidies, lowest_ploidy)
    return (
        int(markers_per_sample.sum()) >= MIN_GENOTYPES_TO_LEARN
        and np.count_nonzero(markers_per_sample) >= MIN_SAMPLES_TO_LEARN
    )


def learning_sample(
    depths_by_marker: Sequence[Depths],
    ploidies: Sequence[int],
    sample_names: Optional[Sequence[str]],
    samples: int,
) -> Tuple[List[np.ndarray], List[int]]:
    """The table the read model is learned from, and its samples' ploidies.

    The sample holds every two-allele marker in the list and the first
    ``samples`` samples in ``order_of_names`` (of their positions when no names
    are given), in that order.  What is learned then does not depend on the
    order of the table's columns or on the layout of a plate.  Taking every
    marker, and not every n-th, means that a marker added to the list or
    taken out of it changes the sample by that one marker.
    """
    two_allele = [depths for depths in depths_by_marker if len(depths[0]) == 2]
    names = sample_names if sample_names is not None else [str(index) for index in range(len(ploidies))]
    kept = order_of_names(names)[:samples]
    return [np.asarray(depths)[kept] for depths in two_allele], [ploidies[index] for index in kept]


def learn_table_model(
    depths_by_marker: Sequence[Depths],
    ploidies: Sequence[int],
    samples: int = SAMPLES_SAMPLED,
    workers: int = 2,
    report: Optional[Callable[[str], None]] = None,
    sample_names: Optional[Sequence[str]] = None,
    learn_inbreeding: bool = True,
    fit_bias: bool = True,
) -> TableModel:
    """Learn the read model, the bias spread and the typical inbreeding from a sample of the table.

    The sample is ``learning_sample``.  A table whose sample does not hold
    enough genotypes from enough samples (``enough_to_learn``) gets
    ``DEFAULT_MODEL`` instead.  The typical F is learned from the markers where
    both alleles are among the most probable genotypes of samples of ploidy 2
    and more with two reads or more (``inbreeding_profile``), and needs as
    many such genotypes, from as many samples, at those markers.
    With fewer, or without ``learn_inbreeding``, the model keeps the default F
    prior.  It is the same object that ``DEFAULT_MODEL`` holds, and
    ``learn_table`` checks for that object to tell whether F was learned.

    The overdispersion is found by a one-dimensional search at a starting
    background rate.  The background rate then steps along
    ``BACKGROUND_RATES`` for as long as a neighboring rate makes the reads
    more probable, with the overdispersion searched again after each step.
    The bias spread is the one that goes with the best pair.  The typical
    inbreeding is learned last, at that read model and bias spread.  Without
    ``fit_bias`` the bias spread is 0: every read model is judged by the
    markers' evidence at no bias, and no marker is called with a bias.

    ``report`` receives one line per read model tried.
    """
    sample, ploidies = learning_sample(depths_by_marker, ploidies, sample_names, samples)
    if not enough_to_learn(sample, ploidies):
        if report:
            report("too few genotypes or samples to learn from: the default model is used")
        return DEFAULT_MODEL
    with Pool(workers) as pool:   # one set of worker processes for every read model tried
        tried: Dict[Tuple[float, float], NormalFit] = {}

        def log_likelihood(overdispersion: float, background_rate: float) -> float:
            key = (round(overdispersion, 6), background_rate)
            if key not in tried:
                read_model = TableModel(overdispersion, background_rate)
                profile = bias_profile if fit_bias else no_bias_profile
                grid, log_evidences, _ = profiles_of_markers(profile, sample, ploidies, read_model, pool)
                if fit_bias:
                    tried[key] = bias_spread(grid, log_evidences)
                else:
                    tried[key] = most_probable_normal(grid, log_evidences, centers=[0.0], widths=[0.0])
                if report:
                    report(
                        f"overdispersion {overdispersion:8.1f}  background rate {background_rate:<7}"
                        f"  bias sd {tried[key].width:<5}  log-likelihood {tried[key].log_likelihood:.1f}"
                    )
            return tried[key].log_likelihood

        def best_overdispersion(background_rate: float, low: float, high: float) -> float:
            best_log = golden_section_maximum(
                lambda log_value: log_likelihood(math.exp(log_value), background_rate),
                math.log(low),
                math.log(high),
                tolerance=0.2,
            )
            return math.exp(best_log)

        rate_index = BACKGROUND_RATES.index(STARTING_BACKGROUND_RATE)
        overdispersion = best_overdispersion(BACKGROUND_RATES[rate_index], *OVERDISPERSION_RANGE)
        while True:
            here = log_likelihood(overdispersion, BACKGROUND_RATES[rate_index])
            neighbors = [index for index in (rate_index - 1, rate_index + 1) if 0 <= index < len(BACKGROUND_RATES)]
            better = max(neighbors, key=lambda index: log_likelihood(overdispersion, BACKGROUND_RATES[index]))
            if log_likelihood(overdispersion, BACKGROUND_RATES[better]) <= here:
                break
            rate_index = better
            searched = best_overdispersion(
                BACKGROUND_RATES[rate_index],
                max(overdispersion / 3, OVERDISPERSION_RANGE[0]),
                min(overdispersion * 3, OVERDISPERSION_RANGE[1]),
            )
            # Keep the overdispersion it came with unless the search found a better one.  Every step then makes
            # the reads more probable, so the steps cannot cycle.
            overdispersion = max(
                (overdispersion, searched), key=lambda value: log_likelihood(value, BACKGROUND_RATES[rate_index])
            )
        overdispersion, background_rate = max(tried, key=lambda key: tried[key].log_likelihood)
        model = TableModel(overdispersion, background_rate, log_bias_sd=tried[overdispersion, background_rate].width)
        if not learn_inbreeding:
            return dataclasses.replace(model, inbreeding_prior=DEFAULT_MODEL.inbreeding_prior)
        grid, log_evidences, profiled = profiles_of_markers(inbreeding_profile, sample, ploidies, model, pool)
        profiled_depths = [sample[index] for index in profiled]
        if not enough_to_learn(profiled_depths, ploidies, lowest_ploidy=2):
            if report:
                report("too few samples of ploidy 2 and more with two reads at markers with both alleles called "
                       "to learn the typical inbreeding: the default is used")
            return dataclasses.replace(model, inbreeding_prior=DEFAULT_MODEL.inbreeding_prior)
        typical = most_probable_normal(grid, log_evidences, centers=grid[::2], widths=INBREEDING_WIDTHS)
        if report:
            report(f"typical inbreeding {typical.center:.2f}, width {typical.width}, from {len(profiled)} markers")
        return dataclasses.replace(model, inbreeding_prior=NormalPrior(typical.center, typical.width))


# ---------------------------------------------------------------------------
# Neighbors: each sample's own allele frequencies
# ---------------------------------------------------------------------------

NEIGHBOR_COUNTS = (0, 5, 10, 20, 40, 80)
# A sample's frequencies are kept this far from 0 and 1.
FREQUENCY_LIMIT = 0.0005


@dataclasses.dataclass(frozen=True)
class Neighbors:
    """Every sample's neighbors as pairs: ``neighbor[i]`` is a neighbor of sample ``owner[i]``.

    A sample that should use the table's own frequencies owns no pair.
    ``markers_ranked_on`` counts the markers with reads they were found from.
    """

    owner: np.ndarray
    neighbor: np.ndarray
    markers_ranked_on: int = 0


@dataclasses.dataclass(frozen=True)
class MarkerShares:
    """One marker called without neighbors, as the neighbor search needs it.

    ``shares[sample]`` is the sample's expected share of the second allele
    and ``weights[sample]`` what that share counts for among its
    neighbors (``genotype_weights``).
    """

    shares: np.ndarray
    weights: np.ndarray
    frequency: float
    inbreeding: float
    log_bias: float
    depths: np.ndarray


def allele_shares(dosage_posteriors: np.ndarray, ploidies: np.ndarray) -> np.ndarray:
    """Each sample's expected share of each allele, ``[sample, allele]``, from its dosage posteriors."""
    dosages = np.arange(dosage_posteriors.shape[2])
    return (dosage_posteriors * dosages).sum(axis=2) / ploidies[:, None]


def genotype_weights(outlier_probabilities: np.ndarray) -> np.ndarray:
    """What each sample's allele shares at a marker count for among the samples it is a neighbor of.

    It is the probability that the sample's reads come from a genotype: 0
    for a sample without reads, near 0 for an outlier, near 1 otherwise.
    """
    return np.nan_to_num(1.0 - outlier_probabilities, nan=0.0)


def expected_shares(depths: Depths, ploidies: Sequence[int], model: TableModel) -> Optional[MarkerShares]:
    """Call a two-allele marker without neighbors and return each sample's expected share of the second allele."""
    fit = call_marker(depths, ploidies, model)
    if fit is None:
        return None
    frequency = fit.allele_frequencies[1]
    shares = allele_shares(fit.dosage_posteriors, np.asarray(ploidies))[:, 1]
    weights = genotype_weights(fit.outlier_probabilities)
    return MarkerShares(shares, weights, frequency, fit.inbreeding, fit.log_bias, np.asarray(depths))


def rank_neighbors(shares_by_sample: np.ndarray, most: int) -> np.ndarray:
    """For every sample, the ``most`` other samples whose shares differ least from its own, nearest first.

    ``shares_by_sample`` is ``[sample, marker]`` and the result is
    ``[sample, neighbor]``.  Samples at the same distance are taken in the
    order of the rows.
    """
    ranked = []
    for sample, own in enumerate(shares_by_sample):
        distances = ((shares_by_sample - own) ** 2).sum(axis=1)
        distances[sample] = np.inf
        ranked.append(np.argsort(distances, kind="stable")[:most])
    return np.array(ranked)


def shares_by_sample(markers: Sequence[MarkerShares]) -> np.ndarray:
    """Turn the markers' shares into one row per sample, ``[sample, marker]``, for ranking neighbors.

    A share is drawn toward the table's frequency by as much as its weight
    falls short of 1, so that a marker where a sample has no reads or is an
    outlier tells nothing about whom it resembles.
    """
    return np.stack(
        [marker.weights * marker.shares + (1.0 - marker.weights) * marker.frequency for marker in markers], axis=1
    )


def log_sample_prior_factors(allele_frequencies: np.ndarray, inbreeding: float, ploidy: int) -> np.ndarray:
    """``log_prior_factors`` for samples that each have their own frequencies.

    ``allele_frequencies`` is ``[sample, allele]`` and the result
    ``[sample, allele, dosage]``.
    """
    step = urn_step(inbreeding, ploidy)
    log_factors = np.zeros(allele_frequencies.shape + (ploidy + 1,))
    for copies_drawn in range(ploidy):
        weight = np.maximum(allele_frequencies + copies_drawn * step, PRIOR_FLOOR * allele_frequencies)
        log_factors[:, :, copies_drawn + 1] = log_factors[:, :, copies_drawn] + np.log(weight / (copies_drawn + 1))
    return log_factors


def log_sample_prior_totals(log_factors: np.ndarray, inbreeding: float) -> np.ndarray:
    """``log_prior_total`` for each sample of what ``log_sample_prior_factors`` returns."""
    sample_count, _, width = log_factors.shape
    ploidy = width - 1
    if inbreeding >= 0.0:
        return np.full(sample_count, log_prior_total_at_or_above_zero(inbreeding, ploidy))
    factors = np.exp(log_factors)
    through = factors[:, 0, :]  # the total over the alleles so far, by the copies they use between them
    for allele in range(1, factors.shape[1] - 1):
        with_allele = np.zeros_like(through)
        for dosage in range(ploidy + 1):
            with_allele[:, dosage:] += through[:, : ploidy + 1 - dosage] * factors[:, allele, dosage : dosage + 1]
        through = with_allele
    if factors.shape[1] == 1:
        return np.log(through[:, ploidy])
    return np.log((through[:, ::-1] * factors[:, -1, :]).sum(axis=1))


def count_log_likelihoods(
    judged_markers: Sequence[MarkerShares],
    ranked: np.ndarray,
    counts: Sequence[int],
    ploidies: Sequence[int],
    model: TableModel,
) -> np.ndarray:
    """For every sample and neighbor count, the log-probability of the sample's reads at the judged markers.

    ``ranked`` must come from other markers than the judged ones.  The
    sample's frequency at a judged marker is the weighted mean share of its
    nearest ``count`` neighbors, with the table's frequency counted as one
    more neighbor.  The result is ``[sample, count]``.
    """
    log_likelihoods = np.zeros((len(ploidies), len(counts)))
    for marker in judged_markers:
        share_sums = np.cumsum((marker.weights * marker.shares)[ranked], axis=1)
        weight_sums = np.cumsum(marker.weights[ranked], axis=1)
        for block in read_blocks(marker.depths, ploidies, model, marker.log_bias):
            for index, count in enumerate(counts):
                neighbor_sum = share_sums[block.samples, count - 1] if count else 0.0
                neighbor_weight = weight_sums[block.samples, count - 1] if count else 0.0
                frequency = np.clip(
                    (neighbor_sum + marker.frequency) / (neighbor_weight + 1), FREQUENCY_LIMIT, 1 - FREQUENCY_LIMIT
                )
                frequency = np.broadcast_to(frequency, block.samples.shape)
                log_prior = log_sample_prior_factors(
                    np.stack([1 - frequency, frequency], axis=1), marker.inbreeding, block.ploidy
                )
                log_prior_totals = log_sample_prior_totals(log_prior, marker.inbreeding)
                posterior = posterior_pass(block, log_prior, log_prior_totals, want_genotype=False)
                log_likelihoods[block.samples, index] += posterior.log_evidences
    return log_likelihoods


def find_neighbors(
    depths_by_marker: Sequence[Depths],
    ploidies: Sequence[int],
    model: TableModel,
    workers: int = 2,
    sample_names: Optional[Sequence[str]] = None,
) -> Neighbors:
    """Find each sample's neighbors, and how many of them it should use.

    The two-allele markers are called without neighbors.  They are split into the first and the second half of
    the list.  Neighbors ranked on one half give a sample's frequencies at the
    other half, and each sample gets the count under which its reads there
    are most probable.  A marker taken out of the list then moves one marker
    from one half to the other, where taking every other marker for a half
    would swap every marker after it.  Judging on the markers the neighbors
    were ranked on would make them look better than they are.  A sample for
    which no count beats the table's own frequencies gets no neighbors, and so
    does every sample of a table with fewer than two usable markers.

    The result holds each sample's chosen number of neighbors, ranked on all
    the sampled markers.  ``sample_names`` (positions when not given) set the
    order in which the samples are worked on, which breaks ties between samples
    at the same distance.
    """
    sample_count = len(ploidies)
    # The work is done with the samples in the order of their names, so that its result does not depend on
    # the order of the table's columns.  The pairs found are then put back in the order of the columns.
    names = sample_names if sample_names is not None else [str(index) for index in range(sample_count)]
    order = np.array(order_of_names(names), dtype=int)
    ploidies = [ploidies[index] for index in order]
    two_allele = [np.asarray(depths)[order] for depths in depths_by_marker if len(depths[0]) == 2]
    counts = [count for count in NEIGHBOR_COUNTS if count < sample_count]
    with Pool(workers) as pool:
        called = pool.map(functools.partial(expected_shares, ploidies=ploidies, model=model), two_allele, chunksize=8)
    called = [marker for marker in called if marker]
    if len(called) < 2 or len(counts) < 2:  # no markers to rank on and judge by, or nobody to be a neighbor
        nobody = np.array([], dtype=int)
        return Neighbors(nobody, nobody, 0)

    middle = len(called) // 2
    halves = (called[:middle], called[middle:])
    ranked_on_half = [rank_neighbors(shares_by_sample(half), counts[-1]) for half in halves]
    log_likelihoods = count_log_likelihoods(halves[1], ranked_on_half[0], counts, ploidies, model)
    log_likelihoods += count_log_likelihoods(halves[0], ranked_on_half[1], counts, ploidies, model)
    chosen = np.array(counts)[np.argmax(log_likelihoods, axis=1)]

    ranked = rank_neighbors(shares_by_sample(called), counts[-1])
    owner = np.repeat(np.arange(sample_count), chosen)
    neighbor = np.concatenate([ranked[sample, :count] for sample, count in enumerate(chosen)]).astype(int)
    return Neighbors(order[owner], order[neighbor], len(called))


def neighbor_frequencies(
    shares: np.ndarray, weights: np.ndarray, neighbors: Neighbors, table_frequencies: Sequence[float]
) -> np.ndarray:
    """Every sample's allele frequencies: the weighted mean share among its neighbors and the table.

    ``shares`` is ``[sample, allele]`` and ``weights`` what each sample's
    shares count for (``genotype_weights``).  The table's frequency counts
    as one more neighbor, so a sample without neighbors gets the table's
    frequencies.  The frequencies are kept ``FREQUENCY_LIMIT`` from 0 and 1.
    """
    sample_count, allele_count = shares.shape
    weight_of_pair = weights[neighbors.neighbor]
    weight_sums = np.bincount(neighbors.owner, weights=weight_of_pair, minlength=sample_count)
    frequencies = np.empty((sample_count, allele_count))
    for allele in range(allele_count):
        share_sums = np.bincount(
            neighbors.owner, weights=weight_of_pair * shares[neighbors.neighbor, allele], minlength=sample_count
        )
        frequencies[:, allele] = (share_sums + table_frequencies[allele]) / (weight_sums + 1)
    frequencies = np.clip(frequencies, FREQUENCY_LIMIT, 1 - FREQUENCY_LIMIT)
    return frequencies / frequencies.sum(axis=1, keepdims=True)


@dataclasses.dataclass
class BlockPriorSums:
    """What the search for F needs from one block: each sample's frequencies and weighted dosage posteriors."""

    ploidy: int
    frequencies: np.ndarray
    dosage_sums: np.ndarray
    sample_weights: np.ndarray


def expected_log_prior_by_sample(sums: Sequence[BlockPriorSums], inbreeding: float) -> float:
    """``expected_log_prior`` without a prior on F, when every sample has frequencies of its own."""
    total = 0.0
    for block in sums:
        log_factors = log_sample_prior_factors(block.frequencies, inbreeding, block.ploidy)
        total += float((block.dosage_sums * log_factors).sum())
        total -= float(block.sample_weights @ log_sample_prior_totals(log_factors, inbreeding))
    return total


def most_probable_inbreeding_by_sample(sums: Sequence[BlockPriorSums]) -> float:
    """``most_probable_inbreeding`` without a prior on F, when every sample has frequencies of its own."""
    return golden_section_maximum(
        lambda inbreeding: expected_log_prior_by_sample(sums, inbreeding),
        LOWEST_INBREEDING,
        HIGHEST_INBREEDING,
        tolerance=INBREEDING_TOLERANCE,
    )


def call_marker_with_neighbors(
    depths: Depths,
    ploidies: Sequence[int],
    model: TableModel,
    neighbors: Neighbors,
    max_passes: int = 60,
    first: Optional[MarkerCall] = None,
) -> Optional[MarkerCall]:
    """Call one marker with each sample's frequencies taken from its neighbors.

    The marker is first called without neighbors (``call_marker``;
    pass that call as ``first`` when it has been made already), which also
    fixes its allelic bias.  Every sample's frequencies are then set, once,
    to the weighted mean expected share among its neighbors in that call,
    with the table's frequency counted as one more neighbor.  This is the
    rule under which each sample's number of neighbors was chosen.

    With the frequencies held, only the inbreeding F is refitted.  It now
    measures what the neighbors leave unexplained, so the prior on F is not
    used, whether its typical F is the table's or the user's.  This is an EM
    for F alone.  Every pass makes the reads more
    probable, so the passes cannot cycle.  They stop when F moves by less than
    the tolerance it is fitted to.  The result keeps the allele frequencies
    of the first call, which are the table's.
    """
    if first is None:
        first = call_marker(depths, ploidies, model)
    if first is None or not len(neighbors.owner):
        return first
    depths = np.asarray(depths)
    ploidies = np.asarray(ploidies)
    refit_inbreeding = bool((ploidies[depths.sum(axis=1) > 0] > 1).any())   # F means nothing to haploids
    blocks = read_blocks(depths, ploidies, model, first.log_bias)
    inbreeding = first.inbreeding
    frequencies = neighbor_frequencies(
        allele_shares(first.dosage_posteriors, ploidies),
        genotype_weights(first.outlier_probabilities),
        neighbors,
        first.allele_frequencies,
    )

    change = math.inf
    for pass_number in range(max_passes + 1):
        final = pass_number == max_passes or (pass_number > 0 and change < INBREEDING_TOLERANCE)
        posteriors, sample_sums = [], []
        for block in blocks:
            log_priors = log_sample_prior_factors(frequencies[block.samples], inbreeding, block.ploidy)
            log_totals = log_sample_prior_totals(log_priors, inbreeding)
            posterior = posterior_pass(block, log_priors, log_totals, want_genotype=final)
            posteriors.append(posterior)
            sample_sums.append(
                BlockPriorSums(
                    block.ploidy,
                    frequencies[block.samples],
                    posterior.genotype_sum.dosage_posteriors * posterior.weights[:, None, None],
                    posterior.weights,
                )
            )
        if final:
            break
        if not refit_inbreeding:
            change = 0.0
            continue
        found = most_probable_inbreeding_by_sample(sample_sums)
        if expected_log_prior_by_sample(sample_sums, found) < expected_log_prior_by_sample(sample_sums, inbreeding):
            found = inbreeding  # the search stopped at a lower peak
        change = abs(found - inbreeding)
        inbreeding = found
    return marker_call(len(depths), blocks, posteriors, first.allele_frequencies, inbreeding, first.log_bias)


# ---------------------------------------------------------------------------
# A flag for markers that do not behave as the samples' ploidy says
# ---------------------------------------------------------------------------

# EPQ is reported on the phred scale and capped here.
HIGHEST_QUALITY = 999


@dataclasses.dataclass(frozen=True)
class EffectivePloidy:
    """Result of ``effective_ploidy``.

    ``ploidy`` is the candidate under which the reads are most probable,
    stated for a sample of the table's highest ploidy.  ``quality`` is ten
    times the base-10 logarithm of how many times more probable the reads are
    under it than under the runner-up.  ``log_evidence`` holds every
    candidate's value.
    """

    ploidy: int
    quality: int
    log_evidence: Dict[int, float]


def candidate_ploidies(ploidies: Sequence[int]) -> List[int]:
    """Candidate effective ploidies, stated for a sample of the highest ploidy in the table.

    Every even ploidy that divides the highest ploidy: 2 and 4 for a
    tetraploid, 2 and 6 for a hexaploid, 2, 4 and 8 for an octoploid.  A
    candidate is kept only if it gives every sample a whole, even number of
    copies of at least two, so a table that contains diploids has no candidate
    below its own ploidies.  The genotypes of such a candidate are a subset of
    the full ploidy's, and no allelic bias makes an ordinary marker look like
    them.  Twice the ploidy, and four copies in a hexaploid, are not
    candidates, because ordinary simulated markers were given them 6% to 22% of
    the time.
    """
    highest = max(ploidies)
    candidates = []
    for candidate in range(2, highest + 1, 2):
        if highest % candidate != 0:
            continue
        scaled = [ploidy * candidate / highest for ploidy in set(ploidies)]
        if all(value >= 2 and value == int(value) and int(value) % 2 == 0 for value in scaled):
            candidates.append(candidate)
    return candidates


def effective_ploidy(
    depths: Depths,
    ploidies: Sequence[int],
    model: TableModel,
    call: Callable[[Depths, Sequence[int], TableModel], Optional[MarkerCall]] = call_marker,
    call_at_own_ploidy: Optional[MarkerCall] = None,
) -> Optional[EffectivePloidy]:
    """The ploidy a marker behaves as: the candidate under which its reads are most probable.

    The marker is called in full at every candidate, with its own allele
    frequencies, inbreeding and bias, so a candidate is not favored for
    fitting the bias of another.  ``call_at_own_ploidy`` is the marker's
    call at the samples' own ploidies when it has been made already, so that
    it is not made twice.  Returns None for a marker without reads and for a
    table whose highest ploidy is odd.
    """
    highest = max(ploidies)
    log_evidence: Dict[int, float] = {}
    for candidate in candidate_ploidies(ploidies):
        scaled = [ploidy * candidate // highest for ploidy in ploidies]
        fit = call_at_own_ploidy if candidate == highest and call_at_own_ploidy else call(depths, scaled, model)
        if fit is None:
            return None
        log_evidence[candidate] = penalized_log_evidence(fit, model)
    if not log_evidence:  # an odd ploidy has no candidate
        return None
    # On a tie (a marker with a single allele fits every ploidy equally) the higher ploidy wins.
    ranked = sorted(log_evidence, key=lambda candidate: (round(log_evidence[candidate], 6), candidate), reverse=True)
    if len(ranked) == 1:
        return EffectivePloidy(ranked[0], 0, log_evidence)
    margin = log_evidence[ranked[0]] - log_evidence[ranked[1]]
    return EffectivePloidy(ranked[0], min(HIGHEST_QUALITY, int(round(10 * margin / math.log(10)))), log_evidence)


# ---------------------------------------------------------------------------
# Pass 1: read the table once and learn the values that all markers share
# ---------------------------------------------------------------------------

# With 100 markers in place of 1,000, learning took a tenth of the time, and ten sets of 100 markers gave
# an overdispersion of 39 to 153 on one table and 86 to 159 on another.
DEFAULT_LEARNING_MARKERS = 1000
MARKERS_PER_WORKER_IN_A_BATCH = 16


@dataclasses.dataclass
class TableScan:
    """What pass 1 keeps.

    ``contigs`` lists every marker that will get records with the length of its
    Ref tag, for the VCF headers.  ``learning_depths`` holds the target read
    counts, ``[sample, allele]``, of the markers the table is learned from, in
    the order of their ``name_priority``, so that what is learned does not
    depend on the order of the table.  ``markers_with_reference_tags`` counts
    the markers found in ``--reference-tags`` and ``has_variants`` says whether
    any row has a Variants cell.
    """

    marker_count: int
    contigs: List[Tuple[str, int]]
    learning_depths: List[np.ndarray]
    count_overflow: CountOverflowCheck
    rows_together: bool
    markers_with_reference_tags: int
    has_variants: bool


def target_depths(rows: Sequence[MadcRow], sample_count: int) -> Optional[np.ndarray]:
    """A marker's reference-type and alternate-type read counts, or None when it has no alternate row."""
    rows = [row for row in rows if row.sequence]
    if not any(row.category in ALTERNATE_CATEGORIES for row in rows):
        return None
    counts_by_row, _ = _without_negative_cells(rows)
    return np.array(target_allele_depths(rows, counts_by_row, sample_count)[0], dtype=np.int64)


def design_tags(design: Optional[Locus], rows: Sequence[MadcRow]) -> Tuple[str, str, Optional[int]]:
    """A marker's Ref tag, Alt tag and target position from ``--reference-tags``, or empty without an entry there."""
    if design is None:
        return "", "", None
    return design_as_written(design, rows)


def scan_table(
    markers: Iterable[MarkerRows],
    sample_count: int,
    designs: Dict[str, Locus],
    learning_markers: int = DEFAULT_LEARNING_MARKERS,
) -> TableScan:
    """Pass 1 over the markers.

    The markers to learn from are the ``learning_markers`` with the lowest
    ``name_priority`` among those with an alternate row.  Only their
    counts are held at any time.
    """
    contigs = []
    kept: List[Tuple[int, int, np.ndarray]] = []  # a heap whose first entry has the highest priority number
    overflow = CountOverflowCheck()
    seen = set()
    rows_together = True
    with_reference_tags = 0
    has_variants = False
    for order, (clone_id, rows) in enumerate(markers):
        if clone_id in seen:
            rows_together = False
            break
        seen.add(clone_id)
        for row in rows:
            overflow.add(clone_id, row.counts)
            has_variants = has_variants or row.variants is not None
        design = designs.get(clone_id)
        with_reference_tags += design is not None
        ref_tag = design_tags(design, rows)[0] or _first_sequence(rows, "Ref")
        if ref_tag:
            contigs.append((clone_id, len(ref_tag)))
        priority = name_priority(clone_id)
        if len(kept) < learning_markers or priority < -kept[0][0]:
            depths = target_depths(rows, sample_count)
            if depths is not None:
                heapq.heappush(kept, (-priority, order, depths))
                if len(kept) > learning_markers:
                    heapq.heappop(kept)
    lowest_priority_first = sorted(kept, reverse=True)
    return TableScan(
        len(seen), contigs, [depths for _, _, depths in lowest_priority_first], overflow, rows_together,
        with_reference_tags, has_variants,
    )


def scan_madc(
    path: Path, layout: MadcLayout, designs: Dict[str, Locus], learning_markers: int = DEFAULT_LEARNING_MARKERS
) -> Tuple[TableScan, Callable[[], Iterable[MarkerRows]]]:
    """Pass 1 over a MADC.  Also returns the way to read its markers again for pass 2.

    When a marker's rows are not together in the MADC, the table cannot be read
    a marker at a time.  It is then held in memory, and the command prints a
    note.
    """
    sample_count = len(layout.sample_names)
    read_again = functools.partial(markers_in_file_order, path, layout)
    scan = scan_table(read_again(), sample_count, designs, learning_markers)
    if scan.rows_together:
        return scan, read_again
    print(
        "note: the rows of some markers are not together in the MADC, so the whole table is held in memory; "
        "sort it by CloneID to avoid that",
        file=sys.stderr,
    )
    held = markers_held_in_memory(path, layout)
    return scan_table(held, sample_count, designs, learning_markers), lambda: held


@dataclasses.dataclass
class LearnedTable:
    """What pass 1 learned: the read model, and each sample's neighbors (None when they are not used).

    ``markers_for_model`` counts the markers with reads, among the samples
    learned from, that the read model was learned from (0 for the default
    read model).  ``inbreeding_learned`` says whether the typical F was learned
    from the table, and ``inbreeding_given`` whether it is the user's
    (``--inbreeding``).  With neither, it is the default model's.
    ``fit_bias`` is False when the user turned the allelic bias off
    (``--bias off``).
    """

    model: TableModel
    neighbors: Optional[Neighbors]
    markers_for_model: int = 0
    inbreeding_learned: bool = False
    inbreeding_given: bool = False
    fit_bias: bool = True

    @property
    def read_model_learned(self) -> bool:
        return self.markers_for_model > 0

    @property
    def samples_with_neighbors(self) -> int:
        return len(set(self.neighbors.owner.tolist())) if self.neighbors is not None else 0


def learn_table(
    scan: TableScan,
    ploidies: Sequence[int],
    jobs: int,
    use_neighbors: bool,
    sample_names: Sequence[str],
    inbreeding: Optional[float] = None,
    fit_bias: bool = True,
) -> LearnedTable:
    """Learn the read model and, unless switched off, each sample's neighbors from the markers pass 1 kept.

    A table too small to learn the read model from gets the default model and
    no neighbors, because a table too small for the read model is also too
    small to choose neighbors by.  Samples are chosen and ties between them
    broken by their names, so the order of the columns does not matter.

    With ``inbreeding`` (``--inbreeding``), the typical F is that value in
    every table and is not learned.  Its width is the default model's.  A
    typical F helped most where the table could not show it: in simulated
    tables of two samples a right value raised the share of right genotypes
    (tetraploid inbred lines: 92 to 97%).  In tables that learn F a right
    value moved it by 0.4 points at most, and a wrong one cost up to 24
    points.

    Without ``fit_bias`` (``--bias off``), no allelic bias is learned or fitted.
    """
    model = DEFAULT_MODEL
    if scan.learning_depths:
        model = learn_table_model(
            scan.learning_depths, ploidies, workers=jobs, sample_names=sample_names,
            learn_inbreeding=inbreeding is None, fit_bias=fit_bias,
        )
    read_model_learned = model is not DEFAULT_MODEL
    inbreeding_learned = model.inbreeding_prior is not DEFAULT_MODEL.inbreeding_prior
    inbreeding_given = inbreeding is not None
    if inbreeding_given:
        given = NormalPrior(inbreeding, DEFAULT_MODEL.inbreeding_prior.width)
        model = dataclasses.replace(model, inbreeding_prior=given)
    if not read_model_learned:
        return LearnedTable(model, None, inbreeding_given=inbreeding_given, fit_bias=fit_bias)
    sample, _ = learning_sample(scan.learning_depths, ploidies, sample_names, SAMPLES_SAMPLED)
    markers_for_model = sum(bool(depths.any()) for depths in sample)
    neighbors = None
    if use_neighbors:
        neighbors = find_neighbors(scan.learning_depths, ploidies, model, workers=jobs, sample_names=sample_names)
    return LearnedTable(model, neighbors, markers_for_model, inbreeding_learned, inbreeding_given, fit_bias)


# The learned table of this process.  It is the same for every marker and can be large (each
# sample's neighbors), so worker processes are started with it instead of being sent it with
# every batch.
_LEARNED: Optional[LearnedTable] = None


def set_learned_table(learned: LearnedTable) -> None:
    """Give this process the learned table.  Worker processes are started with it."""
    global _LEARNED
    _LEARNED = learned


# ---------------------------------------------------------------------------
# VCF records
# ---------------------------------------------------------------------------


@dataclasses.dataclass(frozen=True)
class CallOptions:
    """Settings of one ``madcats call`` run that the per-marker work needs."""

    vcf_types: Tuple[str, ...]
    min_depth: int = DEFAULT_MIN_DEPTH
    min_genotype_quality: int = DEFAULT_MIN_GENOTYPE_QUALITY
    max_other_fraction: Optional[float] = None
    max_outlier_probability: Optional[float] = None
    gap_band: int = GAP_BAND_DEFAULT
    genome_coordinates: bool = False


def _decimal(value: float, places: int = 4) -> str:
    """A number with at most ``places`` decimals and no trailing zeros."""
    text = f"{value:.{places}f}".rstrip("0").rstrip(".")
    return text if text not in ("", "-0") else "0"


def genotype_text(dosages: Optional[Sequence[int]], ploidy: int) -> str:
    """The VCF GT value for allele dosages (``[1, 0, 2]`` gives ``0/2/2``), or all-missing.

    Alleles are joined by ``/`` because the copies are not phased.
    """
    if dosages is None:
        return "/".join(["."] * ploidy)
    return "/".join(str(allele) for allele, dosage in enumerate(dosages) for _ in range(dosage))


def phred(chance: np.ndarray, highest: int) -> np.ndarray:
    """Phred-scale probabilities, capped at ``highest``."""
    with np.errstate(divide="ignore"):
        scaled = -10.0 * np.log10(chance)
    return np.minimum(highest, np.round(scaled)).astype(int)


def phred_scaled_likelihoods(
    depths: np.ndarray, ploidies: np.ndarray, model: TableModel, log_bias: float
) -> List[Optional[np.ndarray]]:
    """VCF PL of a two-allele record: each alternate dosage's likelihood relative to the most likely one.

    Returns one array per sample (None for a sample without reads), with an
    entry for every dosage up to the sample's ploidy.
    """
    by_sample: List[Optional[np.ndarray]] = [None] * len(depths)
    for block in read_blocks(depths, ploidies, model, log_bias):
        # The reference allele has ploidy - d copies when the alternate allele has d.
        log_likelihoods = block.log_read_factors[:, 0, ::-1] + block.log_read_factors[:, 1, :]
        relative = np.exp(log_likelihoods - log_likelihoods.max(axis=1, keepdims=True))
        for sample, row in zip(block.samples.tolist(), phred(relative, MAX_PHRED_LIKELIHOOD)):
            by_sample[sample] = row
    return by_sample


def format_record(
    chromosome: str,
    position: int,
    record_id: str,
    alleles: Sequence[str],
    depths: Sequence[Sequence[int]],
    excluded_depths: Optional[Sequence[int]],
    ploidies: Sequence[int],
    options: CallOptions,
    two_allele_model: bool,
    is_target: bool = False,
) -> Tuple[str, Counter]:
    """Call every sample at one record and format its VCF line.

    ``chromosome`` and ``position`` are the record's CHROM and POS: the marker
    and a position on its Ref tag, or those of the genome.  ``depths`` is
    ``[sample][allele]`` in the order of ``alleles``, whose first entry is the
    reference allele.  ``excluded_depths`` holds, per sample, the reads left
    out of the record (written as XD).  It is None for a haplotype record,
    which leaves none out.  Returns the line and its QC tallies.

    The genotype is the most probable one at the sample's ploidy, whatever the
    number of alleles, and MPP is the probability that it is right.  GQ is the
    same probability on the Phred scale.

    ``two_allele_model`` is True for the target and for another position with
    two alleles.  Such a record has its allelic bias fitted, GP and PL written
    and the two-allele flags added to INFO.  It is False for a haplotype
    record, including one that happens to have two alleles, so that every
    record of that file is called the same way.

    Every sample with reads gets a genotype.  OP, written beside the genotype,
    is the probability that the sample's reads fit no genotype.  GQ, MPP, DS
    and GP assume that the sample is not such an outlier.

    A genotype is written as missing, with its other values kept, when the
    sample has fewer than ``min_depth`` reads, has a GQ below
    ``min_genotype_quality``, had too large a share of its reads excluded
    or, only if the user set ``--max-outlier-probability``, has an OP above
    it.

    INFO carries the number of called samples (NS), the allele copies in
    their genotypes (AC, AN) and the reads of all samples (AD, DP).  It also
    carries the number of probable outliers (NOUT), the allele frequencies
    (AF), the inbreeding F and, with ``two_allele_model``, the allelic bias
    (BIAS) and the effective ploidy (EP, EPQ).  AF is the sum of DS divided
    by the sum of ploidies, both taken over the samples with reads.  The
    filters do not change it, and it is not the frequency fitted in the
    genotype prior.  The effective ploidy is found without neighbors.
    """
    learned = _LEARNED
    ploidy_of = np.asarray(ploidies)
    depths = np.asarray(depths, dtype=np.int64).reshape(len(ploidy_of), len(alleles))
    depth_of = depths.sum(axis=1)
    tallies: Counter = Counter(records=1)
    tallies["reads_used"] += int(depth_of.sum())
    excluded_reads = sum(excluded_depths) if excluded_depths is not None else 0
    tallies["reads_excluded"] += excluded_reads
    if excluded_reads and excluded_reads >= NOTABLE_EXCLUDED_READ_SHARE * (depth_of.sum() + excluded_reads):
        tallies["records_with_many_excluded_reads"] += 1

    without_neighbors = fit = None
    if len(alleles) > 1:
        call = call_marker if two_allele_model else call_marker_at_bias
        without_neighbors = fit = call(depths, ploidies, learned.model)
        if fit is not None and learned.neighbors is not None:
            fit = call_marker_with_neighbors(depths, ploidies, learned.model, learned.neighbors, first=fit)

    value_keys = ["GQ", "MPP", "OP", "DS"] + (["GP", "PL"] if two_allele_model else [])
    if fit is not None:
        has_reads = depth_of > 0
        quality = phred(np.where(has_reads, 1.0 - fit.genotype_posteriors, 1.0), MAX_GENOTYPE_QUALITY)
        mean_dosage = (fit.dosage_posteriors[:, 1:, :] * np.arange(fit.dosage_posteriors.shape[2])).sum(axis=2)
        if two_allele_model:
            phred_likelihoods = phred_scaled_likelihoods(depths, ploidy_of, learned.model, fit.log_bias)
    sample_columns = []
    samples_called = probable_outliers = 0
    called_copies = np.zeros(len(alleles), dtype=np.int64)
    for sample, ploidy in enumerate(ploidies):
        depth = int(depth_of[sample])
        excluded = excluded_depths[sample] if excluded_depths is not None else 0
        dosages = None
        outlier_probability = 0.0
        values = ["."] * len(value_keys)
        if depth == 0:
            missing_reason = "no_reads"
        elif len(alleles) == 1:
            # A record with one allele leaves one genotype.
            dosages, confidence, values = [ploidy], MAX_GENOTYPE_QUALITY, [str(MAX_GENOTYPE_QUALITY), "1", ".", "."]
            missing_reason = None
        else:
            dosages = fit.genotypes[sample].tolist()
            confidence = int(quality[sample])
            outlier_probability = float(fit.outlier_probabilities[sample])
            values = [
                str(confidence),
                _decimal(float(fit.genotype_posteriors[sample])),
                _decimal(outlier_probability, 3),
                ",".join(_decimal(value, 3) for value in mean_dosage[sample].tolist()),
            ]
            if two_allele_model:
                genotype_probabilities = fit.dosage_posteriors[sample, 1, : ploidy + 1].tolist()
                values.append(",".join(_decimal(probability) for probability in genotype_probabilities))
                values.append(",".join(map(str, phred_likelihoods[sample].tolist())))
            missing_reason = None
        if missing_reason is None:
            if depth < options.min_depth:
                missing_reason = "low_depth"
            elif confidence < options.min_genotype_quality:
                missing_reason = "low_confidence"
            elif options.max_other_fraction is not None and excluded > options.max_other_fraction * (depth + excluded):
                missing_reason = "excluded_read_share"
            elif (
                options.max_outlier_probability is not None and outlier_probability > options.max_outlier_probability
            ):
                missing_reason = "outlier_probability"
        tallies["genotypes"] += 1
        probable_outliers += outlier_probability > 0.5
        if missing_reason is None:
            samples_called += 1
            called_copies += dosages
            tallies["genotypes_called"] += 1
        else:
            dosages = None
            tallies[f"genotypes_missing_{missing_reason}"] += 1
        column = [genotype_text(dosages, ploidy), ",".join(map(str, depths[sample].tolist())), str(depth)]
        if excluded_depths is not None:
            column.append(str(excluded))
        sample_columns.append(":".join(column + values))

    info = ["TARGET"] if is_target else []
    info.append(f"NS={samples_called}")
    if len(alleles) > 1:
        info.append("AC=" + ",".join(map(str, called_copies[1:].tolist())))
    info.append(f"AN={int(called_copies.sum())}")
    info.append("AD=" + ",".join(map(str, depths.sum(axis=0).tolist())))
    info.append(f"DP={int(depth_of.sum())}")
    tallies["genotypes_more_probably_outliers"] += probable_outliers
    if fit is not None:
        info.append(f"NOUT={probable_outliers}")
        frequencies = mean_dosage[has_reads].sum(axis=0) / ploidy_of[has_reads].sum()
        info.append("AF=" + ",".join(_decimal(frequency) for frequency in frequencies.tolist()))
        info.append("PMC=" + _decimal(float(1.0 - fit.genotype_posteriors[has_reads].mean())))
        if (ploidy_of[has_reads] > 1).any():  # F means nothing when every sample with reads is haploid
            info.append("F=" + _decimal(fit.inbreeding, 3))
    if fit is not None and two_allele_model:
        if learned.model.log_bias_sd >= SMALLEST_BIAS_SD:
            # Written for the reference allele as updog reports it: below 1 it is over-represented.
            info.append("BIAS=" + _decimal(math.exp(-fit.log_bias), 3))
        effective = effective_ploidy(depths, ploidies, learned.model, call_at_own_ploidy=without_neighbors)
        if effective is not None and len(effective.log_evidence) > 1:  # a diploid has nothing to compare
            info += [f"EP={effective.ploidy}", f"EPQ={effective.quality}"]
    format_keys = ["GT", "AD", "DP"] + (["XD"] if excluded_depths is not None else []) + value_keys
    line = "\t".join(
        [chromosome, str(position), record_id, alleles[0], ",".join(alleles[1:]) or ".", ".", ".", ";".join(info),
         ":".join(format_keys)]
        + sample_columns
    )
    return line, tallies


@dataclasses.dataclass
class MarkerOutput:
    """What ``process_marker`` produced for one marker.

    ``lines`` holds the VCF lines per VCF type, ``tallies`` the QC counts
    keyed by ``(vcf type or "markers", name)``, and ``haplotype_alleles`` one
    ``(allele index, MADC allele IDs, sequence, total reads)`` entry per
    allele of the haplotype record.
    """

    clone_id: str
    lines: Dict[str, List[str]] = dataclasses.field(default_factory=dict)
    tallies: Counter = dataclasses.field(default_factory=Counter)
    haplotype_alleles: List[Tuple[int, str, str, int]] = dataclasses.field(default_factory=list)


def _first_sequence(rows: Sequence[MadcRow], category: str) -> str:
    return next((row.sequence for row in rows if row.category == category and row.sequence), "")


def design_as_written(design: Locus, rows: Sequence[MadcRow]) -> Tuple[str, str, int]:
    """A marker's Ref tag, Alt tag and 1-based target position, in the frame of its MADC rows.

    ``generate --remove-primers on`` writes every row without its primers.  The
    Ref row is then the design's Ref tag from the end of the left primer,
    possibly ending early.  When the table shows that, its Ref and Alt rows are
    the tags and the target is counted from the first base after the left
    primer.  Otherwise the design is used as it is.
    """
    after_left = len(design.left_primer)
    ref_row, alt_row = _first_sequence(rows, "Ref"), _first_sequence(rows, "Alt")
    if ref_row and ref_row != design.ref_tag and design.ref_tag.startswith(ref_row, after_left):
        return ref_row, alt_row, design.variant_pos + 1 - after_left
    return design.ref_tag, design.alt_tag, design.variant_pos + 1


def process_marker(task: MarkerTask, ploidies: Sequence[int], options: CallOptions) -> MarkerOutput:
    """Call one marker and format its records for every requested VCF type."""
    output = MarkerOutput(task.clone_id, lines={vcf_type: [] for vcf_type in options.vcf_types})
    sample_count = len(ploidies)
    rows = [row for row in task.rows if row.sequence]
    ref_tag = task.design_ref_tag or _first_sequence(rows, "Ref")
    alt_tag = task.design_alt_tag or _first_sequence(rows, "Alt")
    if not ref_tag:
        output.tallies[("markers", "skipped_no_ref_row")] += 1
        return output
    counts_by_row, samples_cleared = _without_negative_cells(rows)
    output.tallies[("markers", "sample_cells_cleared_for_negative_counts")] += samples_cleared

    def add(vcf_type: str, line: Optional[str], tallies: Counter) -> None:
        if line is not None:
            output.lines[vcf_type].append(line)
        for name, count in tallies.items():
            output.tallies[(vcf_type, name)] += count

    if options.genome_coordinates and task.genome_position is None:
        output.tallies[("markers", "skipped_no_genome_position")] += 1
        return output

    site_types = [vcf_type for vcf_type in (VCF_TARGET, VCF_ALL) if vcf_type in options.vcf_types]
    target = frame = None
    if site_types or options.genome_coordinates:   # the target also says where the tag lies on the genome
        # The Alt row's own Variants state the design when they were written against this Ref tag.
        alt_row = next((row for row in rows if row.category == "Alt" and row.sequence == alt_tag), None)
        stated = alt_row is not None and ref_tag == _first_sequence(rows, "Ref")
        designed = table_events(alt_row, ref_tag) if stated else None
        if designed is NOT_UNDERSTOOD:
            target, skip_reason = None, "variants_not_understood"
        else:
            target, skip_reason = resolve_target(
                ref_tag, alt_tag, task.declared_target_position, options.gap_band, designed
            )
        if target is None:
            for vcf_type in site_types:
                output.tallies[(vcf_type, f"targets_skipped_{skip_reason}")] += 1
            if options.genome_coordinates:
                output.tallies[("markers", "skipped_not_placed_without_a_target")] += 1
                return output
        elif options.genome_coordinates:
            frame, not_placed = genome_frame(task.genome_position, ref_tag, target)
            if frame is None:
                output.tallies[("markers", f"skipped_not_placed_{not_placed}")] += 1
                return output
        if target is not None and site_types:
            depths, other_depths = target_allele_depths(rows, counts_by_row, sample_count)
            chromosome, position, alleles = task.clone_id, target.position, [target.ref_allele, target.alt_allele]
            if frame is not None:
                chromosome, position, alleles = frame.chromosome, frame.target_position, frame.target_alleles
            line, tallies = format_record(
                chromosome, position, task.clone_id, alleles,
                depths, other_depths, ploidies, options, two_allele_model=True, is_target=True,
            )
            for vcf_type in site_types:
                add(vcf_type, line, tallies)

    if VCF_ALL in options.vcf_types:
        for line, tallies in _off_target_records(
            task.clone_id, rows, counts_by_row, ref_tag, alt_tag, target, ploidies, options, output.tallies, frame
        ):
            add(VCF_ALL, line, tallies)
        # The target was added first, so put the marker's records in position order.
        output.lines[VCF_ALL].sort(key=lambda record: int(record.split("\t", 2)[1]))

    if VCF_HAPLOTYPE in options.vcf_types:
        line, tallies, output.haplotype_alleles = _haplotype_record(
            task.clone_id, rows, counts_by_row, ref_tag, ploidies, options, frame
        )
        add(VCF_HAPLOTYPE, line, tallies)
    return output


def _off_target_records(
    clone_id: str,
    rows: Sequence[MadcRow],
    counts_by_row: Sequence[Sequence[int]],
    ref_tag: str,
    alt_tag: str,
    target: Optional[TargetVariant],
    ploidies: Sequence[int],
    options: CallOptions,
    tallies: Counter,
    frame: Optional[GenomeFrame] = None,
):
    """Yield ``format_record``'s result for each substitution site away from the target.

    A site is a Ref-tag position where at least one row with reads shows a
    base other than the Ref tag's.  Reads are grouped by the base their row
    shows there.  Reads of rows that do not show the position are excluded.
    Insertions and deletions are not written as records.  ``tallies`` gets
    the number of rows with reads that could not be read at all (read_row).
    """
    sample_count = len(ploidies)
    # variant_events needs a Locus but reads only its two tags.
    locus = Locus(
        index=0, marker=clone_id, left_primer="", right_primer="", ref_base="", alt_base="", variant_pos=-1,
        ref_tag=ref_tag, alt_tag=alt_tag or ref_tag,
    )
    # The table's own Variants are used when they were written against this Ref tag.
    stated = _first_sequence(rows, "Ref") == ref_tag
    readings = [read_row(locus, row, options.gap_band, stated) for row in rows]
    rows_with_reads = [index for index, counts in enumerate(counts_by_row) if any(counts)]
    tallies[("markers", "rows_with_reads_not_read_for_their_length")] += sum(
        1 for index in rows_with_reads if readings[index].understood and not readings[index].comparable
    )
    tallies[("markers", "rows_with_reads_whose_variants_were_not_understood")] += sum(
        1 for index in rows_with_reads if not readings[index].understood
    )
    target_is_substitution = target is not None and len(target.ref_allele) == len(target.alt_allele) == 1
    site_positions = sorted(
        {
            position
            for index in rows_with_reads
            if readings[index].comparable
            for position, base in readings[index].substitutions.items()
            if base in CONCRETE_BASES
            and ref_tag[position - 1] in CONCRETE_BASES
            and not (target_is_substitution and position == target.position)
        }
    )
    for position in site_positions:
        rows_by_base: Dict[str, List[int]] = {}
        rows_not_showing = []
        for index in rows_with_reads:
            base = readings[index].base_at(position)
            if base is None:
                rows_not_showing.append(index)
            else:
                rows_by_base.setdefault(base, []).append(index)
        depth_by_base = {
            base: _summed_counts(counts_by_row, indices, sample_count) for base, indices in rows_by_base.items()
        }
        reference_base = ref_tag[position - 1]
        depth_by_base.setdefault(reference_base, [0] * sample_count)
        # Alternate bases with the most reads first, then alphabetically.
        alternate_bases = sorted(
            (base for base in depth_by_base if base != reference_base),
            key=lambda base: (-sum(depth_by_base[base]), base),
        )
        alleles = [reference_base] + alternate_bases
        # The record's name keeps the position on the tag, whatever the coordinates of the file.
        chromosome, site_position, record_alleles = record_place(clone_id, frame, position, alleles)
        yield format_record(
            chromosome, site_position, f"{clone_id}_{position}", record_alleles,
            [[depth_by_base[base][sample] for base in alleles] for sample in range(sample_count)],
            _summed_counts(counts_by_row, rows_not_showing, sample_count),
            ploidies, options, two_allele_model=len(alleles) == 2,
        )


def _haplotype_record(
    clone_id: str,
    rows: Sequence[MadcRow],
    counts_by_row: Sequence[Sequence[int]],
    ref_tag: str,
    ploidies: Sequence[int],
    options: CallOptions,
    frame: Optional[GenomeFrame] = None,
) -> Tuple[Optional[str], Counter, List[Tuple[int, str, str, int]]]:
    """The marker's haplotype record: the Ref tag, then every other tag sequence with reads.

    Rows with the same sequence are added together.  Alternate alleles keep the
    order of their first row in the MADC.  With a ``frame`` the record is
    written on the genome.  The allele table keeps the sequences of the MADC,
    which for a marker on the reverse strand are the reverse complements of the
    record's alleles.

    A record with an ambiguity code other than N in an allele is not
    written (``None``, counted as ``skipped_ambiguity_code``).  VCF has no
    base for "A or G" in an alternate allele, and writing one base for it in
    REF could make REF the same as an allele that was read.
    """
    sample_count = len(ploidies)
    rows_by_sequence: Dict[str, List[int]] = {ref_tag: []}
    for index, row in enumerate(rows):
        rows_by_sequence.setdefault(row.sequence, []).append(index)
    depth_by_sequence = {
        sequence: _summed_counts(counts_by_row, indices, sample_count)
        for sequence, indices in rows_by_sequence.items()
    }
    sequences = [ref_tag] + [
        sequence for sequence in rows_by_sequence if sequence != ref_tag and any(depth_by_sequence[sequence])
    ]
    if any(set(sequence) - VCF_BASES for sequence in sequences):
        return None, Counter({"skipped_ambiguity_code": 1}), []
    # The record covers the whole Ref tag, so it starts at the tag's first base.
    chromosome, position = (frame.chromosome, frame.first_base) if frame is not None else (clone_id, 1)
    reverse = frame is not None and frame.reverse
    alleles = [reverse_complement(sequence) if reverse else sequence for sequence in sequences]
    # Haplotype records are called without an allelic bias, including those that happen to
    # have two alleles, so that every record of the file is called the same way.
    line, tallies = format_record(
        chromosome, position, clone_id, alleles,
        [[depth_by_sequence[sequence][sample] for sequence in sequences] for sample in range(sample_count)],
        None, ploidies, options, two_allele_model=False,
    )
    allele_table = [
        (
            allele_index,
            ";".join(rows[index].allele_id for index in rows_by_sequence[sequence]) or ".",
            sequence,
            sum(depth_by_sequence[sequence]),
        )
        for allele_index, sequence in enumerate(sequences)
    ]
    return line, tallies, allele_table


MARKER_COORDINATES_LINE = (
    "##madcatsCoordinates=marker-local: CHROM is a marker (CloneID) and POS is a 1-based position on its "
    "Ref tag. These are not genome coordinates."
)
GENOME_COORDINATES_LINE = (
    "##madcatsCoordinates=genome: CHROM and POS are on the forward strand of the genome, worked out from the "
    "position and strand given for each marker's target (--genome-positions). The alleles of a marker on the "
    "reverse strand are the reverse complements of its tags. REF is the allele of the marker's Ref tag, which "
    "was not compared with a genome. Records are sorted by chromosome, in the order of the table, and position."
)


NEIGHBOR_F_NOTE = (
    ". Because samples use neighbors, each record's F is fitted again without the typical F, after the samples' "
    f"allele frequencies are set from their neighbors. It can end at a limit of its search ({LOWEST_INBREEDING:g} "
    f"or {HIGHEST_INBREEDING:g})"
)


def model_description(learned: LearnedTable, sample_count: int) -> str:
    """One line for the VCF header and the QC report that says what the genotypes were called with."""
    model = learned.model
    given = ", except the typical F, which was given with --inbreeding"
    if not learned.read_model_learned:
        learned_from = "default values, because the table is too small to learn them from" + (
            given if learned.inbreeding_given else ""
        )
    elif learned.inbreeding_given:
        learned_from = "learned from this table" + given
    elif not learned.inbreeding_learned:
        learned_from = (
            "learned from this table except the typical F, which is the default because too few samples above "
            "ploidy 1 have two reads at markers with both alleles called"
        )
    else:
        learned_from = "all learned from this table"
    return (
        "Dirichlet-multinomial reads; genotype prior from each record's allele frequencies and inbreeding F; "
        f"an outlier class; {learned_from}: "
        f"overdispersion={model.overdispersion:.4g}, background_rate={model.background_rate:g}, "
        f"log_bias_sd={model.log_bias_sd:g}{'' if learned.fit_bias else ' (allelic bias turned off with --bias off)'}, "
        f"typical_F={model.inbreeding_prior.center:g} "
        f"(width {model.inbreeding_prior.width:g}), "
        f"samples_with_neighbors={learned.samples_with_neighbors} of {sample_count}"
        + (NEIGHBOR_F_NOTE if learned.samples_with_neighbors else "")
    )


def vcf_header(
    vcf_type: str,
    sample_names: Sequence[str],
    contigs: Sequence[Tuple[str, Optional[int]]],
    options: CallOptions,
    learned: LearnedTable,
) -> List[str]:
    """Header lines of one VCF.  It carries no date, so the same input gives the same file.

    ``contigs`` are the markers with the lengths of their Ref tags, or with
    ``--genome-positions`` the chromosomes, whose lengths are not known.
    """
    other_fraction = "none" if options.max_other_fraction is None else format(options.max_other_fraction, "g")
    outlier_filter = "none" if options.max_outlier_probability is None else format(options.max_outlier_probability, "g")
    two_allele_records = vcf_type != VCF_HAPLOTYPE
    lines = [
        "##fileformat=VCFv4.3",
        f"##source=MADCATS call v{__version__}",
        f"##madcatsVcfType={vcf_type}",
        GENOME_COORDINATES_LINE if options.genome_coordinates else MARKER_COORDINATES_LINE,
        "##madcatsModel=" + model_description(learned, len(sample_names)),
        f"##madcatsFilters=min_dp={options.min_depth}, min_gq={options.min_genotype_quality}, "
        f"max_other_fraction={other_fraction}, max_outlier_probability={outlier_filter}. "
        "A genotype that fails a filter is written as missing, and its other values are kept. Every other sample "
        "with reads has its most probable genotype, whatever its probability",
    ]
    lines += [
        f"##contig=<ID={name}>" if length is None else f"##contig=<ID={name},length={length}>"
        for name, length in contigs
    ]
    if two_allele_records:
        lines.append('##INFO=<ID=TARGET,Number=0,Type=Flag,Description="The variant the marker was designed for">')
    lines += [
        '##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of samples with a called genotype">',
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in called genotypes, for each alternate '
        'allele">',
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">',
        '##INFO=<ID=AD,Number=R,Type=Integer,Description="Total reads of each allele across samples, REF first">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total reads used across samples (the sum of AD)">',
        '##INFO=<ID=NOUT,Number=1,Type=Integer,Description="Number of samples with OP above 0.5, whether or not '
        'their GT is written">',
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Estimated frequency of each alternate allele: the sum of DS '
        'divided by the sum of ploidies, both taken over the samples with reads, whether or not their GT is '
        'written">',
        '##INFO=<ID=PMC,Number=1,Type=Float,Description="Mean probability that a genotype is wrong: one minus the '
        'mean of MPP over the samples with reads, whether or not their GT is written">',
        '##INFO=<ID=F,Number=1,Type=Float,Description="Fitted inbreeding of the record in the genotype prior: '
        'above 0 an excess of homozygotes, below 0 an excess of heterozygotes">',
    ]
    if two_allele_records:
        lines += [
            '##INFO=<ID=BIAS,Number=1,Type=Float,Description="Fitted allelic bias, as updog reports it: below 1 the '
            'reads favor the reference allele and above 1 the alternate allele (two-allele records)">',
            '##INFO=<ID=EP,Number=1,Type=Integer,Description="Effective ploidy: the ploidy, among those that divide '
            "the samples' own, under which the record's reads are most probable. In a table of mixed ploidy it is "
            'stated for a sample of the highest ploidy. EP is a flag only, and GT is at the sample\'s own ploidy '
            '(two-allele records)">',
            '##INFO=<ID=EPQ,Number=1,Type=Integer,Description="Phred-scaled support for EP over the next best '
            'ploidy">',
        ]
    lines += [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Most probable genotype. Allele copies are unphased">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads of each allele, REF first">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Reads used for the call (the sum of AD)">',
    ]
    if two_allele_records:
        lines.append(
            '##FORMAT=<ID=XD,Number=1,Type=Integer,Description="Reads left out of AD and DP: reads of Other rows at a '
            'target, and reads of rows that do not show the position at other records">'
        )
    lines += [
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Phred-scaled posterior probability that GT is wrong, '
        'given that the sample is not an outlier (see OP)">',
        '##FORMAT=<ID=MPP,Number=1,Type=Float,Description="Posterior probability that the whole genotype is right, '
        'given that the sample is not an outlier (see OP)">',
        '##FORMAT=<ID=OP,Number=1,Type=Float,Description="Posterior probability that the sample is an outlier at '
        'this record: its reads fit none of the genotypes">',
        '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Posterior mean number of copies of each alternate allele, '
        'given that the sample is not an outlier">',
    ]
    if two_allele_records:
        lines += [
            '##FORMAT=<ID=GP,Number=G,Type=Float,Description="Posterior probability of each genotype, from no copy '
            'of the alternate allele to all copies, given that the sample is not an outlier (two-allele records)">',
            '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled likelihood of each genotype relative '
            'to the most likely one, in the order of GP and before the prior (two-allele records)">',
        ]
    columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
    lines.append("\t".join(columns + list(sample_names)))
    return lines


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


def sort_vcf_by_position(path: Path, chromosomes: Sequence[str]) -> None:
    """Put the records of a finished VCF in the order of the genome: ``chromosomes`` as listed, then position.

    The file is not read into memory.  One pass notes where each record starts
    and how long it is (about 40 bytes a record with the sort), and the records
    are then copied in order to a new file that takes the place of the old one.
    Records at the same position keep the order they were written in.
    """
    rank_of = {name.encode(): rank for rank, name in enumerate(chromosomes)}
    ranks, positions, starts, lengths = (array.array("q") for _ in range(4))
    header_end = 0
    with path.open("rb") as handle:
        start = 0
        in_header = True
        for line in handle:
            if in_header:
                # The header ends with the #CHROM line.  A record's CHROM may itself begin with
                # #.
                in_header = not line.startswith(b"#CHROM\t")
                header_end = start + len(line)
            else:
                chromosome, position, _ = line.split(b"\t", 2)
                ranks.append(rank_of[chromosome])
                positions.append(int(position))
                starts.append(start)
                lengths.append(len(line))
            start += len(line)
    order = np.lexsort((np.frombuffer(positions, dtype=np.int64), np.frombuffer(ranks, dtype=np.int64)))
    in_order = path.with_name(path.name + ".sorting")
    with path.open("rb") as handle, in_order.open("wb") as sorted_handle:
        sorted_handle.write(handle.read(header_end))
        for record in order:
            handle.seek(starts[record])
            sorted_handle.write(handle.read(lengths[record]))
    os.replace(in_order, path)


def _fraction(value: str) -> float:
    parsed = float(value)
    if not 0 <= parsed <= 1:
        raise argparse.ArgumentTypeError("must be between 0 and 1")
    return parsed


def _file_path(value: str) -> str:
    """An option that names a file.  An empty value, as from an unset shell variable, is not taken for no option."""
    if not value.strip():
        raise argparse.ArgumentTypeError("needs the path of a file, and an empty value was given")
    return value


def _inbreeding(value: str) -> float:
    try:
        parsed = float(value)
    except ValueError:
        parsed = math.nan
    if not LOWEST_INBREEDING <= parsed <= 1:
        raise argparse.ArgumentTypeError(f"must be between {LOWEST_INBREEDING:g} and 1")
    return parsed


def batches(items: Iterable, size: int) -> Iterator[List]:
    """The items in lists of ``size``.  The last list may be shorter."""
    items = iter(items)
    while True:
        batch = list(itertools.islice(items, size))
        if not batch:
            return
        yield batch


def run_call(args: argparse.Namespace) -> int:
    """Call genotypes from a MADC in two passes and write the requested VCFs (see the module docstring)."""
    madc = Path(args.madc)
    if not madc.is_file():
        raise MadcError(f"MADC not found: {madc}")
    started = time.time()
    vcf_types = tuple(vcf_type for vcf_type in VCF_TYPES if vcf_type in args.vcf)
    layout = madc_layout(madc)
    samples_in_madc = layout.sample_names
    sample_list = args.samples or args.exclude_samples
    listed_not_in_madc: List[str] = []
    if sample_list:
        listed = read_sample_list(Path(sample_list))
        listed_not_in_madc = sorted(set(listed) - set(samples_in_madc))
        if listed_not_in_madc:
            print(
                f"note: {len(listed_not_in_madc):,} samples in {sample_list} are not in the MADC "
                f"(first: {listed_not_in_madc[0]})",
                file=sys.stderr,
            )
        layout = layout_of_samples(layout, listed, keep=bool(args.samples))
        if not layout.sample_names:
            raise MadcError(f"No sample of the MADC is left to call with the samples in {sample_list}")
        print(
            f"Samples: calling {len(layout.sample_names):,} of the {len(samples_in_madc):,} in the MADC",
            file=sys.stderr,
        )
    sample_names = layout.sample_names
    ploidy_by_sample = read_ploidy_table(Path(args.ploidy_file)) if args.ploidy_file else {}
    ploidies = [ploidy_by_sample.get(name, args.ploidy) for name in sample_names]
    samples_not_in_madc = sorted(set(ploidy_by_sample) - set(samples_in_madc))
    if samples_not_in_madc:
        print(
            f"note: {len(samples_not_in_madc):,} samples in {args.ploidy_file} are not in the MADC "
            f"(first: {samples_not_in_madc[0]})",
            file=sys.stderr,
        )
    designs = {}
    if args.reference_tags:
        designs = {locus.marker: locus for locus in load_reference_tags(Path(args.reference_tags))}
    genome_positions = read_genome_positions(Path(args.genome_positions)) if args.genome_positions else None

    scan, markers = scan_madc(madc, layout, designs, args.learning_markers)
    if not scan.marker_count:
        raise MadcError(f"MADC has no allele rows: {madc}")
    # Without genome positions a marker's CloneID is the CHROM of its records.  It is always their
    # ID.
    for clone_id, _ in scan.contigs:
        problem = vcf_name_problem(clone_id, as_chromosome=genome_positions is None)
        if problem:
            raise MadcError(f"CloneID {clone_id!r} cannot be written in a VCF: {problem}")
    overflow_warning = scan.count_overflow.warning(madc)
    if overflow_warning:
        print(overflow_warning, file=sys.stderr)
    learned = learn_table(
        scan, ploidies, args.jobs, use_neighbors=not args.no_neighbors, sample_names=sample_names,
        inbreeding=args.inbreeding, fit_bias=args.bias == "on",
    )
    set_learned_table(learned)
    learned_after = time.time() - started
    print("Model: " + model_description(learned, len(sample_names)), file=sys.stderr)
    if not learned.read_model_learned and scan.marker_count > args.learning_markers:
        print(
            f"note: the {len(scan.learning_depths):,} learning markers hold too few observations to learn the "
            f"model from, and the MADC has {scan.marker_count:,} markers. A larger --learning-markers may be enough",
            file=sys.stderr,
        )

    options = CallOptions(
        vcf_types=vcf_types,
        min_depth=args.min_dp,
        min_genotype_quality=args.min_gq,
        max_other_fraction=args.max_other_fraction,
        max_outlier_probability=args.max_outlier_probability,
        gap_band=args.max_indel_length,
        genome_coordinates=genome_positions is not None,
    )
    contigs: Sequence[Tuple[str, Optional[int]]] = scan.contigs
    if genome_positions is not None:
        # Chromosomes in the order the table first names them.
        contigs = [(name, None) for name in dict.fromkeys(place.chromosome for place in genome_positions.values())]
    prefix = str(args.output_prefix)
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    paths = {vcf_type: Path(prefix + VCF_FILE_SUFFIX[vcf_type]) for vcf_type in vcf_types}
    alleles_path = Path(prefix + ".haplotypes.alleles.csv") if VCF_HAPLOTYPE in vcf_types else None
    tallies: Counter = Counter()
    process = functools.partial(process_marker, ploidies=ploidies, options=options)
    tasks = (
        MarkerTask(
            clone_id, rows, *design_tags(designs.get(clone_id), rows),
            genome_position=genome_positions.get(clone_id) if genome_positions else None,
        )
        for clone_id, rows in markers()
    )
    pool = Pool(args.jobs, initializer=set_learned_table, initargs=(learned,)) if args.jobs > 1 else None
    handles = {vcf_type: path.open("w", encoding="utf-8") for vcf_type, path in paths.items()}
    alleles_handle = alleles_path.open("w", newline="", encoding="utf-8") if alleles_path else None
    try:
        for vcf_type, handle in handles.items():
            handle.write("\n".join(vcf_header(vcf_type, sample_names, contigs, options, learned)) + "\n")
        if alleles_handle:
            allele_table = csv.writer(alleles_handle)
            allele_table.writerow(["CloneID", "AlleleIndex", "AlleleIDs", "AlleleSequence", "TotalReads"])
        # A batch is called and written before the next is read, so memory does not grow with the markers.
        for batch in batches(tasks, MARKERS_PER_WORKER_IN_A_BATCH * args.jobs):
            outputs = pool.map(process, batch, chunksize=4) if pool else map(process, batch)
            for output in outputs:
                tallies.update(output.tallies)
                for vcf_type, handle in handles.items():
                    handle.writelines(line + "\n" for line in output.lines[vcf_type])
                for entry in output.haplotype_alleles:
                    allele_table.writerow([output.clone_id, *entry])
    finally:
        if pool:
            pool.terminate()
        for handle in list(handles.values()) + ([alleles_handle] if alleles_handle else []):
            handle.close()
    if genome_positions is not None:
        # Markers come in the order of the MADC, which need not be that of the genome.
        for path in paths.values():
            sort_vcf_by_position(path, [name for name, _ in contigs])

    per_type = {
        vcf_type: {name: count for (group, name), count in sorted(tallies.items()) if group == vcf_type}
        for vcf_type in vcf_types
    }
    model = learned.model
    qc_path = Path(args.qc_output) if args.qc_output else Path(prefix + ".qc.json")
    qc = {
        "pipeline": "MADCATS",
        "command": "call",
        "version": __version__,
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "inputs": {
            "madc": str(madc.resolve()),
            "reference_tags": str(Path(args.reference_tags).resolve()) if args.reference_tags else None,
            "genome_positions": str(Path(args.genome_positions).resolve()) if args.genome_positions else None,
            "ploidy_file": str(Path(args.ploidy_file).resolve()) if args.ploidy_file else None,
            "samples": str(Path(args.samples).resolve()) if args.samples else None,
            "exclude_samples": str(Path(args.exclude_samples).resolve()) if args.exclude_samples else None,
        },
        "parameters": {
            "vcf": list(vcf_types),
            "ploidy": args.ploidy,
            "inbreeding": args.inbreeding,
            "bias": args.bias,
            "learning_markers": args.learning_markers,
            "no_neighbors": args.no_neighbors,
            "min_dp": args.min_dp,
            "min_gq": args.min_gq,
            "max_other_fraction": args.max_other_fraction,
            "max_outlier_probability": args.max_outlier_probability,
            "max_indel_length": args.max_indel_length,
            "jobs": args.jobs,
        },
        "model": model_description(learned, len(sample_names)),
        "learned": {
            "from_this_table": learned.read_model_learned,
            "markers_kept_for_learning": len(scan.learning_depths),
            "markers_the_model_was_learned_from": learned.markers_for_model,
            "markers_neighbors_were_found_from": learned.neighbors.markers_ranked_on if learned.neighbors else 0,
            "overdispersion": round(model.overdispersion, 4),
            "background_rate": model.background_rate,
            "log_bias_sd": model.log_bias_sd,
            "typical_inbreeding": model.inbreeding_prior.center,
            "inbreeding_width": model.inbreeding_prior.width,
            "typical_inbreeding_from_this_table": learned.inbreeding_learned,
            "typical_inbreeding_given": learned.inbreeding_given,
            "samples_with_neighbors": learned.samples_with_neighbors,
        },
        "coordinates": "genome" if genome_positions is not None else "marker-local",
        "samples": {
            "count": len(sample_names),
            "in_madc": len(samples_in_madc),
            "by_ploidy": {str(ploidy): count for ploidy, count in sorted(Counter(ploidies).items())},
            "ploidy_file_samples_not_in_madc": len(samples_not_in_madc),
            "sample_list_samples_not_in_madc": len(listed_not_in_madc),
        },
        "markers": {
            "in_madc": scan.marker_count,
            "with_reference_tags": scan.markers_with_reference_tags,
            "rows_together": scan.rows_together,
            **{name: count for (group, name), count in sorted(tallies.items()) if group == "markers"},
        },
        "count_overflow": scan.count_overflow.summary(),
        "vcfs": {vcf_type: {"path": str(paths[vcf_type]), **per_type[vcf_type]} for vcf_type in vcf_types},
        "outputs": {"haplotype_alleles": str(alleles_path) if alleles_path else None},
        "seconds": {"reading_and_learning": round(learned_after, 1), "total": round(time.time() - started, 1)},
    }
    _write_json(qc_path, qc)

    for vcf_type in vcf_types:
        counts = per_type[vcf_type]
        genotypes = counts.get("genotypes", 0)
        called = counts.get("genotypes_called", 0)
        share = called / genotypes if genotypes else 0.0
        print(
            f"{paths[vcf_type]}: {counts.get('records', 0):,} records, {called:,} of {genotypes:,} genotypes "
            f"called ({share:.1%})",
            file=sys.stderr,
        )
        skipped = sum(count for name, count in counts.items() if name.startswith("targets_skipped_"))
        if skipped:
            print(
                f"  {skipped:,} markers have no target record because the designed variant could not be "
                "identified. See the QC JSON, and give --reference-tags if you have them",
                file=sys.stderr,
            )
        unread = tallies.get(("markers", "rows_with_reads_not_read_for_their_length"), 0)
        if unread and vcf_type == VCF_ALL:
            print(
                f"  {unread:,} rows with reads differ in length from their marker's Ref row and were not read. "
                "Their reads are in XD"
                + (
                    ""
                    if scan.has_variants
                    else ". The MADC has no Variants column, which call needs to read these rows. Call a table "
                    "written with generate --remove-primers on with its Variants column"
                ),
                file=sys.stderr,
            )
        not_understood = tallies.get(("markers", "rows_with_reads_whose_variants_were_not_understood"), 0)
        if not_understood and vcf_type == VCF_ALL:
            print(
                f"  {not_understood:,} rows with reads have a Variants cell this version of call cannot read and "
                "were not read. Their reads are in XD. Call the table with the madcats version that wrote it",
                file=sys.stderr,
            )
    without_position = tallies.get(("markers", "skipped_no_genome_position"), 0)
    if without_position:
        print(
            f"{without_position:,} markers are not in {args.genome_positions} and have no records",
            file=sys.stderr,
        )
    not_placed = tallies.get(("markers", "skipped_not_placed_without_a_target"), 0)
    if not_placed:
        print(
            f"{not_placed:,} markers have no records because their target could not be identified, and the "
            "position given is that of the target. Give --reference-tags if you have them",
            file=sys.stderr,
        )
    needs_bases = tallies.get(("markers", "skipped_not_placed_target_needs_bases_before_the_tag"), 0)
    if needs_bases:
        print(
            f"{needs_bases:,} markers have no records because their target is an insertion or deletion at the "
            "start of the tag whose place on the genome depends on bases before the tag",
            file=sys.stderr,
        )
    before_start = tallies.get(("markers", "skipped_not_placed_tag_before_chromosome_start"), 0)
    if before_start:
        print(
            f"{before_start:,} markers have no records because, at the position and strand given, their tag "
            "would start before the chromosome. Check those lines of the genome positions",
            file=sys.stderr,
        )
    print(f"Wrote QC to {qc_path}", file=sys.stderr)
    return 0


def add_call_command(subparsers) -> None:
    calling = subparsers.add_parser(
        "call",
        help=(
            "call genotypes from a MADC and write target, all-variant or haplotype VCFs (experimental, "
            "requires NumPy)"
        ),
        description=(
            "Estimate each sample's genotype from the read counts in a MADC and write one VCF for each record "
            "type chosen with --vcf. Ploidy can differ between samples and is the only value the model needs "
            "from the user. The command learns the overdispersion, the background rate, the allelic bias, the "
            "inbreeding and each sample's most similar samples from the table. By default, coordinates are "
            "marker-local: CHROM is the marker and POS is a position on its Ref tag. With --genome-positions, "
            "the command writes genome coordinates. Experimental in 0.16.0. Requires NumPy: "
            "pip install 'madcats[call]'."
        ),
    )

    files = calling.add_argument_group("input and output")
    files.add_argument(
        "--madc",
        required=True,
        help=(
            "MADC to call from, plain or gzipped. It can be a MADC written by generate or filter-paralogs, a "
            "vendor DArT MADC (with or without its starred preamble) or a HapApp fixed-allele-ID MADC"
        ),
    )
    files.add_argument(
        "--output-prefix",
        required=True,
        metavar="PREFIX",
        help=(
            "path prefix of the outputs: PREFIX.targets.vcf, PREFIX.all.vcf and PREFIX.haplotypes.vcf (with "
            "PREFIX.haplotypes.alleles.csv) as chosen by --vcf, and PREFIX.qc.json"
        ),
    )
    files.add_argument(
        "--vcf",
        nargs="+",
        choices=VCF_TYPES,
        default=[VCF_TARGET],
        metavar="TYPE",
        help=(
            "record types to write, one VCF each. Choose one or more of target (the variant each marker was "
            "designed for), all (the targets plus every other base substitution in the tags) and haplotype "
            f"(whole tag sequences as alleles) (default: {VCF_TARGET})"
        ),
    )
    files.add_argument("--qc-output", help="QC JSON (default: PREFIX.qc.json)")

    panel = calling.add_argument_group("samples and panel")
    sample_choice = panel.add_mutually_exclusive_group()
    sample_choice.add_argument(
        "--samples", type=_file_path, metavar="FILE",
        help=(
            "file with one sample name per line. call uses only these samples, in the column order of the MADC. "
            "The other samples do not contribute to the model, the allele frequencies or the neighbors. Cannot "
            "be combined with --exclude-samples (default: every sample)"
        ),
    )
    sample_choice.add_argument(
        "--exclude-samples", type=_file_path, metavar="FILE",
        help=(
            "file with one sample name per line. call leaves these samples out, as if their columns were not "
            "in the MADC. Use it for blanks, failed samples or controls. Cannot be combined with --samples"
        ),
    )
    panel.add_argument(
        "--ploidy", type=positive_int, default=DEFAULT_PLOIDY,
        help=f"ploidy of every sample not listed in --ploidy-file (default: {DEFAULT_PLOIDY})",
    )
    panel.add_argument(
        "--ploidy-file", type=_file_path,
        help="two-column table of sample name and ploidy, tab- or comma-separated, with or without a header line",
    )
    panel.add_argument(
        "--inbreeding", type=_inbreeding, default=None, metavar="F",
        help=(
            "expected inbreeding coefficient F of the samples, from -1 to 1. F is the departure of the "
            "genotype frequencies from Hardy-Weinberg proportions among the samples called: 0 for none, above 0 "
            "for an excess of homozygotes, as in inbred lines, and below 0 for an excess of heterozygotes. call "
            "centers its prior on each record's F on this value instead of estimating the center, and still "
            "estimates F for each record. An incorrect value can lower genotype accuracy (default: estimated "
            "from the table, or 0 when the table has too few samples or observations)"
        ),
    )
    panel.add_argument(
        "--bias", choices=("on", "off"), default="on",
        help=(
            "fit an allelic bias at target and all-site records with two alleles. With on, call estimates how "
            "much the bias varies among markers and fits each marker's bias when the table shows one. With off, "
            "call fits no allelic bias and learns the model faster. Haplotype records, and a table too small "
            "to learn from, are called without a bias with either choice (default: on)"
        ),
    )
    panel.add_argument(
        "--learning-markers", type=positive_int, default=DEFAULT_LEARNING_MARKERS, metavar="N",
        help=(
            "largest number of markers that call learns the model and the neighbors from. Learning time and "
            "memory rise with N. Fewer markers make learning faster and the learned values less stable. With "
            f"fewer than {MIN_GENOTYPES_TO_LEARN} observations of two reads or more at these markers, call uses "
            f"the default model and no neighbors (default: {DEFAULT_LEARNING_MARKERS:,})"
        ),
    )
    panel.add_argument(
        "--reference-tags", type=_file_path,
        help=(
            "reference-tag CSV of the panel (from design or infer-design). Its tags and "
            "VariantPositionInTagSequence column identify each marker's target. Without it, call uses the MADC's "
            "Ref and Alt rows, and a marker whose two tags differ in more than one place gets no target record"
        ),
    )
    panel.add_argument(
        "--genome-positions", type=_file_path,
        help=(
            "table with the columns CloneID, Chrom, Pos and Strand, tab- or comma-separated. Pos is the 1-based "
            "position of the marker's target on Chrom: the base of a substitution, or the base before an "
            "insertion or deletion in its leftmost place. Strand is + or - for the strand the marker's tags are "
            "on. With this table, call writes the VCFs in genome coordinates and reverse-complements the alleles "
            "of a marker on the - strand. A marker that is not in the table gets no record. Records are sorted "
            "by chromosome, in the order the table first names them, and then by position. Without the table, "
            "CHROM is the marker and POS is a position on its Ref tag"
        ),
    )
    panel.add_argument(
        "--max-indel-length", type=nonnegative_int, default=GAP_BAND_DEFAULT,
        help=(
            "widest insertion or deletion considered when a row is compared with the Ref tag. Use the value "
            f"given to generate (default: {GAP_BAND_DEFAULT})"
        ),
    )
    panel.add_argument(
        "--no-neighbors", action="store_true",
        help=(
            "use the table's allele frequencies for every sample. By default, in a table that mixes families, "
            "groups or a cline, call estimates a sample's allele frequencies from its most similar samples when "
            "that makes the sample's own reads more probable. With this option, samples still share the values "
            "learned from the table and each record's allele frequencies"
        ),
    )

    filters = calling.add_argument_group(
        "filters (a genotype that fails one is written as missing, and by default no sample with reads fails one)"
    )
    filters.add_argument(
        "--min-dp", type=nonnegative_int, default=DEFAULT_MIN_DEPTH,
        help=(
            "fewest reads a sample needs in a record. At one or two reads, the genotype is mostly the most "
            f"probable genotype under the sample's prior (default: {DEFAULT_MIN_DEPTH})"
        ),
    )
    filters.add_argument(
        "--min-gq", type=nonnegative_int, default=DEFAULT_MIN_GENOTYPE_QUALITY,
        help=(
            "lowest genotype quality, GQ. At low depth a GQ filter removes heterozygotes more often than "
            f"homozygotes (default: {DEFAULT_MIN_GENOTYPE_QUALITY})"
        ),
    )
    filters.add_argument(
        "--max-other-fraction", type=_fraction, default=None,
        help=(
            "largest share of a sample's reads that may be left out of the call (XD), for target and all "
            "records (default: no limit)"
        ),
    )
    filters.add_argument(
        "--max-outlier-probability", type=_fraction, default=None, metavar="P",
        help=(
            "largest outlier probability (OP), which is the probability that the sample's reads at the record "
            "fit no genotype (default: no limit, so every sample with reads gets its most probable genotype)"
        ),
    )

    performance = calling.add_argument_group("performance")
    performance.add_argument(
        "--jobs", type=positive_int, default=_default_jobs(),
        help="number of worker processes that call markers (default: up to 4)",
    )
    calling.set_defaults(func=run_call)
