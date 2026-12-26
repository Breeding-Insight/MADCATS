# FAQ

## General

### Do I need a vendor MADC to run MADCATS?

No. Generation uses only the FASTQs plus the assay design. You can use a vendor MADC afterward
with `madcats validate`, or to bootstrap a panel when the design files are private
(`scripts/madc_to_reference_tags.py`).

### Does MADCATS reproduce the vendor's MADC exactly?

No, and it does not try to. MADCATS is an independent implementation. Canonical-row counts agree
closely (count r = 0.9997 on sweetpotato). The novel-row lists differ, because many vendor rows
have too little support in the project's own reads to pass any within-project evidence route.
See [Validation & Accuracy](validation.md).

### What dependencies does it need?

None beyond Python 3.9+, and the standalone binaries require no Python installation at all. Only
the two optional, experimental commands require more. [`filter-paralogs`](../commands/filter-paralogs.md)
requires `mappy`, installed via `pip install 'madcats[genome]'`, and
[`call`](../commands/call.md) requires NumPy, installed via `pip install 'madcats[call]'`.

### My vendor MADC has negative read counts

Some vendor MADCs store counts in a signed 8-bit field. Counts of 128–255 appear as the count minus
256 (so −128 to −1), and counts of 256 or more wrap silently to small positive numbers. The lettuce
3K delivery has 90,913 negative cells across 1,108 markers, and its largest count is 127.
Adding 256 to the negatives recovers the 128–255 band, but nothing tells the wrapped larger counts
from real small ones. `validate` and `filter-paralogs` warn and record this in their reports
but use the counts as stored. Regenerate the table from the FASTQs with `madcats generate`, or ask
the vendor for a corrected file.

## Running

### My run stopped saying reads carry a constant prefix. What do I do?

You have a raw DArT delivery, in which an inline barcode and the common sequence `GATGGATCCAGTGC`
precede every amplicon. Re-run with `--leading-anchor auto`, or pass the sequence the message names.

### Should I trim adapters first?

No. MADCATS locates reads from the middle out, windows stay inside the amplicon, and `merge-pairs` drops
adapter read-through as part of merging. Trimming changed concordance by 0.05 points on the capture
benchmark while costing 2 points of extraction.

### Can I split a large cohort into batches?

Batch `normalize-reads` freely, but run one `generate` over every sample. The reproducibility
route counts supporting samples within the run, so splitting a cohort into batches finds fewer new
alleles. Use `--cache-dir` to make re-runs cheap.

### How many workers should I use?

`--jobs` sets the number of samples processed in parallel (up to 4 by default). Because each worker
handles one sample at a time, memory usage scales with `--jobs`. The finalization (denoising) stage
also runs in parallel across workers.

### Re-running is slow. Can I reuse earlier work?

Pass `--cache-dir`. MADCATS caches per-sample assignment results and keys them by the
read-assignment settings, so a change to evidence, denoising or output options regenerates from
cache in a fraction of the time. A change to the panel, tag length, identity, anchor, primer
mismatches, gapped alignment, partial-read length or tile families starts new caches.

## Panels

### Which panel route should I use?

Use the design files if you have them. Otherwise, build the panel from a vendor MADC, and use
primer-free inference only when neither is available. See
[Choosing a Workflow](../getting-started/workflows.md).

### Why do some canonical rows have zero counts?

Two common reasons are that the locus differs from the design in your germplasm, or that the
vendor's curated tag contains an IUPAC ambiguity code. Rows and counts use exact sequence equality,
so an ambiguity-coded canonical never matches a concrete read, and the reads appear in
RefMatch/AltMatch rows instead.

### What is `--reuse-tags` for, and when do I need it?

For `normalize-reads` panels only. `normalize-reads` learns window placement from coverage, so
placement can shift between runs and make identical biology look like new haplotypes. Pass the first
run's window CSV to every later run of the same panel.

## Discovery

### My high-depth project has thousands of novel rows. Are they real?

Probably not all. Evidence thresholds are absolute read counts, and at several hundred reads per
sample per marker even sequencing errors can pass them. Add `--min-supporting-freq 0.10`.

### How do I get only SNP microhaplotypes?

Filter on the `MarkerType` column and drop `indel`, `both` and `unresolved` rows. Designed indel
markers stay intact.

### How do I get the exact vendor header?

`--annotations off` restores the vendor column names and writes no variants sidecar.

## Output

### HapApp won't read my MADC.

Generate with `--dart-preamble`. HapApp expects the vendor's starred preamble rows above the header.

### Where did a sample's reads go?

`OUTPUT.qc.json` accounts for every read per sample. It counts the reads assigned, ambiguous,
without the leading anchor, too short, moved by denoising, dropped with low-evidence sequences,
and in emitted rows.
