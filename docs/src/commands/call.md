# madcats call

Call genotypes from a MADC and write one or more VCF files. This optional, **experimental**
command requires NumPy (`pip install 'madcats[call]'`). Options, defaults, and VCF field names
may change.

## Synopsis

```bash
madcats call --madc <FILE> --output-prefix <PREFIX> [--vcf {target,all,haplotype} ...] [OPTIONS]
```

## Description

By default, `call` uses the read counts at each marker's target variant to call diploid
genotypes. Use `--ploidy` for a polyploid panel or `--ploidy-file` if ploidy varies among samples.

The same MADC can be used to call the target variant, additional SNPs within the tag, or
complete microhaplotypes. For example, a `RefMatch` row contributes to the reference allele
at the target SNP. If its sequence differs from the Ref tag at another position, it contributes
to the alternate allele at that SNP and represents a distinct microhaplotype.

`call` accepts MADCs from [generate](generate.md), [filter-paralogs](filter-paralogs.md),
DArT (with or without the seven-row preamble), and HapApp (fixed allele IDs).

## Required Arguments

| Argument | Description |
|----------|-------------|
| `--madc <FILE>` | Input MADC, plain text or gzipped |
| `--output-prefix <PREFIX>` | Path and filename prefix for the [output files](#outputs) |

## Panel and Samples

| Option | Default | Description |
|--------|---------|-------------|
| `--vcf {target,all,haplotype}` | `target` | One or more [record types](#record-types), separated by spaces |
| `--ploidy <INT>` | `2` | Ploidy for all samples unless specified in `--ploidy-file` |
| `--ploidy-file <FILE>` | none | Tab- or comma-separated file with sample names and ploidy levels |
| `--samples <FILE>` | none | File with one sample name per line. `call` uses only these samples |
| `--exclude-samples <FILE>` | none | File with one sample name per line. `call` omits these samples (e.g., blanks or failed samples) |
| `--inbreeding <F>` | none | Expected inbreeding coefficient of the samples, from -1 to 1. Sets the center of the `F` prior instead of estimating it (see [Inbreeding Coefficient](#inbreeding-coefficient)) |
| `--bias {on,off}` | `on` | Fit an allelic bias at biallelic target and all-site records (see [Allelic Bias](#allelic-bias)) |
| `--learning-markers <INT>` | `1000` | Maximum number of markers used to estimate the model parameters and select neighbors |
| `--reference-tags <FILE>` | none | Panel reference-tag CSV from `design` or `infer-design` |
| `--genome-positions <FILE>` | none | Chromosome, target position, and strand for each marker (see [Coordinates](#coordinates)) |
| `--max-indel-length <INT>` | `10` | Maximum insertion or deletion length in bases when comparing a sequence with the Ref tag. Use the same value as in `generate` |
| `--no-neighbors` | off | Use the same allele frequencies for all samples at each locus (see [Neighbors](#neighbors)) |

Use the sample names in the MADC and enter ploidy as a positive integer (e.g., `4` for a
tetraploid). The header is optional. If included, the second column must be named `ploidy`
or `ploidy level` (case-insensitive).

```text
sample	ploidy
plant_01	4
plant_02	6
```

With `--ploidy 4 --ploidy-file ploidy.tsv`, `plant_02` is hexaploid and any samples missing
from the file are tetraploid. If you omit `--ploidy`, unlisted samples default to diploid.

Use `--samples` or `--exclude-samples` to call a subset of the samples in the MADC. The two
options cannot be combined. List one sample name per line, as written in the MADC. `call`
treats the other samples as absent from the table, so they do not contribute to the model
parameters, allele frequencies, or neighbors. Removing samples from a VCF after calling does
not have this effect. Samples keep the column order of the MADC. If listed names are not in
the MADC, `call` prints their number and the first name and continues with the rest.

## Record Types

| Record type | One record per | How reads are counted |
|-------------|----------------|-----------------------|
| `target` | Target variant | `Ref` and `RefMatch` counts are summed for `REF`, and `Alt` and `AltMatch` counts for `ALT`. Reads from `Other` rows are reported in `XD` |
| `all` | Target variant and each additional SNP | Target counts are identical to `target`. At other positions, reads are grouped by the nucleotide at that position |
| `haplotype` | Marker | Reads are summed across rows with identical tag sequences. The Ref tag is `REF`. Each distinct nonreference sequence with reads is a separate `ALT` allele |

`call` compares the Ref and Alt tags to identify the target SNP or indel. If the tags differ
at multiple positions, supply `--reference-tags` with `VariantPositionInTagSequence` to identify
the target SNP. Markers with an unresolved target are omitted from the target VCF.

`--vcf all` includes target indels. Additional indels within the tag are not reported as
separate variants. Reads that cannot be assigned to a base at an additional SNP contribute
to `XD` at that position. This can occur with variable-length sequences in a MADC without
a `Variants` column.

## Filters

| Option | Default | Description |
|--------|---------|-------------|
| `--min-dp <INT>` | `1` | Minimum read depth (`DP`) per sample at a locus |
| `--min-gq <INT>` | `0` | Minimum genotype quality (`GQ`) |
| `--max-other-fraction <FLOAT>` | no limit | Maximum fraction of reads excluded from a target or all-site call, `XD / (DP + XD)` |
| `--max-outlier-probability <FLOAT>` | no limit | Maximum posterior outlier probability (`OP`) |

By default, each sample with at least one usable read (`DP` ≥ 1) receives its most probable
genotype. A failed filter sets `GT` to missing (e.g., `./.` for a diploid or `./././.` for a
tetraploid). The other FORMAT values are retained.

At low depth, allele frequencies can have a strong influence on the genotype call. Increasing
`--min-dp` excludes calls with limited read support. A minimum `GQ` can disproportionately
exclude heterozygotes at low depth. A sample can also have both a high `GQ` and a high `OP`.
Use `--max-outlier-probability` to filter on `OP` directly.

## Other Options

| Option | Default | Description |
|--------|---------|-------------|
| `--qc-output <FILE>` | `PREFIX.qc.json` | Output path for the QC report |
| `--jobs <INT>` | up to 4 | Number of worker processes for genotype calling |

## Examples

```bash
# Call target variants in a tetraploid panel
madcats call --madc MADC.csv --output-prefix calls --ploidy 4

# Call without blanks and failed samples
madcats call --madc MADC.csv --output-prefix calls --exclude-samples excluded.txt

# Write all three VCFs using sample-specific ploidies and genome coordinates
madcats call --madc MADC.csv --output-prefix calls --ploidy-file ploidy.tsv \
  --vcf target all haplotype --genome-positions positions.tsv --jobs 8
```

## Genotype Calling

`call` models allele read counts with a Dirichlet-multinomial distribution. For two alleles,
this reduces to the beta-binomial read model used by updog (Gerard et al. 2018). The genotype
prior depends on allele frequencies and the inbreeding coefficient (`F`). At `F = 0`, genotype
frequencies follow Hardy-Weinberg proportions.

### Small Tables

`call` uses target read counts from up to 1,000 markers and 150 samples to estimate
overdispersion, the background rate, variation in allelic bias among markers, and the center
and standard deviation of `F`. Use `--learning-markers` to change the number of markers.
Model fitting takes longer with more markers. With fewer markers, it is faster and the
parameter estimates depend more on the markers selected. Reducing `--learning-markers` can
leave fewer than 300 qualifying sample-marker observations. In this case, `call` uses the
default model parameters and skips neighbor selection.

Each sample with at least two reads at a marker contributes one observation toward the
minimum required for model fitting. For example, three samples with at least two reads each
at 100 markers contribute 300 observations. A single read can provide information about
the allele present but provides little information about variation in allele counts.

With fewer than 300 qualifying observations or fewer than three contributing samples,
`call` uses the default model (overdispersion 50, background rate 0.002, no allelic bias,
and an `F` prior centered at 0 with a standard deviation of 0.2) and skips neighbor selection.
The `F` prior can also retain its default when the other parameters are estimated. Check
`##madcatsModel` or the QC report for the values used.

### Inbreeding Coefficient

By default, `call` estimates the center of the `F` prior from the MADC. Estimation requires
at least three contributing samples and 300 qualifying observations (see
[Small Tables](#small-tables)). Otherwise, the prior is centered at 0.

Estimates of `F` can be biased downward in small panels, particularly those with fewer than
10 samples. If the expected inbreeding coefficient is known, use `--inbreeding` to specify
the center of the prior. `call` still estimates `F` at each locus, using a prior with a
standard deviation of 0.2. `--inbreeding` has no minimum sample size. `--inbreeding 1` is
allowed, although the estimate of `F` at each locus does not exceed 0.98.

`F` describes deviations from Hardy-Weinberg genotype frequencies within the analyzed
samples. Negative values indicate excess heterozygosity, which can occur in biparental
families. The appropriate value depends on the population structure and inheritance pattern
and may differ from pedigree-based expectations.

We recommend retaining the default when sufficient samples are available. Specifying an
incorrect value can reduce genotype accuracy. For samples that use [neighbors](#neighbors),
`call` refits `F` without the prior, so `--inbreeding` affects only the first fit.

### Allelic Bias

By default, `call` estimates how much allelic bias varies among markers. If the table shows
allelic bias, `call` fits a bias for each biallelic target and all-site record and reports
it as `BIAS`. With `--bias off`, `call` does not fit an allelic bias and does not report
`BIAS`. Model fitting is faster without it. Haplotype records are called without an allelic
bias with either setting.

We recommend the default. In simulations without allelic bias, both settings gave the same
genotypes. In simulations with allelic bias, genotype accuracy was lower with `--bias off`.

### Neighbors

In panels with multiple families or populations, allele frequencies may differ among groups.
`call` ranks samples by genetic similarity across markers and uses a separate set of markers
to evaluate how well their allele frequencies predict each sample's read counts. The number
of neighbors selected for each sample can be 0, 5, 10, 20, 40, or 80. A value of 0 uses
panel-wide allele frequencies.

When samples use neighbors, `call` refits `F` after adjusting allele frequencies, without the
panel-wide prior on `F`. For replicate concordance or parentage checks, consider increasing
`--min-dp` and using `--no-neighbors`. Samples still share the fitted model and allele
frequencies at each locus.

## Outputs

| File | Contents |
|------|----------|
| `PREFIX.targets.vcf` | Target variants (default) |
| `PREFIX.all.vcf` | Target variants and additional SNPs within each tag |
| `PREFIX.haplotypes.vcf` | Full tag sequences as microhaplotype alleles |
| `PREFIX.haplotypes.alleles.csv` | [Haplotype allele table](#haplotype-allele-table) linking VCF alleles to MADC rows |
| `PREFIX.qc.json` | [QC report](#qc-json) for the run |

Each requested VCF is an uncompressed VCF 4.3 file.

### VCF Header

| Header line | Contents |
|-------------|----------|
| `##source` | MADCATS command and version |
| `##madcatsVcfType` | `target`, `all`, or `haplotype` |
| `##madcatsCoordinates` | Marker-local or genome [coordinates](#coordinates) |
| `##madcatsModel` | Model parameters, use of default values, and number of samples with neighbors |
| `##madcatsFilters` | Genotype filter thresholds |
| `##contig` | Marker ID and Ref tag length, or chromosome name with `--genome-positions` |

### Record Columns

| Column | Contents |
|--------|----------|
| `CHROM`, `POS` | `CloneID` and 1-based position in the Ref tag, or chromosome and genomic position |
| `ID` | `CloneID` for targets and haplotypes. Additional SNPs include the position in the Ref tag (e.g., `CloneID_20`) |
| `REF`, `ALT` | Reference and alternate alleles in VCF order |
| `QUAL`, `FILTER` | Both are `.`. Genotype filters apply to individual samples |
| `INFO` | Summary statistics for the record |
| `FORMAT` | Field names for the sample columns |

In the tables below, `Number` indicates the number of values per field. `A` denotes one per
alternate allele, `R` one per allele including the reference, and `G` one per possible genotype.

### INFO Fields

| Field | Number | Type | Description |
|-------|--------|------|-------------|
| `TARGET` | 0 | Flag | Identifies the target variant in target and all-site VCFs |
| `NS` | 1 | Integer | Number of samples with a nonmissing genotype |
| `AC` | A | Integer | Count of each alternate allele in called genotypes |
| `AN` | 1 | Integer | Total number of allele copies in called genotypes |
| `AD` | R | Integer | Read depth per allele across samples, `REF` first |
| `DP` | 1 | Integer | Total read depth across samples, summed over `AD` |
| `NOUT` | 1 | Integer | Number of samples with `OP` > 0.5, including filtered samples |
| `AF` | A | Float | Estimated alternate allele frequency, calculated as the sum of dosages divided by the sum of sample ploidies for samples with `DP` > 0 |
| `PMC` | 1 | Float | Estimated proportion of miscalled genotypes, calculated as 1 minus the mean `MPP` for samples with `DP` > 0 |
| `F` | 1 | Float | Estimated inbreeding coefficient at the locus. Positive values indicate excess homozygosity and negative values indicate excess heterozygosity |
| `BIAS` | 1 | Float | Allelic bias on the updog scale. Values below 1 favor `REF` and values above 1 favor `ALT` |
| `EP` | 1 | Integer | Effective ploidy with the strongest support from the read counts |
| `EPQ` | 1 | Integer | Phred-scaled support for `EP` relative to the next best candidate |

Genotype filters affect `NS`, `AC`, and `AN`. Filtered samples with usable reads still
contribute to `AD`, `DP`, `NOUT`, `AF`, and `PMC`.

For example, a diploid and a tetraploid with alternate allele dosages of 0.8 and 1.6 have
an estimated `AF` of (0.8 + 1.6) / (2 + 4) = 0.40. If both samples have one alternate copy
in `GT`, `AC` is 2 and `AN` is 6. Filtering the diploid changes `AC` to 1 and `AN` to 4.
The dosage-based `AF` remains 0.40.

`AF` uses unrounded dosages and includes probable outliers. At low depth, the genotype prior
can result in a nonzero `AF` even when no reads support the alternate allele. Check `INFO/AD`
for direct read support.

Some fields depend on the record type and available data.

- A single-allele haplotype record contains only `NS`, `AN`, `AD`, and `DP`.
- Records without usable reads have no model estimates. `F` is also omitted if all samples
  with usable reads are haploid.
- Only biallelic records in the target and all-site VCFs are eligible for `BIAS`, `EP`, and
  `EPQ`. `BIAS` is reported when the model includes allelic bias.
- `EP` and `EPQ` require at least two candidate ploidies. For example, a tetraploid panel
  is evaluated at 2 and 4, and a hexaploid panel at 2 and 6. In a mixed panel, candidate
  ploidies are scaled proportionally and must give every sample an even ploidy of at least 2.
  `EP` refers to the highest ploidy group. It does not change the ploidy used for `GT`.

### FORMAT Fields

| Field | Number | Type | Description |
|-------|--------|------|-------------|
| `GT` | 1 | String | Most probable unphased genotype at the specified ploidy |
| `AD` | R | Integer | Read depth per allele, `REF` first |
| `DP` | 1 | Integer | Sample read depth used for the call, summed over `AD` |
| `XD` | 1 | Integer | Excluded reads at the target or an additional SNP (see [Record Types](#record-types)) |
| `GQ` | 1 | Integer | Phred-scaled probability of a genotype error, capped at 99 |
| `MPP` | 1 | Float | Maximum posterior genotype probability |
| `OP` | 1 | Float | Posterior probability that the sample is an outlier at this locus |
| `DS` | A | Float | Posterior mean dosage of each alternate allele |
| `GP` | G | Float | Posterior genotype probabilities in order of increasing alternate allele dosage |
| `PL` | G | Integer | Phred-scaled genotype likelihoods relative to the most likely genotype, in the same order as `GP` |

`GP` and `PL` are available for biallelic records in the target and all-site VCFs.
Haplotype records omit `XD`, `GP`, and `PL`, even when only two haplotypes are present.

`GQ`, `MPP`, `DS`, and `GP` are conditional on the sample being a non-outlier. `OP` is
reported separately. If `DP` is 0, `GT` is missing and all allele depths are 0. `XD` can
still be positive if all reads were excluded.

For example, a tetraploid sample with 23 reference and 13 alternate reads has the following
values at a target SNP.

```text
GT:AD:DP:XD:GQ:MPP:OP:DS:GP:PL
0/0/0/1:23,13:36:0:3:0.5394:0.001:1.461:0,0.5394,0.4598,0.0008,0:62,0,1,26,121
```

The posterior probabilities of one and two alternate copies are 0.5394 and 0.4598,
respectively. The genotype call is simplex (`0/0/0/1`), but the expected dosage (`DS`)
is 1.461 copies. With `--min-gq 10`, `GT` becomes `./././.` and `DS` remains 1.461.

## Coordinates

By default, `CHROM` is the `CloneID` and `POS` is the 1-based position in the Ref tag.
A haplotype record starts at position 1 and spans the entire tag.

To report genomic coordinates, provide a tab- or comma-separated file with `--genome-positions`.

```text
CloneID	Chrom	Pos	Strand
Chr01_000123456	Chr01	123456	+
Chr02_000987654	Chr02	987654	-
```

`Pos` is the 1-based position of the **target variant**, even for haplotype output. For an
indel, use the position of the base immediately preceding the left-aligned event. `Strand`
indicates the orientation of the tag relative to the genome.

`call` reverse-complements alleles for markers on the minus strand and calculates the genomic
position of each additional SNP or the start of the full tag. Records are sorted by chromosome
in the order listed in the file, then by position. Additional SNP IDs retain the tag position.

`call` does not compare `REF` with a reference genome. Markers missing from the positions
file or without an identifiable target are omitted from all genome-coordinate VCFs.
Check the QC report for skipped markers.

## Haplotype Allele Table

`PREFIX.haplotypes.alleles.csv` links VCF allele indices to the original MADC rows.

| Column | Description |
|--------|-------------|
| `CloneID` | Marker ID |
| `AlleleIndex` | Allele index in `GT` (0 for the Ref tag) |
| `AlleleIDs` | MADC allele IDs for this sequence, separated by `;` |
| `AlleleSequence` | Full tag sequence in the original MADC orientation |
| `TotalReads` | Total read count for the sequence across samples |

Alternate alleles follow the order in which their sequences first appear in the MADC.
For a minus-strand marker with genomic coordinates, `AlleleSequence` is the reverse complement
of the corresponding VCF allele.

## QC JSON

| Section | Contents |
|---------|----------|
| `parameters`, `inputs`, `outputs` | Command options and file paths |
| `model`, `learned` | Model description, estimated parameters, marker counts, and use of defaults |
| `samples` | Number of samples called, number in the MADC, counts by ploidy, and the number of listed names not found in the MADC |
| `markers` | Marker counts and rows that could not be interpreted |
| `vcfs` | Record and genotype counts by VCF, reasons for missing calls, probable outliers, and read counts used and excluded |
| `count_overflow` | Negative read counts in the input MADC |

A negative count in any allele row causes `call` to exclude all reads for that sample at
that marker and issue a warning. See the
[FAQ](../reference/faq.md#my-vendor-madc-has-negative-read-counts).

## Reading the VCFs in Other Tools

- `vcf-validator` (VCFtools 0.1.17) and `bcftools +fill-tags` (1.22) can undercount
  allele copies in polyploid genotypes. For example, `0/0/1/1` contributes 2 to `AC` and
  4 to `AN` in the VCF from `call`. VCFtools counts 0 and 2 for this genotype, and
  `fill-tags` counts 1 and 2. Check these fields before replacing them with recalculated
  values.
- In vcfR, use `extract.gt(vcf, element = "GT", convertNA = FALSE)` to retain the ploidy
  of missing genotypes (e.g., `./././.`). The default converts them to `NA`.

## Limitations

- `call` applies one ploidy per sample to all markers and does not verify it. To estimate
  sample ploidy or detect aneuploid chromosomes before calling, use a tool such as
  [Qploidy2](https://github.com/Breeding-Insight/Qploidy2), which combines standardized allele
  ratios and read depth along the genome. An odd ploidy (e.g., `5`) can be supplied in
  `--ploidy-file`. Chromosome-specific ploidy is not supported, and `EP` is a marker-level
  statistic that does not identify aneuploid samples.
- Allele dropout can lead to incorrect dosages or apparent homozygosity.
- At low depth, related samples can share genotype errors. See [Neighbors](#neighbors).
- In small polyploid panels, `MPP` can overestimate genotype accuracy. High read depth
  alone does not guarantee a reliable call. If a marker has unusually high depth and excess
  heterozygosity, check for co-amplification of paralogous loci.
- `call` skips haplotype records containing ambiguity codes other than `N` and reports
  the number skipped in the QC report.
- Genotype calling takes longer as ploidy and the number of distinct haplotypes per marker
  increase.

## Validation

We evaluated `call` on diploid, tetraploid, and hexaploid DArTag panels. For other platforms,
octoploids, or allopolyploid panels, check the results against known genotypes or expected
segregation in families where possible.

In the thinning experiments, we used the full-depth calls as the reference. The
[development record](https://github.com/Breeding-Insight/MADCATS/blob/main/docs/DEVELOPMENT.md)
describes these comparisons, simulations with known genotypes, and benchmarks against updog
and polyRAD.

## See Also

- [madcats generate](generate.md)
- [madcats filter-paralogs](filter-paralogs.md)
- [Output Formats](../reference/output-formats.md)
