<p align="center">
  <img src="https://raw.githubusercontent.com/wwood/weebill/main/weebill.png" alt="weebill logo" width="50%" />
</p>

**Weebill** is a fast species-level metagenomic profiler based on
[sylph](https://github.com/bluenote-1577/sylph). Give it sequencing reads and a database
of reference genomes to estimate species abundances and average nucleotide identity (ANI).
It can also estimate ANI between sequence sets using the `query` command.

Weebill extends sylph with smaller sample sketches, expandable databases, faster screening
of small genomes, and experimental methods for resolving closely related genomes. It is
under active development. See the [sylph documentation](https://sylph-docs.github.io/)
for the underlying profiling method.

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Understanding the results](#understanding-the-results)
- [Sketch and database formats](#sketch-and-database-formats)
- [Usage examples](#usage-examples)
  - [Pre-sketching samples](#pre-sketching-samples)
  - [Adding genomes to a `.syl2db`](#adding-genomes-to-a-syl2db)
  - [Assembled transcriptomes as database entries](#assembled-transcriptomes-as-database-entries)
  - [Sharding a `.syl2db` for container images](#sharding-a-syl2db-for-container-images)
  - [Pooling samples with `profile --merge`](#pooling-samples-with-profile---merge)
  - [Reference-delta samples with `profile --reference`](#reference-delta-samples-with-profile---reference)
  - [Profiling closely related genomes](#profiling-closely-related-genomes)
- [Changes in the weebill fork](#changes-in-the-weebill-fork)
- [Minor changes since the fork](#minor-changes-since-the-fork)
- [Development](#development)
- [Citation](#citation)

## Installation

Prebuilt static Linux binaries (x86_64) are attached to each release. Download one from the
[**releases page**](https://github.com/wwood/weebill/releases), then place the `weebill`
binary somewhere on your `PATH` (e.g. `~/.cargo/bin` or `~/.local/bin`) and make it executable:

```sh
chmod +x weebill
```

Alternatively, build from source with the [Rust toolchain](https://www.rust-lang.org/tools/install)
(`cargo`). Install the published `weebill` crate from crates.io:

```sh
cargo install weebill
```

This builds and installs `weebill` into `~/.cargo/bin` (make sure it is on your `PATH`). To build
from a local clone instead:

```sh
git clone https://github.com/wwood/weebill
cd weebill
cargo install --path .
```

## Quick start

### From reads to a profile (two-stage)

Weebill uses **sketches**, compact representations of sequence k-mers, to compare reads
with reference genomes. The recommended workflow is to prepare a two-stage database once
and profile each sample against it. A two-stage database lets Weebill screen all genomes
using a sparse sketch, then load the detailed sketches of candidate genomes. This reduces
memory use and speeds up profiling.

**1. Prepare a reference database** (once per set of reference genomes).

Build a database directly from genome FASTA files:

```sh
weebill db-convert -g genomes/*.fa -o gtdb
```

Alternatively, download a standard `.syldb` database from the
[sylph pre-built databases page](https://sylph-docs.github.io/pre%E2%80%90built-databases/)
(e.g. GTDB), and convert it:

```sh
weebill db-convert gtdb.syldb -o gtdb
```

Both commands produce `gtdb.syl2db`. If you already have a `.syl2db` from Weebill or
sylph, you can use it directly.

**2. Profile your reads** (once per sample or batch of samples).

Choose the command that matches your input:

```sh
# Single-end reads (two separate samples)
weebill profile gtdb.syl2db -r sampleA.fastq.gz -r sampleB.fastq.gz -t 8 > profile.tsv

# Paired-end reads (one sample)
weebill profile gtdb.syl2db -1 sampleA_1.fq.gz -2 sampleA_2.fq.gz -t 8 > profile.tsv

# Interleaved paired-end reads (one sample)
weebill profile gtdb.syl2db --interleaved sampleA.fq.gz -t 8 > profile.tsv
```

Each command sketches the reads in memory and writes a tab-separated profile to
`profile.tsv`. Use `-t` (or `--threads`) to set the number of threads, and
`-o profile.tsv` as an alternative to shell redirection.

Input and database options:

- Each single-end file or pair of files is a separate sample. Multiple `-1` and `-2` files
  are paired in order. Use `--merge` to [pool inputs](#pooling-samples-with-profile---merge).
- FASTQ files can also be passed positionally. For FASTA reads, use `-r` explicitly,
  because positional FASTA inputs are treated as reference genomes.
- A `.syl2db` automatically enables two-stage profiling. Explicitly passing `--two-stage`
  is optional.
- Use `-u` to estimate true coverage and account for unknown sequence in the sample.

### Sketch parameters

Sample and database sketches must use the same k-mer length (`-k`, default 31).
The sample's subsampling rate (`-c`, default 200) must be less than or equal to the
database's dense `-c`. Smaller values of `-c` retain more k-mers.

Raw reads given to `profile` or `query` are sketched at the database's `-c` when the
requested `-c` is larger, with a warning. For example, raw reads profiled against a
`-c 100` database are sketched at `-c 100`, even with the default `-c 200`. A
pre-sketched sample that is sparser than the database cannot be re-sketched, so it is
an error and the command exits with a non-zero status.

```sh
weebill inspect gtdb.syl2db
```

This reports the database's `c` and `k` values, among other metadata. Pre-sketched
samples carry their own `c` and `k`; profiling options cannot change them.

For a full list of options, run `weebill --help` or `weebill profile --help`.

## Understanding the results

The output of `profile` is a TSV with one row per reported reference genome per sample.
Some of the main columns are:

| Column | Meaning |
| --- | --- |
| `Sample_file` | Input sample name. |
| `Genome_file` | Matching reference genome. |
| `Taxonomic_abundance` | Estimated relative abundance (%) among detected organisms, based on coverage. |
| `Sequence_abundance` | Estimated percentage of detected sequence attributable to the organism, accounting for genome size. With `-u`, this is scaled to include estimated unknown sequence. |
| `Adjusted_ANI` | Estimated ANI (%) after correcting for incomplete coverage. |
| `Eff_cov` | Estimated effective k-mer coverage. With `-u`, this becomes `True_cov`. |
| `Shared_only_with` | Other candidate genomes sharing all observed k-mers of this genome when no unique k-mers were found. `NA` otherwise. |

The default minimum adjusted ANI for profiling is 95%. The `query` command instead
reports containment-based ANI estimates against individual references, with a default
minimum of 90%. For example, `weebill query gtdb.syldb -r sampleA.fastq.gz` queries reads
against the standard database.

## Sketch and database formats

| Format | Contents and typical use |
| --- | --- |
| `.syldb`, `.syldbc` | Standard genome database sketch (legacy or compressed). Use for `query`, `profile`, or conversion to a two-stage database. |
| `.syl2db` | Seekable two-stage database for routine profiling. |
| `.syl3db` | Two-stage database with repeat tracking, required for `profile --reassign em`. |
| `.sylsp`, `.sylspc` | Sample sketch (legacy or compressed). Use the compressed format for reusable sketches and pooling. |
| `.sylspr` | Losslessly reference-compressed sample sketch. Requires its original `.sylref` for decoding. |
| `.sylref` | Shared reference for compressing and decoding `.sylspr` samples. |

Weebill can read sylph's `.syl2db` files, including hosted databases, without conversion.
Sylph 1.0 cannot read Weebill's checksummed `.syl2db` files or its `.syl3db` format.
The command `weebill inspect` verifies a Weebill database's checksum and reports
`checksum: absent` for a sylph-built database. `db-convert` is also available under
sylph's command name, `convert-db-two-screen`.

Some older Weebill compressed and two-stage formats require regeneration to work with
current versions. See the [changelog](CHANGELOG.md) for format version changes.

## Usage examples

### Pre-sketching samples

Sketching reads is the slowest part of the run above, and profiling raw reads repeats it every time.
If a sample will be profiled more than once — against several databases, in re-runs, or with `query`
as well as `profile` — sketch it to disk once instead, and pass the sketches to `profile` in place of
the reads:

```sh
# Sketch metagenome reads into compressed sample sketches (-> sketches/*.sylspc)
#   single-end (one .sylspc per input file):
weebill sketch -r sampleA.fastq.gz -r sampleB.fastq.gz --compressed-database sketches/
#   paired-end:
weebill sketch -1 sampleA_1.fq.gz -2 sampleA_2.fq.gz --compressed-database sketches/

# Profile the sketches (raw reads and sketches can be mixed in one run)
weebill profile --two-stage gtdb.syl2db sketches/*.sylspc > profile.tsv
```

Compressed sample sketches are smaller on disk than the legacy `.sylsp` format and are read
transparently by `profile`, `query`, and `inspect`. A pre-sketched sample carries its own `-c`, so
`profile`'s `-c` does not apply to it; it must still be no sparser than the database (sketch with
`-c 200` or smaller for a `-c 200` database). Use `query` with the standard database
(`gtdb.syldb`) to estimate containment ANI.

### Adding genomes to a `.syl2db`

`db-add` grows an existing two-stage database in place rather than re-running `db-convert` on
the whole (possibly hundreds of thousands of genomes) source database. New genomes come from
pre-sketched `.syldb` files and/or raw FASTAs, which are sketched at the existing database's own
`-c`/`-k`:

```sh
# from a pre-sketched database (must match the existing -c/-k)
weebill sketch -g new_genomes/*.fa -c 200 -o new_genomes
weebill db-add -D gtdb.syl2db new_genomes.syldb

# or straight from fastas, sketched here to match gtdb.syl2db
weebill db-add -D gtdb.syl2db -g new_genomes/*.fa

# write to a new file instead of updating gtdb.syl2db in place
weebill db-add -D gtdb.syl2db -g new_genomes/*.fa -o gtdb_plus
```

The result is equivalent to converting all the genomes at once. For a repeat-tracking
`.syl3db`, supply new genomes as FASTA so repeat information can be retained. Genomes are keyed by
file name, so re-adding one is an error (`--skip-existing` ignores those already present), and
in-place updates go through a temp file and a rename so an interrupted run leaves the original
database intact.

### Assembled transcriptomes as database entries

An assembled transcriptome (e.g. from Trinity) usually holds several splice variants, alleles or
fragments of each locus, so much of its sequence appears more than once. Sketched as a genome
(`-g`), every k-mer seen more than once counts as a repeat: it is left out of the counted k-mers
and, in a `.syl3db`, masked out of other genomes' `--reassign em` coverage fits. For a
transcriptome, that drops most of the shared exons. Give transcriptomes with `--transcriptomes`
(or a list file with `--tl`, available on `sketch` and `db-convert`) to `sketch`, `db-convert`
or `db-add`. Each file is then one database entry in which every k-mer is treated as
single-copy. A k-mer seen in several
transcripts is kept once, and no repeats are recorded. The entry's size is its total length
scaled by its ratio of distinct to total sampled k-mers, an estimate of its non-redundant
sequence. Genomes and transcriptomes can be mixed in one database:

```sh
weebill db-convert -g genomes/*.fna.gz --transcriptomes transcriptomes/*.fa -o db   # -> db.syl2db
weebill db-add -D db.syl2db --transcriptomes more_transcriptomes/*.fa
```

Coverage and ANI still assume the database entry is covered evenly. That holds for DNA reads from
the organism, which cover its exons evenly. It does not hold for metatranscriptome reads, whose
coverage follows expression, so `Eff_cov`, the ANI correction and abundances are unreliable there.
Repeats within a single transcript are also treated as single-copy. The choice is made when the
FASTA is sketched; sketching the same file again from FASTA later (`profile`/`query` given FASTA
with `-g`, or a `.syldb` densified from its FASTA) treats it as a genome.

### Sharding a `.syl2db` for container images

A large two-stage database is a single big file, which is awkward to ship in a container image
whose registry limits layer sizes. `db-convert --sharded SIZE` splits an existing `.syl2db` (or
`.syl3db`) into a directory of files, none larger than `SIZE` (binary units: `5G` = 5 × 1024³
bytes), each of which can go in a layer of its own:

```sh
weebill db-convert --sharded 5G gtdb.syl2db -o gtdb_sharded
weebill profile gtdb_sharded/ sampleA.sylsp > profile.tsv   # same profile as gtdb.syl2db
```

The directory holds a `CONTENTS.json` (format, and every file's size and checksum), a `main.bin`
(the stage-1 screen index and genome metadata), and the genomes' dense blocks copied verbatim into
`dense.NNNN.bin` shards. Small genomes, which `profile` reads back whenever the database is opened
(`--screen-small-genomes`), are kept together in their own `small_genomes.NNNN.bin` shard(s) so
they come back in a few sequential reads. Pass the directory wherever the database file went
(`profile`, `inspect`, which verifies every file's checksum, and `db-add -o`). A block cannot be
split, so if any genome's dense block or `main.bin` alone is larger than `SIZE`, `db-convert`
exits with an error before writing anything. To grow a sharded database, `db-add -o` it to a
single file and re-shard that.

### Pooling samples with `profile --merge`

`--merge` combines several read inputs — any mix of pre-sketched samples and raw reads — into a
single sample (summing per-genome k-mer counts) and profiles that one pooled sample instead of
each input separately. Handy for co-assemblies or for pooling multiple sequencing runs of the
same biological sample.

```sh
weebill profile --two-stage gtdb.syl2db --merge -S patient1_pooled \
    sketches/run1.sylspc sketches/run2.sylspc sketches/run3.sylspc \
    -o patient1_pooled.profile.tsv
```

`-S` names the merged sample in the `Sample_file` column (default: `merged`). The same
`--merge`/`-S` flags exist on `weebill sketch` if you want to write the pooled sketch to disk
rather than profile it immediately, and on the standalone `weebill merge` sub-command.

### Reference-delta samples with `profile --reference`

Reference-delta compression stores each sample as only the reference hashes it contains plus any
novel hashes, producing very small `.sylspr` files (see
[Changes in the weebill fork](#changes-in-the-weebill-fork)). Build the reference once, compress
your samples against it, then profile the `.sylspr` samples by passing the same reference so they
can be decoded.

```sh
# 1. Build a reference database once from the genome database sketch (-> gtdb.sylref)
weebill ref-build gtdb.syldb -o gtdb

# 2. Sketch reads straight to reference-delta samples (-> sketches_ref/*.sylspr)
weebill sketch -r sampleA.fastq.gz --reference gtdb.sylref -d sketches_ref/
#    (or compress the sample sketches made above: weebill ref-compress -r gtdb.sylref sketches/*.sylspc -d sketches_ref/)

# 3. Profile the .sylspr samples — --reference is REQUIRED to decode them
weebill profile gtdb.syldb sketches_ref/*.sylspr --reference gtdb.sylref > profile.tsv
```

`--reference` writes `.sylspr` directly and so cannot be combined with `--compressed-database`;
give the output directory with `-d`. The profile produced is identical to profiling the
uncompressed samples — reference-delta compression is lossless.

When profiling many `.sylspr` samples in one run, the reference genomes they were compressed
against are kept for later samples, up to `--reference-cache-gb` (default 2 GB), and then
dropped.

### Profiling closely related genomes

By default, Weebill uses sylph's winner-take-all method to assign each shared k-mer
to the candidate genome with the highest ANI (ties go to the genome with more k-mers found
in the sample, then to the first genome name). If closely related organisms occur in
the same sample, this can inflate the estimated coverage of one and underestimate the
other.

An experimental alternative, `--reassign em`, uses expectation-maximisation (EM) to
estimate coverage and split shared k-mer counts among candidate genomes. It requires
a repeat-tracking `.syl3db` built from the original FASTA files.

```sh
weebill db-convert -g genomes/*.fna.gz -o db.syl3db
weebill profile db.syl3db -r sampleA.fastq.gz --reassign em > profile_em.tsv
```

Keep the default winner-take-all method for general-purpose profiling. EM can improve
estimates for co-occurring relatives, but it can also perform worse in some cases.

With EM, `--detect-missing-relatives` adds an experimental test for a co-occurring
relative absent from the database. It fits two coverage rates to the genome's k-mers
that no other reported genome carries and adds `Missing_relative` and supporting
mixture statistics to the output. When flagged, the low rate estimates the reported
genome's own coverage and the difference between the rates estimates the relative's
coverage. The test has been evaluated on simulated reads, with limitations for very
low coverage, very closely related strains, and heterozygous or repeat-rich eukaryotes.
See [benchmark details](CHANGELOG.md#unreleased).

## Changes in the weebill fork

Weebill aims to maintain compatibility with sylph's command-line interface and sketch
formats where possible. Several improvements from Weebill were incorporated into
sylph v1.0.0, including two-stage databases, multi-threaded read sketching, and seeded,
deterministic read deduplication. The following features distinguish Weebill from
sylph v1.0.0. Features added after the latest release are listed under
[Unreleased in the changelog](CHANGELOG.md#unreleased).

- **Growable two-stage databases** — `weebill db-add` adds genomes to an existing `.syl2db`
  without rebuilding it (sylph has no equivalent; growing a database there means re-running
  `convert-db-two-screen` on the whole source `.syldb`). Each genome's dense block is independently
  coded, so the existing blocks are copied through byte for byte and the new ones appended; only the
  small stage-1 screen index is rebuilt (its pooled MPHF cannot absorb new keys). The result is
  identical to converting all the genomes at once. See [Adding genomes to a `.syl2db`](#adding-genomes-to-a-syl2db).
- **Small genomes screened at profile time** — at the default stage-1 subsampling rate
  (`--screen-c 3000`), viruses, plasmids and short contigs may have very few sampled
  k-mers. Weebill keeps the stage-1 index at the nominal rate and loads additional k-mers
  for these genomes when the database is opened (`--screen-small-genomes 50` by default).
  In a benchmark of 2,000 GTDB genomes and 100,000 viral operational taxonomic units
  (vOTUs), this had full recall, a 3× smaller index and an 8–11× faster stage-1 screen
  than storing the per-genome floor in the index, at a cost of about 10 ms per sample.
  The older approach is available with `db-convert --small-genome-screen loosen`
  (`--min-sparse-kmers` controls its floor). Use `profile --screen-small-genomes 0`
  to disable the reader-side screen. Databases already built with the floor, including
  sylph databases, profile as before. See [version 0.4.0](CHANGELOG.md#version-040)
  for implementation details.
- **Coverage-aware k-mer reassignment (opt-in)** — EM estimates each candidate genome's
  coverage and k-mer presence rate, then splits shared k-mer counts among the candidates.
  The associated `.syl3db` format tracks repeats so that they can be excluded from
  coverage estimation. See [Profiling closely related genomes](#profiling-closely-related-genomes).
- **Ambiguous genomes flagged** — `profile` output (either `--reassign` mode) has a
  `Shared_only_with` column after `Contig_name`, naming any candidate that carries every k-mer of
  the genome found in the sample when none of the genome's own k-mers were found, so the two cannot
  be told apart. Otherwise `NA`. This makes the profile one column wider than sylph's.
- **Compressed sketches** — `weebill sketch --compressed-output`/`--compressed-database` write
  `.sylspc` samples and `.syldbc` databases (~55% smaller samples, ~30%+ smaller databases). Hashes
  are sorted, delta-encoded and Golomb–Rice coded, then wrapped in a zstd frame. `query`, `profile`,
  and `inspect` read the legacy and compressed formats interchangeably (detected by content, not
  extension).
- **Reference-delta compression** — `weebill ref-build` dereplicates database sketches into a
  two-stage seekable reference (`.sylref`), and `weebill ref-compress` encodes a sample
  (`.sylsp` → `.sylspr`) by storing only which reference hashes are present plus any novel hashes
  (~60% smaller than `.sylspc`, ~80% smaller than bincode, losslessly). `query`/`profile` can read
  `.sylspr` samples directly via `--reference <ref.sylref>`. `ref-build` is streaming and parallel
  with RAM bounded by `--max-ram`, and the two-stage `.sylref` loads only the genome blocks a sample
  needs. `ref-compress` also supports `--decompress`, `inspect`, and `verify` modes.
  `weebill inspect --genomes gtdb.sylref` lists what the reference records per genome — its
  genome id, file name, species/representative assignment and k-mer counts — and the summary
  reports the `fingerprint` a `.sylspr` must match to decode against it.
- **Error-k-mer encoding** — `ref-build --store-genomes` additionally stores each species
  representative's nucleotide sequence (2-bit packed, ~0.25 byte/bp) in the `.sylref`. `ref-compress`
  then recognises sample hashes that are a *single-base substitution* of a reference k-mer — the
  dominant kind of sequencing-error hash — and stores them as compact `(genome position, k-mer
  offset, replacement base)` triples (positions sorted and Golomb–Rice delta-coded, the three fields
  in separate arrays for the zstd wrapper) instead of full-price "novel" hashes. The genome sequence
  itself acts as the perfect-hash fingerprint, so matches are reconstructed exactly and the round trip
  stays lossless. On 100× Illumina-like reads at 0.5% error this roughly halves the `.sylspr`
  (~91% of non-reference hashes are single-error k-mers); the cost is the one-time per-reference
  genome storage, amortised across all samples compressed against it.
- **`weebill merge`** — a new sub-command that merges several sample sketches into a single sketch
  (summing per-genome k-mer counts). It reads any mix of compressed (`.sylspc`) and
  reference-compressed (`.sylspr`, via `--reference`) inputs, and writes the result as compressed
  `.sylspc` by default (or `.sylspr` with `--ref-compress`). Legacy uncompressed `.sylsp` samples
  record no read count and so cannot be merged — re-sketch them with `--compressed-database` first.

## Minor changes since the fork

Smaller improvements and fixes beyond the headline features above:

- **`profile --apply-unknown`** — converts a profile produced *without* `-u`/`--estimate-unknown`
  into the profile `-u` would have produced, without re-profiling. `-u`'s effect is a per-sample
  rescale of just two columns (`Eff_cov` → `True_cov`, and `Sequence_abundance` by the estimated
  covered-bases fraction; `Taxonomic_abundance` and the ANIs are unchanged), and those scalars are
  recoverable from the sample sketch (k-mer-count distribution + read length) plus the database
  (genome sizes). Pass the original TSV, the same pre-sketched sample(s) and the original database
  (both required): `weebill profile --apply-unknown profile.tsv gtdb.syl2db sample.sylspr --reference gtdb.sylref`.
  The result matches a real `-u` run to the precision of the input TSV, but is **not guaranteed to be
  bit-for-bit identical**: `--apply-unknown` can only read the already-rounded columns printed in the
  TSV (e.g. `Eff_cov` at 3 decimal places), whereas a real `-u` run rescales the full-precision internal
  values, so individual `True_cov`/`Sequence_abundance` cells may differ by a unit in the last printed
  place (the `Sequence_abundance` scalar can drift slightly more, as it sums the rounded per-row coverage).
- **`sketch`/`profile --merge`** — a `--merge` flag on `sketch` and `profile` (distinct from the
  `merge` sub-command) combines all read inputs into one sample sketch; `-S` names it. Used in the
  [pooling example](#pooling-samples-with-profile---merge) above.
- **`--tolerate-empty-inputs`** — treat a read input containing zero reads (an empty file or an SRA
  FIFO with no unpaired reads) as a valid zero-read sketch instead of an error, so a single empty
  stream does not abort a `--merge`. A run where *every* input is empty is still an error.
- **AVX-512 k-mer extraction** — an 8-lane AVX-512 seeding path (with `vpcompressq`) alongside the
  existing AVX2 path, for faster k-mer extraction on capable CPUs. Only applied on longer reads (2kb+), since it slows processing down on short reads.
- **Reproducible genome databases and references** — `sketch` writes a genome database
  (`.syldb`/`.syldbc`) with its genomes in input order, so the same genomes give a byte-identical file
  at any `-t`. Sylph v1.0.0 sketches genomes in parallel but appends each as it finishes, so with more
  than one thread the genome order — and so the file — differs from run to run (each genome's own
  sketch is the same). That order matters downstream: in `ref-build`, a k-mer shared by too few
  genomes to go in the shared pool is owned by whichever contender is seen first, so two builds from
  the same FASTAs could produce different `.sylref` files, and a `.sylspr` compressed against one would
  not decode against the other. `ref-build --genome-order <file>` pins that order explicitly, so a
  reference is rebuilt identically whatever order the database holds its genomes in.
- **More accurate paired read lengths** — the read-length estimate for paired-end data uses the
  mean of both mates and excludes sub-*k* mates, improving `--estimate-unknown` coverage scaling.
- **Corruption detection in the new sketch/database formats** — the compressed sketches are
  checksummed by their zstd frame and the seekable databases carry a whole-file checksum, both
  verified on read (e.g. via `weebill inspect`).

## Development

Formatting and tests are checked in CI (`cargo fmt --check` and `cargo test`) on every push and
pull request. Clippy also runs, but is advisory: the code inherited from sylph has pre-existing
findings, so its output is reported without failing the build.

A versioned pre-commit hook is provided to reject commits with unformatted Rust code. After cloning, enable it once with:

```sh
cd weebill
git config core.hooksPath .githooks
cargo test
```

The hook runs `cargo fmt --all -- --check`; run `cargo fmt` to fix formatting before committing.

## Citation

Jim Shaw and Yun William Yu. Rapid species-level metagenome profiling and containment estimation with sylph (2024). Nature Biotechnology.

A manuscript describing the weebill modifications to sylph might appear in future.
