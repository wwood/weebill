<p align="center">
  <img src="https://raw.githubusercontent.com/wwood/weebill/main/weebill.png" alt="weebill logo" width="50%" />
</p>

**Weebill** is a fork of [sylph](https://github.com/bluenote-1577/sylph), the fast and precise
species-level metagenomic profiler (ANI querying + taxonomic profiling). See the
[sylph repository](https://github.com/bluenote-1577/sylph) and
[sylph documentation](https://sylph-docs.github.io/) for the underlying method. Weebill maintains compatibility with sylph's command-line interface and sketch formats where possible. 

Weebill is currently in development and is experimental. Efforts are made to contribute improvements back upstream to sylph, but some features are beyond its scope. Several such contributions have already landed: **sylph v1.0.0 merged weebill's two-stage `.syl2db` database/profiling format** (as `convert-db-two-screen`, crediting weebill in its changelog), along with weebill's multi-threaded read sketching and seeded, deterministic read deduplication. Those are therefore no longer differences between the two tools — see [Changes in the weebill fork](#changes-in-the-weebill-fork) for what still is, as of sylph v1.0.0.

## Contents

- [Installation](#installation)
- [Usage examples](#usage-examples)
  - [From reads to a profile (two-stage)](#from-reads-to-a-profile-two-stage)
  - [Pre-sketching samples](#pre-sketching-samples)
  - [Adding genomes to a `.syl2db`](#adding-genomes-to-a-syl2db)
  - [Assembled transcriptomes as database entries](#assembled-transcriptomes-as-database-entries)
  - [Sharding a `.syl2db` for container images](#sharding-a-syl2db-for-container-images)
  - [Pooling samples with `profile --merge`](#pooling-samples-with-profile---merge)
  - [Reference-delta samples with `profile --reference`](#reference-delta-samples-with-profile---reference)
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
(`cargo`). Install the `weebill` binary straight from GitHub:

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

## Usage examples

Weebill has a two-step model: **sketch** sequences into compact indexes, then **profile** (or
**query**) those indexes. Reads become *sample* sketches; genomes become a *database* sketch.
The examples below assume `weebill` is on your `PATH`; add `-t <threads>` to any command to
parallelise.

### From reads to a profile (two-stage)

This is the recommended everyday workflow: build the two-stage database once, then profile reads
straight against it. `profile --two-stage` takes raw fastq and sketches it in memory, so no sample
sketch files are needed — and two-stage profiling is much faster and uses far less RAM than a
standard profile (see [Changes in the weebill fork](#changes-in-the-weebill-fork)).

```sh
# 1. Get a standard database sketch (.syldb) -- ONCE.
#    Either download a pre-built one (e.g. GTDB) from the sylph pre-built databases page:
#      https://sylph-docs.github.io/pre%E2%80%90built-databases/
#    or sketch your own genomes:
weebill sketch -g genomes/*.fa -o gtdb

# 2. Convert it into a two-stage seekable database (-> gtdb.syl2db) -- ONCE.
weebill db-convert gtdb.syldb -o gtdb

# 3. Profile reads directly: relative abundance + ANI per detected species (TSV to stdout).
#    single-end (repeat -r for more samples; -t sets threads):
weebill profile --two-stage gtdb.syl2db -r sampleA.fastq.gz -r sampleB.fastq.gz -t 16 > profile.tsv
#    paired-end (-1/-2 pair up positionally):
weebill profile --two-stage gtdb.syl2db -1 sampleA_1.fq.gz -2 sampleA_2.fq.gz > profile.tsv
#    interleaved paired-end:
weebill profile --two-stage gtdb.syl2db --interleaved sampleA.fq.gz > profile.tsv
```

Each read input becomes its own sample (its own set of rows in the output). Raw *fastq* may also be
given positionally (`weebill profile --two-stage gtdb.syl2db sampleA.fastq.gz`), but a positional
*fasta* is read as a genome rather than a sample, so raw fasta reads must be given with `-r`;
`-r`/`-1`/`-2`/`--interleaved` are unambiguous and are the only way to specify paired input.
Passing a `.syl2db` implies `--two-stage`, so the flag is optional when the database is a two-stage
one. `-u`/`--estimate-unknown`, `--merge`/`-S` (see
[pooling](#pooling-samples-with-profile---merge)) and `-o` all apply as usual.

One thing to watch when sketching on the fly: **`-c` must be no larger than the database's dense
`-c`.** Reads are sketched with `profile`'s own `-c` (default `200`) and `-k` (default `31`), which
are ignored for pre-sketched inputs. The pre-built sylph databases and `weebill sketch`'s default are
`-c 200`, so the default matches; but with a denser database — e.g. `-c 50` — the default `-c 200`
*skips* that sample, logging an error to stderr while the run still exits 0 with no rows for it. Pass
a matching or smaller `-c` (e.g. `-c 50` for a `-c 50` database); `weebill inspect gtdb.syl2db`
reports the database's `c` and `k`.

A `.syl2db` built by upstream sylph (`sylph convert-db-two-screen`) is read directly, so a
sylph-built or hosted two-stage database needs no conversion. The only difference between the two
tools' files is the whole-file checksum weebill stores in the header, so `weebill inspect` reports
`checksum: absent` for a sylph-built one instead of verifying it; sylph 1.0 does not read
weebill-built ones in the other direction. `db-convert` also answers to sylph's name for it,
`convert-db-two-screen`.

Very small genomes — plasmids, phage, short contigs — have few k-mers at the stage-1 screen rate
(`--screen-c`, default 3000): a 50 kbp plasmid has ~17, so its screen ANI is noise. Weebill handles
this on the **reader** side. `db-convert`/`db-add` store every genome at strictly the nominal
`--screen-c` (`--small-genome-screen profile`, the default), so a database mixing, say, 100,000 viral
genomes with a few thousand prokaryotic ones keeps a small, fast stage-1 index. `profile` then
finds the genomes left with fewer than `--screen-small-genomes` stored screen k-mers (default 50,
the same per-genome minimum as sylph 1.0's `--min-sparse-kmers`) when it opens the database, reads
each one's 50 smallest k-mers back out of its dense block, and intersects those with the sample
directly. The result is the same screen — identical per-genome k-mer counts, matches and survivors —
as the older approach, `--small-genome-screen loosen` (upstream sylph's behaviour), which instead
stores the floor in the index and widens the whole index to the densest rate any genome needed, so
one tiny genome slows the screen of every sample. In a benchmark of 2,000 GTDB genomes plus 100,000
vOTUs the reader approach had full recall, a 3x smaller index and a stage-1 screen 8-11x faster
than `loosen`, at a cost of ~10 ms per sample. `--screen-small-genomes 0` turns the reader off, and
it is a no-op on databases already built with a floor (`loosen`, or built by sylph), so those
profile as before. `--min-sparse-kmers` now only matters with `--small-genome-screen loosen`.
`db-add` recovers the nominal `--screen-c` from the genomes already in the database, so genomes
added to a `loosen` database are still selected at that rate rather than at the denser one recorded
in the file.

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
`-c 200` or smaller for a `-c 200` database). Swap `profile` for `query` (against `gtdb.syldb`) to
get nearest-neighbour containment ANI instead of a profile.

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

The result is what converting all the genomes at once would have produced. Genomes are keyed by
file name, so re-adding one is an error (`--skip-existing` ignores those already present), and
in-place updates go through a temp file and a rename so an interrupted run leaves the original
database intact.

### Assembled transcriptomes as database entries

An assembled transcriptome (e.g. from Trinity) usually holds several splice variants, alleles or
fragments of each locus, so much of its sequence appears more than once. Sketched as a genome
(`-g`), every k-mer seen more than once counts as a repeat: it is left out of the counted k-mers
and, in a `.syl3db`, masked out of other genomes' `--reassign em` coverage fits. For a
transcriptome, that drops most of the shared exons. Give transcriptomes with `--transcriptomes`
(or a list file with `--tl`) instead, to `sketch`, `db-convert` or `db-add`. Each file is then one
database entry in which every k-mer is taken to be single-copy: a k-mer seen in several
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

## Changes in the weebill fork

The binary is installed as `weebill`. Weebill changes:

- **Growable two-stage databases** — `weebill db-add` adds genomes to an existing `.syl2db`
  without rebuilding it (sylph has no equivalent; growing a database there means re-running
  `convert-db-two-screen` on the whole source `.syldb`). Each genome's dense block is independently
  coded, so the existing blocks are copied through byte for byte and the new ones appended; only the
  small stage-1 screen index is rebuilt (its pooled MPHF cannot absorb new keys). The result is
  identical to converting all the genomes at once. See [Adding genomes to a `.syl2db`](#adding-genomes-to-a-syl2db).
- **Small genomes screened at profile time** — sylph 1.0's `convert-db-two-screen` keeps small
  genomes (viruses, plasmids, short contigs) visible by giving each at least `--min-sparse-kmers`
  (default 50) stage-1 screen k-mers, which widens the whole screen index to the densest rate any
  of them needed and so slows stage 1 for every sample. Weebill's `db-convert`/`db-add` instead
  default to `--small-genome-screen profile`, which stores no such floor: the index stays at the
  nominal `--screen-c`, and `profile --screen-small-genomes` (default 50) reads those genomes'
  smallest k-mers back out of their dense blocks when the database is opened and screens them
  directly. It gives the
  same survivors as the sylph approach, with a smaller index and a faster stage 1. sylph's behaviour
  is still available as `--small-genome-screen loosen`, and a sylph-built database, which already
  carries the floor, profiles unchanged. See
  [the two-stage notes](#from-reads-to-a-profile-two-stage) above.
- **Coverage-aware k-mer reassignment (opt-in)** — `profile --reassign em` replaces sylph's
  winner-take-all handling of k-mers shared between candidate genomes (all of a shared k-mer's count
  goes to the highest-ANI genome) with an EM that estimates each genome's coverage and k-mer presence
  rate, then splits each shared k-mer's count between the genomes consistent with it. This avoids
  inflating the winner's coverage and starving a co-occurring relative (e.g. E. coli + E.
  fergusonii) of the k-mers it shares. The default is still `winner-take-all`. It needs a `.syl3db`:
  a `.syl2db` that also records each genome's repeated k-mers, so they can be kept out of other
  genomes' coverage fits. Build one from FASTA with
  `weebill db-convert -g genomes/*.fna.gz -o db.syl3db` (or `--gl list.txt`). Upstream sylph cannot
  read a `.syl3db`, hence the separate suffix; `db-convert` writes a sylph-compatible `.syl2db`
  (without repeats) unless the output name ends in `.syl3db`.
  `--detect-missing-relatives` adds a test for a relative in the sample
  but missing from the database: it fits two coverage rates to the genome's k-mers that no other
  reported genome carries, and reports the rates (low = the genome's own coverage, high - low = the
  relative's) and a `Missing_relative` yes/no call.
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
