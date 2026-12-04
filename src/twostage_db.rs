//! Two-stage seekable genome databases (`.syl2db`, and the repeat-tracking `.syl3db`)
//! for `profile --two-stage`.
//!
//! A standard sylph database (`.syldb`) is a single bincoded `Vec<GenomeSketch>`
//! that must be loaded in full to profile a sample. For two-stage profiling we
//! only ever need the *dense* k-mers of the handful of genomes a sample actually
//! contains; loading every genome's dense k-mers up front is wasteful for a large
//! reference. This module re-packs a `.syldb` into a two-stage seekable layout,
//! mirroring (in spirit) the `.sylref` format of wwood/sylph#2 but deliberately
//! simpler:
//!
//!   * **No k-mer dereplication.** Each genome keeps its *own complete* k-mer set;
//!     a k-mer shared by several genomes is stored in each of them.
//!   * **No shared/pooled hashes.** There is no conserved-k-mer pool.
//!
//! ## Layout
//!
//! ```text
//! [4]  magic  "SY2D"
//! [1]  version
//! [8]  checksum      (XXH64 of everything after the header, u64 LE)
//! [8]  index_offset  (u64 LE)
//! [8]  footer_offset (u64 LE)
//! ---- body ----
//! dense block 0, dense block 1, ...      (each: Golomb-Rice compressed)
//! ---- index ----
//! ScreenIndex                            (pooled-MPHF stage-1 screen index)
//! ---- footer ----
//! bincode(Footer)                        (per-genome metadata)
//! ```
//!
//! **Stage 1 (pooled MPHF, loaded fully).** The `ScreenIndex` is one minimal
//! perfect hash over the *distinct* sparse (`screen_c`) k-mers of all genomes,
//! with a multi-owner CSR mapping each sparse k-mer to the list of genomes that
//! carry it. A sample is screened by a single pass over its k-mers (work ∝
//! sample, not reference): each sample k-mer is looked up once and its coverage
//! pushed to every owning genome. The contained genomes are exactly those a
//! per-genome `get_stats` screen would find -- this is the "Path B" organisation
//! (see `experiments/7_mphf_screen_again`), but multi-owner because `.syl2db`
//! keeps shared k-mers.
//!
//! **Stage 2 (dense, Golomb-Rice, loaded on demand).** Each genome's *full*
//! `genome_kmers` and `pseudotax_tracked_nonused_kmers` are an independently
//! Golomb-Rice-coded block at a known offset. Only the genomes that pass the
//! stage-1 screen are decoded (and cached across samples) to reconstruct their
//! exact `GenomeSketch` for the dense profiling pass.
//!
//! **Repeat tracking (`.syl3db`).** A `.syl3db` is a `.syl2db` that also stores, at the
//! end of each dense block, the genome's *repeated* sampled k-mers
//! (`GenomeSketch::repeat_kmers`): those occurring more than once in the genome, which
//! sketching leaves out of `genome_kmers`. They are one more sorted, delta- and
//! Golomb-Rice-coded hash set: for bacteria a few hundred repeats, ~1.4 kB per genome,
//! ~1% of the database. `profile --reassign em` and `--detect-missing-relatives` need
//! them, so they need a `.syl3db`. Because the dense blocks differ, sylph cannot read
//! one, so it is a separate format with its own magic (`SY3D`, version 1) and file
//! suffix rather than a `.syl2db` version; the header is otherwise laid out as for
//! `.syl2db` version 3, and the index and footer are unchanged. Repeats can only be
//! found from sequence, which a `.syldb` does not keep, so a `.syl3db` is built from
//! FASTA (`db-convert -g ... -o db.syl3db`), and only when every genome in it was; it
//! is only written when asked for by name, since `db-convert` writes a `.syl2db` by
//! default.
//!
//! ## Adding genomes
//!
//! Because each genome's dense block is independent and self-delimiting, growing a
//! database ([`run_db_add`]) does not have to re-encode anything: the existing
//! blocks are copied to the new file byte for byte and the new genomes' blocks are
//! appended after them. Only the stage-1 index has to be rebuilt, since its MPHF is
//! built over the pooled key set and cannot absorb new keys — and rebuilding it
//! needs every genome's *sparse* k-mers, which is why the copied blocks are still
//! decoded on the way past. Both writers share [`DbBuilder`], which streams blocks
//! out as they are produced instead of assembling the body in RAM.
//!
//! ## Integrity
//!
//! Profiling only ever touches a few blocks of the file, so a corrupt database is
//! not detected as a side effect of reading it (unlike the single-frame `.sylspc` /
//! `.sylspr` formats, whose zstd checksum is validated on every decode). The header
//! instead carries an XXH64 of the rest of the file, checked on demand by
//! [`TwoStageDb::verify_checksum`] — which `weebill inspect` does.
//!
//! ## Upstream sylph compatibility
//!
//! Upstream sylph writes the same format without that checksum (version 2), so its
//! header is 8 bytes shorter and its offsets sit 8 bytes earlier; everything after
//! the header is byte-identical in meaning. Both versions are read here, so a
//! sylph-built `.syl2db` — including a hosted database — works directly with
//! `profile --two-stage`, `db-add` and `inspect`, with only the integrity check
//! unavailable for a v2 file. Databases written here are version 3 (with the
//! checksum), which sylph 1.0 does not yet read.

use crate::cmdline::{DbAddArgs, DbConvertArgs};
use crate::constants::*;
use crate::sketch::SeqKind;
use crate::types::*;
use boomphf::Mphf;
use fxhash::{FxHashMap, FxHashSet};
use log::*;
use rayon::prelude::*;
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::os::unix::fs::FileExt;
use std::path::Path;
use std::sync::{Arc, Mutex};

const MAGIC: &[u8; 4] = b"SY2D";
/// Magic of a `.syl3db`: the `.syl2db` layout plus each genome's repeated k-mers.
const MAGIC_REPEATS: &[u8; 4] = b"SY3D";
/// Format version written here (dense Golomb-Rice blocks + pooled-MPHF stage-1 screen
/// index + whole-file checksum).
const VERSION: u8 = 3;
/// `.syl3db` format version: `.syl2db` [`VERSION`] plus each genome's repeated k-mers at
/// the end of its dense block (see the module docs).
const VERSION_REPEATS: u8 = 1;
/// Upstream sylph's version of the same format, without the whole-file checksum.
/// Readable here (see [`parse_header`]); anything older must be rebuilt with
/// `db-convert`.
const VERSION_NO_CHECKSUM: u8 = 2;
/// magic (4) + version (1) + XXH64 of the rest of the file (8) + index offset (8)
/// + footer offset (8)
const HEADER_LEN: u64 = 29;
/// [`VERSION_NO_CHECKSUM`] header: as above without the checksum.
const HEADER_LEN_V2: u64 = 21;
/// boomphf construction gamma (space/speed trade-off), matching the ref-delta
/// sparse index.
const MPHF_GAMMA: f64 = 2.0;

// --- primitive integer / bit coding -----------------------------------------

fn write_uvarint(w: &mut Vec<u8>, mut x: u64) {
    loop {
        let mut byte = (x & 0x7f) as u8;
        x >>= 7;
        if x != 0 {
            byte |= 0x80;
        }
        w.push(byte);
        if x == 0 {
            break;
        }
    }
}

fn read_uvarint<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut result: u64 = 0;
    let mut shift: u32 = 0;
    loop {
        let mut b = [0u8; 1];
        r.read_exact(&mut b)?;
        result |= ((b[0] & 0x7f) as u64) << shift;
        if b[0] & 0x80 == 0 {
            break;
        }
        shift += 7;
        if shift >= 64 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "uvarint overflow",
            ));
        }
    }
    Ok(result)
}

/// LSB-first bit writer accumulating into a byte buffer.
struct BitWriter {
    buf: Vec<u8>,
    cur: u8,
    nbits: u8,
}

impl BitWriter {
    fn new() -> Self {
        BitWriter {
            buf: Vec::new(),
            cur: 0,
            nbits: 0,
        }
    }
    #[inline]
    fn write_bit(&mut self, b: u32) {
        if b != 0 {
            self.cur |= 1 << self.nbits;
        }
        self.nbits += 1;
        if self.nbits == 8 {
            self.buf.push(self.cur);
            self.cur = 0;
            self.nbits = 0;
        }
    }
    #[inline]
    fn write_bits(&mut self, val: u64, n: u32) {
        for i in 0..n {
            self.write_bit(((val >> i) & 1) as u32);
        }
    }
    #[inline]
    fn write_unary(&mut self, q: u64) {
        for _ in 0..q {
            self.write_bit(1);
        }
        self.write_bit(0);
    }
    fn finish(mut self) -> Vec<u8> {
        if self.nbits > 0 {
            self.buf.push(self.cur);
        }
        self.buf
    }
}

/// LSB-first bit reader that decodes a word at a time: bytes are buffered into a
/// 64-bit accumulator so `read_bits`/`read_unary` extract many bits per
/// instruction (shift/mask, trailing_ones) instead of one bit per call.
struct BitReader<'a> {
    buf: &'a [u8],
    pos: usize,
    acc: u64,
    nbits: u32,
}

impl<'a> BitReader<'a> {
    fn new(buf: &'a [u8]) -> Self {
        BitReader {
            buf,
            pos: 0,
            acc: 0,
            nbits: 0,
        }
    }
    /// Pull bytes into the accumulator until it holds >= 56 bits (so it never
    /// exceeds 63, keeping shifts in range) or the input is exhausted.
    #[inline]
    fn refill(&mut self) {
        while self.nbits < 56 && self.pos < self.buf.len() {
            self.acc |= (self.buf[self.pos] as u64) << self.nbits;
            self.pos += 1;
            self.nbits += 8;
        }
    }
    #[inline]
    fn read_bits(&mut self, n: u32) -> io::Result<u64> {
        if n == 0 {
            return Ok(0);
        }
        if n > 32 {
            // Split so each half fits the (>=56 bit) accumulator comfortably.
            let lo = self.read_bits(32)?;
            let hi = self.read_bits(n - 32)?;
            return Ok(lo | (hi << 32));
        }
        if self.nbits < n {
            self.refill();
            if self.nbits < n {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "bitstream truncated",
                ));
            }
        }
        let v = self.acc & ((1u64 << n) - 1);
        self.acc >>= n;
        self.nbits -= n;
        Ok(v)
    }
    /// Unary = run of 1s terminated by a 0 (matches `BitWriter::write_unary`).
    #[inline]
    fn read_unary(&mut self) -> io::Result<u64> {
        let mut q = 0u64;
        loop {
            if self.nbits == 0 {
                self.refill();
                if self.nbits == 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "bitstream truncated",
                    ));
                }
            }
            let ones = (self.acc | (1u64 << self.nbits)).trailing_ones(); // <= nbits
            if ones >= self.nbits {
                // all buffered bits are 1s; consume them and continue
                q += self.nbits as u64;
                self.acc = 0;
                self.nbits = 0;
            } else {
                // `ones` 1-bits then the terminating 0
                q += ones as u64;
                self.acc >>= ones + 1;
                self.nbits -= ones + 1;
                return Ok(q);
            }
        }
    }
}

/// Sort + delta + Golomb-Rice encode a set of hashes onto `out`. Order is not
/// preserved (hash sets are order-independent); duplicates become zero gaps and
/// are preserved. The Rice parameter is chosen from the mean gap and written
/// inline, so the block is self-delimiting given the leading count.
fn write_hashes(out: &mut Vec<u8>, hashes: &[u64]) {
    let mut sorted = hashes.to_vec();
    sorted.sort_unstable();
    write_uvarint(out, sorted.len() as u64);
    if sorted.is_empty() {
        return;
    }
    let mut deltas = Vec::with_capacity(sorted.len());
    let mut prev = 0u64;
    for &h in &sorted {
        deltas.push(h - prev);
        prev = h;
    }
    // Rice parameter k ~ log2(mean gap): near-optimal for the geometric gap
    // distribution of uniformly random hashes.
    let sum: u128 = deltas.iter().map(|&d| d as u128).sum();
    let mean = (sum / deltas.len() as u128).max(1);
    let mut k = 0u32;
    while k < 63 && (1u128 << (k + 1)) <= mean {
        k += 1;
    }
    out.push(k as u8);
    let mut bw = BitWriter::new();
    for &d in &deltas {
        bw.write_unary(d >> k);
        if k > 0 {
            bw.write_bits(d & ((1u64 << k) - 1), k);
        }
    }
    let bits = bw.finish();
    write_uvarint(out, bits.len() as u64);
    out.extend_from_slice(&bits);
}

fn read_hashes<R: Read>(r: &mut R) -> io::Result<Vec<u64>> {
    let n = read_uvarint(r)? as usize;
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut kb = [0u8; 1];
    r.read_exact(&mut kb)?;
    let k = kb[0] as u32;
    let blen = read_uvarint(r)? as usize;
    let mut bits = vec![0u8; blen];
    r.read_exact(&mut bits)?;
    let mut br = BitReader::new(&bits);
    let mut out = Vec::with_capacity(n);
    let mut prev = 0u64;
    for _ in 0..n {
        let q = br.read_unary()?;
        let low = if k > 0 { br.read_bits(k)? } else { 0 };
        let d = (q << k) | low;
        prev = prev.wrapping_add(d);
        out.push(prev);
    }
    Ok(out)
}

// --- footer (stage-1 sparse index + metadata) -------------------------------

/// Per-genome metadata. Everything here is loaded into memory when the database
/// is opened; the dense block at `dense_offset` is decoded lazily. The stage-1
/// sparse k-mers live in the pooled `ScreenIndex`, not here.
#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
pub struct GenomeMeta {
    pub file_name: String,
    pub first_contig_name: String,
    pub gn_size: usize,
    pub min_spacing: usize,
    pub has_pseudotax: bool,
    pub dense_offset: u64,
}

#[derive(serde::Serialize, serde::Deserialize, Clone, Debug, PartialEq)]
pub struct Footer {
    /// Dense rate: every k-mer is kept in the dense blocks at this `-c`.
    pub c: usize,
    pub k: usize,
    /// Sparse stage-1 screen rate (`screen_c >= c`).
    pub screen_c: usize,
    pub genomes: Vec<GenomeMeta>,
}

// --- stage-1 pooled-MPHF screen index ---------------------------------------

#[inline]
fn sparse_fingerprint(h: u64) -> u32 {
    (h ^ (h >> 32)) as u32
}

/// FracMinHash threshold for the stage-1 screen: a k-mer is "sparse" iff its
/// hash is `< u64::MAX / screen_c` (the same rule as `subsample_view` and the
/// `.syl2db` build).
#[inline]
pub(crate) fn screen_threshold(screen_c: usize) -> u64 {
    u64::MAX / screen_c.max(1) as u64
}

/// How a build treats genomes too small to reach `--min-sparse-kmers` screen k-mers
/// at the nominal `--screen-c` (viruses, plasmids, short contigs).
///
/// Both modes leave every genome's dense block untouched; they differ in what the
/// stage-1 index stores.
#[derive(clap::ArgEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum SmallGenomeMode {
    /// No floor: every genome gets strictly its nominal `--screen-c` subsample, so the
    /// stage-1 index stays small and fast however many small genomes there are.
    /// `profile` recovers the small genomes reader-side (`--screen-small-genomes`,
    /// on by default) by reading their smallest dense k-mers back out of the dense
    /// blocks when the database is opened.
    None,
    /// The default. Builds exactly like `none` -- no floor is stored, so the index
    /// stays small and fast -- and is the mode in which the small genomes are meant to
    /// be recovered at `profile` time (`--screen-small-genomes`, on by default).
    Profile,
    /// Give each short genome its `--min-sparse-kmers` smallest dense hashes, and
    /// widen the single pooled index to the densest rate any genome needed. One small
    /// genome therefore slows the stage-1 screen of every sample against the whole
    /// database. The behaviour of upstream sylph (and of earlier weebill releases).
    Loosen,
}

impl std::fmt::Display for SmallGenomeMode {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(match self {
            SmallGenomeMode::None => "none",
            SmallGenomeMode::Profile => "profile",
            SmallGenomeMode::Loosen => "loosen",
        })
    }
}

impl SmallGenomeMode {
    /// The per-genome sparse floor a build in this mode applies, given the user's
    /// `--min-sparse-kmers`. `0` means no floor (see [`select_sparse`]).
    pub fn sparse_floor(self, min_sparse_kmers: usize) -> usize {
        match self {
            SmallGenomeMode::None | SmallGenomeMode::Profile => 0,
            SmallGenomeMode::Loosen => min_sparse_kmers,
        }
    }
}

/// Pooled stage-1 screen index: one MPHF over the distinct sparse k-mers of all
/// genomes, plus a multi-owner CSR (a k-mer may belong to several genomes).
/// Owners are a *multiset* -- a genome appears once per occurrence of the k-mer
/// in its sparse set -- so duplicate k-mers count exactly as the per-genome
/// `get_stats` loop would.
pub struct ScreenIndex {
    pub screen_c: usize,
    pub k: usize,
    mphf: Mphf<u64>,
    /// Per slot: fingerprint of the k-mer, to reject foreign (non-indexed) hashes
    /// that the MPHF would otherwise map to an arbitrary slot.
    fingerprints: Vec<u32>,
    /// CSR row offsets, length `n_slots + 1`.
    owner_offsets: Vec<u32>,
    /// CSR owner genome ids (flat); slot `s` owns `owners[off[s]..off[s+1]]`.
    owners: Vec<u32>,
    /// Per genome: number of sparse k-mers (the `n_kmers` ANI denominator).
    pub sparse_count: Vec<u32>,
}

impl ScreenIndex {
    /// Build from each genome's sparse (`screen_c`) k-mers. Owners are kept as a
    /// multiset so the screen reproduces the per-genome `get_stats` counts
    /// exactly (including any duplicate k-mers within a genome).
    pub fn build(sparse_per_genome: &[Vec<u64>], screen_c: usize, k: usize) -> ScreenIndex {
        let sparse_count: Vec<u32> = sparse_per_genome.iter().map(|v| v.len() as u32).collect();
        let total: usize = sparse_per_genome.iter().map(|v| v.len()).sum();

        // (k-mer, genome) pairs, sorted so equal k-mers form contiguous runs.
        let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(total);
        for (g, v) in sparse_per_genome.iter().enumerate() {
            for &h in v {
                pairs.push((h, g as u32));
            }
        }
        pairs.sort_unstable();

        // Distinct keys for the MPHF.
        let mut keys: Vec<u64> = Vec::new();
        for &(h, _) in &pairs {
            if keys.last() != Some(&h) {
                keys.push(h);
            }
        }
        let mphf = Mphf::new_parallel(MPHF_GAMMA, &keys, Some(0));
        let n_slots = keys.len();

        // Per-slot owner counts -> CSR offsets.
        let mut fingerprints = vec![0u32; n_slots];
        let mut owner_offsets = vec![0u32; n_slots + 1];
        let mut i = 0;
        while i < pairs.len() {
            let h = pairs[i].0;
            let mut j = i;
            while j < pairs.len() && pairs[j].0 == h {
                j += 1;
            }
            let slot = mphf.hash(&h) as usize;
            fingerprints[slot] = sparse_fingerprint(h);
            owner_offsets[slot + 1] = (j - i) as u32; // count, prefix-summed below
            i = j;
        }
        for s in 0..n_slots {
            owner_offsets[s + 1] += owner_offsets[s];
        }

        // Fill owners using a per-slot write cursor.
        let mut owners = vec![0u32; total];
        let mut cursor: Vec<u32> = owner_offsets[..n_slots].to_vec();
        let mut i = 0;
        while i < pairs.len() {
            let h = pairs[i].0;
            let slot = mphf.hash(&h) as usize;
            let mut j = i;
            while j < pairs.len() && pairs[j].0 == h {
                owners[cursor[slot] as usize] = pairs[j].1;
                cursor[slot] += 1;
                j += 1;
            }
            i = j;
        }

        ScreenIndex {
            screen_c,
            k,
            mphf,
            fingerprints,
            owner_offsets,
            owners,
            sparse_count,
        }
    }

    pub fn num_genomes(&self) -> usize {
        self.sparse_count.len()
    }

    /// Single inverted pass over the sample: for each sample k-mer below the
    /// screen threshold with non-zero count, look it up and push its coverage to
    /// every owning genome. Returns `genome -> matched coverage counts`, exactly
    /// the per-genome `covs` a `get_stats(.., None, ..)` screen would collect.
    pub fn gather_hits(&self, sample: &SequencesSketch) -> FxHashMap<u32, Vec<u32>> {
        let thresh = screen_threshold(self.screen_c);
        let mut hits: FxHashMap<u32, Vec<u32>> = FxHashMap::default();
        for (&h, &cnt) in sample.kmer_counts.iter() {
            if h >= thresh || cnt == 0 {
                continue;
            }
            if let Some(slot) = self.mphf.try_hash(&h) {
                let slot = slot as usize;
                if slot < self.fingerprints.len()
                    && self.fingerprints[slot] == sparse_fingerprint(h)
                {
                    let lo = self.owner_offsets[slot] as usize;
                    let hi = self.owner_offsets[slot + 1] as usize;
                    for &g in &self.owners[lo..hi] {
                        hits.entry(g).or_default().push(cnt);
                    }
                }
            }
        }
        hits
    }

    /// Serialize the index into `out` (raw little-endian blocks).
    pub(crate) fn write_to_vec(&self, out: &mut Vec<u8>) -> io::Result<()> {
        let mphf_bytes = bincode::serialize(&self.mphf).map_err(io::Error::other)?;
        write_uvarint(out, mphf_bytes.len() as u64);
        out.extend_from_slice(&mphf_bytes);
        write_uvarint(out, self.fingerprints.len() as u64); // n_slots
        write_uvarint(out, self.owners.len() as u64);
        write_uvarint(out, self.sparse_count.len() as u64); // n_genomes
        for &fp in &self.fingerprints {
            out.extend_from_slice(&fp.to_le_bytes());
        }
        for &o in &self.owner_offsets {
            out.extend_from_slice(&o.to_le_bytes());
        }
        for &o in &self.owners {
            out.extend_from_slice(&o.to_le_bytes());
        }
        for &c in &self.sparse_count {
            out.extend_from_slice(&c.to_le_bytes());
        }
        Ok(())
    }

    /// Parse an index block produced by `write_to_vec`. `screen_c`/`k` come from
    /// the footer (not duplicated in the block).
    pub(crate) fn read(mut r: &[u8], screen_c: usize, k: usize) -> io::Result<ScreenIndex> {
        let mphf_len = read_uvarint(&mut r)? as usize;
        let mut mphf_bytes = vec![0u8; mphf_len];
        r.read_exact(&mut mphf_bytes)?;
        let mphf: Mphf<u64> = bincode::deserialize(&mphf_bytes)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let n_slots = read_uvarint(&mut r)? as usize;
        let n_owners = read_uvarint(&mut r)? as usize;
        let n_genomes = read_uvarint(&mut r)? as usize;

        let read_u32_vec = |r: &mut &[u8], n: usize| -> io::Result<Vec<u32>> {
            let mut v = Vec::with_capacity(n);
            for _ in 0..n {
                let mut buf = [0u8; 4];
                r.read_exact(&mut buf)?;
                v.push(u32::from_le_bytes(buf));
            }
            Ok(v)
        };
        let fingerprints = read_u32_vec(&mut r, n_slots)?;
        let owner_offsets = read_u32_vec(&mut r, n_slots + 1)?;
        let owners = read_u32_vec(&mut r, n_owners)?;
        let sparse_count = read_u32_vec(&mut r, n_genomes)?;

        Ok(ScreenIndex {
            screen_c,
            k,
            mphf,
            fingerprints,
            owner_offsets,
            owners,
            sparse_count,
        })
    }
}

// --- writing ----------------------------------------------------------------

/// Golomb-Rice encode one genome's dense region: its `genome_kmers` block, the
/// pseudotax flag, and (if present) its `pseudotax_tracked_nonused_kmers` block.
/// The inverse of the closure in [`TwoStageDb::decode_dense`].
///
/// With `repeats` (a `.syl3db`) the genome's repeated k-mers follow as a
/// third hash set; the caller guarantees they are known.
fn encode_dense_block(gs: &GenomeSketch, repeats: bool) -> Vec<u8> {
    let mut block = Vec::new();
    write_hashes(&mut block, &gs.genome_kmers);
    match &gs.pseudotax_tracked_nonused_kmers {
        Some(p) => {
            block.push(1);
            write_hashes(&mut block, p);
        }
        None => block.push(0),
    }
    if repeats {
        write_hashes(&mut block, gs.repeat_kmers.as_deref().unwrap_or(&[]));
    }
    block
}

/// The sparse (stage-1 screen) subset of a genome's k-mers: those below the
/// `screen_c` FracMinHash threshold. Duplicates are kept, so the pooled index
/// counts a repeated k-mer exactly as a per-genome `get_stats` screen would.
fn sparse_subset(genome_kmers: &[u64], screen_c: usize) -> Vec<u64> {
    let thresh = if screen_c == 0 {
        u64::MAX
    } else {
        u64::MAX / screen_c as u64
    };
    genome_kmers
        .iter()
        .copied()
        .filter(|&h| h < thresh)
        .collect()
}

/// Below this many sparse k-mers, a genome is warned about loudly: it has so few
/// k-mers in total that even the adaptive floor cannot be reached, so it both screens
/// unreliably and drags the whole database's effective screen rate down toward the
/// dense rate (see [`DbBuilder::finish`]).
const SPARSE_WARN_THRESHOLD: usize = 20;

/// The `n` smallest hashes of `hashes` (all of them if it has fewer), as a multiset
/// so repeated k-mers keep their multiplicity. O(n) partial selection.
fn smallest_n(hashes: &[u64], n: usize) -> Vec<u64> {
    smallest_n_and_next(hashes, n).0
}

/// [`smallest_n`], plus the smallest hash it left out (`None` if it kept them all).
/// That excluded hash bounds the selection rate the set was taken at: every selection
/// here keeps a value-ordered prefix of the dense hashes (see [`select_sparse`]), so a
/// prefix of `n` taken at rate `c` means `screen_threshold(c)` cannot exceed it. That
/// is what lets `db-add` recover the rate an existing database's genomes were selected
/// at (see [`run_db_add`]).
fn smallest_n_and_next(hashes: &[u64], n: usize) -> (Vec<u64>, Option<u64>) {
    if n >= hashes.len() {
        return (hashes.to_vec(), None);
    }
    let mut v = hashes.to_vec();
    // `select_nth_unstable(n)` partitions around the (n+1)-th smallest hash: the `n`
    // smallest end up before it, and it is itself the smallest excluded one.
    let (smallest, &mut next, _) = v.select_nth_unstable(n);
    (smallest.to_vec(), Some(next))
}

/// A genome's stage-1 sparse set: the FracMinHash subset at `screen_c`, unless that
/// falls short of `min_sparse_kmers`, in which case the `min_sparse_kmers` smallest
/// hashes are taken instead — a denser, genome-specific screen rate. A
/// `min_sparse_kmers` of 0 applies no floor (see [`SmallGenomeMode::None`]).
///
/// Without the floor a small genome is nearly invisible to the screen: at
/// `--screen-c 3000` a 50 kbp plasmid has ~17 sparse k-mers, so a couple of chance
/// matches dominate its screen ANI and it is dropped (or admitted) on noise. This is
/// the same rule, and the same default, as upstream sylph's `--min-sparse-kmers`.
///
/// In every case the result is a *prefix of the genome's dense hashes ordered by
/// value*: all of them, those below a threshold, or the smallest `min_sparse_kmers`.
/// That invariant is what lets [`TwoStageDb::raw_block_and_sparse`] rebuild the exact
/// same set from the stored per-genome count alone, so `db-add` reproduces a
/// from-scratch build without the selection rate having to be stored per genome.
fn select_sparse(genome_kmers: &[u64], screen_c: usize, min_sparse_kmers: usize) -> Vec<u64> {
    let nominal = sparse_subset(genome_kmers, screen_c);
    // `nominal.len() == genome_kmers.len()` means every dense k-mer is already in the
    // sparse set, so there is nothing denser to fall back to.
    if nominal.len() >= min_sparse_kmers || nominal.len() == genome_kmers.len() {
        return nominal;
    }
    let sparse = smallest_n(genome_kmers, min_sparse_kmers);
    debug!(
        "using a denser genome-specific stage-1 screen rate: {} sparse k-mers at -c {} is \
         below --min-sparse-kmers {}, taking the {} smallest of {} dense k-mers instead",
        nominal.len(),
        screen_c,
        min_sparse_kmers,
        sparse.len(),
        genome_kmers.len()
    );
    sparse
}

/// The nominal `--screen-c` an existing database's genomes were selected at, recovered
/// from `smallest_excluded`: the smallest dense hash any of its genomes left out of its
/// sparse set (`None` if none of them left any out). Used by `db-add` to select the
/// genomes it adds at the rate the existing ones were selected at.
///
/// That is *not* in general the rate recorded in the database, which is the effective
/// one: the `--min-sparse-kmers` floor may have made it far denser than the nominal rate
/// in order to keep one small genome's screen k-mers matchable (see
/// [`DbBuilder::finish`]). Selecting added genomes at that dense rate would put many
/// times more hashes than intended into the stage-1 index — one tiny genome in a
/// database would make every later `db-add` behave as if `--screen-c` were the dense
/// `-c`, ballooning the index and slowing screening for every sample.
///
/// The nominal rate is not stored anywhere (the footer layout is shared with upstream
/// sylph), but the genomes bound it: every genome keeps *at least* all of its dense
/// hashes below `screen_threshold(nominal)`, so that threshold cannot exceed a hash any
/// genome excluded, hence `nominal >= u64::MAX / smallest_excluded` (to integer
/// rounding). The bound is tight as soon as one genome was selected at the nominal rate,
/// which every genome that cleared the floor was. It is floored on the recorded rate, so
/// a database that never hit the floor selects at exactly its recorded rate.
fn nominal_screen_c(recorded_screen_c: usize, smallest_excluded: Option<u64>) -> usize {
    match smallest_excluded {
        Some(h) => recorded_screen_c.max((u64::MAX / h.max(1)).max(1) as usize),
        None => recorded_screen_c,
    }
}

/// Streaming writer for the two-stage layout. Each genome's dense block is written
/// out as it is added, so the body is never held in RAM; only the per-genome
/// metadata and *sparse* k-mers are accumulated, because the pooled stage-1 index
/// is built over all of them at the end.
///
/// The header records the checksum and the index/footer offsets, none of which are
/// known until everything has been written, so it starts as placeholders that
/// [`DbBuilder::finish`] patches — hence the `Seek` bound.
pub struct DbBuilder<W: Write + Seek> {
    w: crate::checksum::HashingWriter<W>,
    /// Absolute file offset of the next byte to be written.
    pos: u64,
    c: usize,
    k: usize,
    /// Nominal stage-1 screen rate requested by the caller (`--screen-c`). The rate
    /// actually recorded may be denser; see [`DbBuilder::finish`].
    screen_c: usize,
    /// Floor on each genome's sparse k-mer count (`--min-sparse-kmers`); 0 for none.
    min_sparse_kmers: usize,
    genomes: Vec<GenomeMeta>,
    sparse_per_genome: Vec<Vec<u64>>,
    /// Writing a repeat-tracking `.syl3db`.
    repeats: bool,
}

impl<W: Write + Seek> DbBuilder<W> {
    /// `repeats` selects the `.syl3db` layout, which stores every genome's repeated
    /// k-mers; [`DbBuilder::push_sketch`] then refuses a sketch that lacks them.
    /// Otherwise a `.syl2db` is written and any repeats are dropped.
    pub fn new(
        mut w: W,
        c: usize,
        k: usize,
        screen_c: usize,
        min_sparse_kmers: usize,
        repeats: bool,
    ) -> io::Result<DbBuilder<W>> {
        if repeats {
            w.write_all(MAGIC_REPEATS)?;
            w.write_all(&[VERSION_REPEATS])?;
        } else {
            w.write_all(MAGIC)?;
            w.write_all(&[VERSION])?;
        }
        w.write_all(&0u64.to_le_bytes())?; // checksum, patched by finish()
        w.write_all(&0u64.to_le_bytes())?; // index offset, patched by finish()
        w.write_all(&0u64.to_le_bytes())?; // footer offset, patched by finish()
        Ok(DbBuilder {
            // Only the body/index/footer are covered by the checksum: the header is
            // patched afterwards, and every field in it is validated on open anyway.
            w: crate::checksum::HashingWriter::new(w),
            pos: HEADER_LEN,
            c,
            k,
            screen_c,
            min_sparse_kmers,
            genomes: Vec::new(),
            sparse_per_genome: Vec::new(),
            repeats,
        })
    }

    /// Append a genome whose dense block is *already* encoded — copied verbatim out
    /// of an existing database, so it is never decoded and re-encoded. The block must
    /// be in this builder's layout (with repeats or without), i.e. come from a
    /// database of the same format. `sparse` is
    /// its stage-1 subset at this builder's `screen_c` and `meta` its metadata; the
    /// `dense_offset` in `meta` is ignored and replaced with the offset in this file.
    pub fn push_encoded(
        &mut self,
        block: &[u8],
        sparse: Vec<u64>,
        meta: &GenomeMeta,
    ) -> io::Result<()> {
        self.w.write_all(block)?;
        self.genomes.push(GenomeMeta {
            dense_offset: self.pos,
            ..meta.clone()
        });
        self.pos += block.len() as u64;
        self.sparse_per_genome.push(sparse);
        Ok(())
    }

    /// Append a genome sketch, encoding its dense block and deriving its stage-1
    /// sparse subset.
    pub fn push_sketch(&mut self, gs: &GenomeSketch) -> io::Result<()> {
        if self.repeats && gs.repeat_kmers.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "genome '{}' has no repeated-k-mer information (it was loaded from a \
                     .syldb, which does not keep it), so it cannot go into a repeat-tracking \
                     {} database; sketch it from its FASTA instead",
                    gs.file_name, REPEAT_DB_SUFFIX
                ),
            ));
        }
        let block = encode_dense_block(gs, self.repeats);
        let sparse = select_sparse(&gs.genome_kmers, self.screen_c, self.min_sparse_kmers);
        if sparse.len() < SPARSE_WARN_THRESHOLD.min(self.min_sparse_kmers) {
            warn!(
                "genome '{}' (file {}) has only {} k-mers in total; its whole k-mer set is used \
                 as its stage-1 screen entry, and because it is (one of) the densest genome(s) \
                 in this database it drags the WHOLE database's stage-1 screen rate down toward \
                 the dense -c {}, making screening slower for every sample. Detection \
                 reliability at this size is inherently poor -- consider keeping tiny \
                 genomes/contigs/plasmids in a plain .syldb instead, or check that this \
                 genome/contig was sketched as intended.",
                gs.first_contig_name,
                gs.file_name,
                sparse.len(),
                self.c
            );
        }
        self.push_encoded(&block, sparse, &meta_of(gs, 0))
    }

    pub fn num_genomes(&self) -> usize {
        self.genomes.len()
    }

    /// Set the nominal screen rate that subsequent [`DbBuilder::push_sketch`] calls
    /// select their stage-1 sparse k-mers at. For `db-add`, which recovers that rate
    /// from the genomes it copies through and so only knows it once they have all been
    /// pushed (see [`run_db_add`]). Genomes already pushed keep the sparse sets they
    /// were pushed with, and the rate *recorded* in the file is still the effective one
    /// [`DbBuilder::finish`] derives, so this cannot make any stored k-mer unmatchable.
    pub fn set_screen_c(&mut self, screen_c: usize) {
        self.screen_c = screen_c;
    }

    /// Coarsest screen rate whose FracMinHash threshold still admits every sparse
    /// k-mer pushed so far, capped at the requested `screen_c`.
    ///
    /// Safe by the integer identity `floor(a / floor(a / b)) >= b`: with
    /// `c = u64::MAX / (max_hash + 1)`, `screen_threshold(c) = u64::MAX / c >=
    /// max_hash + 1 > max_hash`, so every stored k-mer passes `gather_hits`'
    /// early-exit filter.
    fn effective_screen_c(&self) -> usize {
        let max_sparse = self
            .sparse_per_genome
            .iter()
            .flat_map(|v| v.iter().copied())
            .max();
        match max_sparse {
            Some(h) => self
                .screen_c
                .min((u64::MAX / h.saturating_add(1)).max(1) as usize),
            None => self.screen_c,
        }
    }

    /// Build the pooled stage-1 index, write it plus the footer, and patch the
    /// header with the checksum and section offsets.
    ///
    /// The screen rate recorded in the file is the *effective* one: `gather_hits`
    /// skips sample k-mers at or above `screen_threshold(screen_c)`, so a genome that
    /// had to use a denser genome-specific rate (see [`select_sparse`]) would have its
    /// densest stored k-mers unmatchable if the nominal rate were recorded. The
    /// effective rate is therefore the coarsest rate whose threshold still admits
    /// every stored sparse k-mer, and never coarser than the requested one.
    pub fn finish(mut self) -> io::Result<()> {
        let index_offset = self.pos;
        let effective_screen_c = self.effective_screen_c();
        if effective_screen_c != self.screen_c {
            info!(
                "effective stage-1 screen -c adjusted from {} to {} to keep small genomes' \
                 screen k-mers matchable (see warnings above)",
                self.screen_c, effective_screen_c
            );
        }
        let screen_index = ScreenIndex::build(&self.sparse_per_genome, effective_screen_c, self.k);
        self.sparse_per_genome = Vec::new();
        let mut index_block: Vec<u8> = Vec::new();
        screen_index.write_to_vec(&mut index_block)?;
        self.w.write_all(&index_block)?;
        let footer_offset = index_offset + index_block.len() as u64;
        drop(index_block);

        let footer = Footer {
            c: self.c,
            k: self.k,
            screen_c: effective_screen_c,
            genomes: self.genomes,
        };
        let footer_bytes = bincode::serialize(&footer).map_err(io::Error::other)?;
        self.w.write_all(&footer_bytes)?;

        // Everything after the header is checksummed, so `inspect` can detect a
        // truncated or bit-rotted database that a seeking reader would otherwise
        // decode into a plausible-looking but wrong sketch.
        let (mut w, checksum) = self.w.finish();
        w.flush()?;
        w.seek(SeekFrom::Start(5))?;
        w.write_all(&checksum.to_le_bytes())?;
        w.write_all(&index_offset.to_le_bytes())?;
        w.write_all(&footer_offset.to_le_bytes())?;
        w.flush()?;
        Ok(())
    }
}

/// Per-genome footer metadata for a sketch, at a given dense-block offset.
fn meta_of(gs: &GenomeSketch, dense_offset: u64) -> GenomeMeta {
    GenomeMeta {
        file_name: gs.file_name.clone(),
        first_contig_name: gs.first_contig_name.clone(),
        gn_size: gs.gn_size,
        min_spacing: gs.min_spacing,
        has_pseudotax: gs.pseudotax_tracked_nonused_kmers.is_some(),
        dense_offset,
    }
}

/// Re-pack genome sketches into the two-stage seekable layout and write to `w`.
/// `screen_c` is the (coarser) stage-1 subsampling rate; it must be `>= c`.
/// `min_sparse_kmers` is the per-genome sparse floor (see [`select_sparse`]); 0 applies
/// none, which can leave a small genome with an empty screen entry -- invisible to the
/// stage-1 screen unless the reader recovers it ([`TwoStageDb::enable_small_genome_screen`]).
/// Dense blocks are Golomb-Rice coded.
///
/// `repeats` writes a `.syl3db`, which needs every sketch's repeated k-mers; otherwise a
/// `.syl2db` is written.
pub fn write_two_stage_db<W: Write + Seek>(
    w: W,
    sketches: &[GenomeSketch],
    screen_c: usize,
    min_sparse_kmers: usize,
    repeats: bool,
) -> io::Result<()> {
    let c = sketches.first().map(|s| s.c).unwrap_or(0);
    let k = sketches.first().map(|s| s.k).unwrap_or(0);
    let mut builder = DbBuilder::new(w, c, k, screen_c, min_sparse_kmers, repeats)?;
    for gs in sketches {
        builder.push_sketch(gs)?;
    }
    builder.finish()
}

// --- opened database --------------------------------------------------------

/// Backing store for the dense blocks.
///   * `File`  - positional `read_at` (pread) of just the requested block bytes.
///     No shared cursor, so concurrent reads from any number of threads need no
///     lock; only the touched block bytes (plus reclaimable OS page cache) cost
///     memory, so RSS stays low. This is the path used for `.syl2db` files.
///   * `Owned` - whole file in memory; for in-memory readers / tests.
///   * `Sharded` - a sharded database directory (see [`crate::sharded_db`]): each
///     genome's block is read positionally out of whichever shard file holds it.
enum DenseData {
    File(File),
    Owned(Vec<u8>),
    Sharded(Box<crate::sharded_db::ShardSet>),
}

impl DenseData {
    /// Whole-file bytes; only valid for the in-memory backing (used to parse the
    /// header/footer). The `File` backing is read positionally via `with_block`.
    #[inline]
    fn bytes(&self) -> &[u8] {
        match self {
            DenseData::Owned(v) => &v[..],
            DenseData::File(_) | DenseData::Sharded(_) => {
                unreachable!("File-backed db is read via with_block")
            }
        }
    }
}

/// An opened two-stage database. Construction loads only the stage-1 sparse
/// index (the bincoded footer); per-genome dense blocks are decoded on demand,
/// in parallel (each decode positionally reads its own block, no shared cursor
/// or lock).
pub struct TwoStageDb {
    pub c: usize,
    pub k: usize,
    pub screen_c: usize,
    /// XXH64 of the file after the header, as recorded when it was written. Checked
    /// by [`TwoStageDb::verify_checksum`], not on open: validating it costs a full
    /// read of a file that profiling otherwise only touches a few blocks of. `None`
    /// for an upstream sylph (v2) database, which carries no checksum.
    checksum: Option<u64>,
    /// Header length of the file as opened; the checksum covers everything after it.
    header_len: u64,
    /// Version 4: dense blocks end with each genome's repeated k-mers.
    repeats: bool,
    /// File offset where the dense-block region ends (start of the screen index);
    /// used to bound the last genome's block for positional reads.
    index_offset: u64,
    genomes: Vec<GenomeMeta>,
    /// Pooled stage-1 screen index (Path B). Replaces the per-genome sparse
    /// sketches; querying a sample against it yields the contained genomes.
    pub screen_index: ScreenIndex,
    /// Reader-side small-genome screen (see [`SmallGenomeScreen`]); `None` until
    /// [`TwoStageDb::enable_small_genome_screen`] is called.
    pub small_screen: Option<SmallGenomeScreen>,
    data: DenseData,
    cache: Mutex<FxHashMap<u32, Arc<GenomeSketch>>>,
}

/// Reader-side small-genome screen: the stage-1 screen k-mers of genomes the
/// *stored* index left short are reconstructed from their dense blocks when the
/// database is opened, and intersected with the sample directly instead of through
/// the pooled index.
///
/// This needs no index change at all -- a database built with
/// `--small-genome-screen none` (the default) is what a build with no small-genome
/// handling writes -- so it also gives small-genome sensitivity on databases built
/// elsewhere. The trade-off is where the work goes: the cost is O(retained
/// reference k-mers) per sample, rather than widening the pooled index and so
/// slowing the lookup of every sample k-mer. That is a win while the short genomes
/// are a minority of the reference, and for a viral or plasmid collection mixed
/// into a prokaryotic reference it is a large one.
///
/// Retained k-mers are stored flat (CSR), not as a `Vec` per genome: a viral
/// reference can put millions of genomes in here, and a `Vec` each would add an
/// allocation header per genome and a pointer chase per genome per sample.
pub struct SmallGenomeScreen {
    /// Genomes the stored index left below the floor, ascending.
    pub(crate) genome_ids: Vec<u32>,
    /// Row offsets into `hashes`, length `genome_ids.len() + 1`.
    pub(crate) offsets: Vec<u32>,
    /// Each genome's `floor` smallest dense hashes -- exactly the set a
    /// `--small-genome-screen loosen` build stores for it.
    pub(crate) hashes: Vec<u64>,
    /// Screen k-mer counts (the ANI denominator) for those genomes.
    counts: FxHashMap<u32, u32>,
    /// One past the largest retained hash, i.e. the densest rate this screen
    /// reaches (the reader's analogue of a `loosen` build's widened threshold).
    densest_thresh: u64,
}

impl SmallGenomeScreen {
    /// Number of genomes screened reader-side.
    pub fn num_genomes(&self) -> usize {
        self.genome_ids.len()
    }
    /// Total number of k-mers read back for them.
    pub fn num_kmers(&self) -> usize {
        self.hashes.len()
    }
}

/// One genome of an existing database, ready to be pushed into another one by
/// `db-add`; see [`TwoStageDb::raw_block_and_sparse`].
pub struct CopiedGenome {
    /// Its dense block, exactly as it sits on disk (never decoded and re-encoded).
    pub block: Vec<u8>,
    /// Its stage-1 sparse k-mers, as originally selected.
    pub sparse: Vec<u64>,
    /// The smallest dense hash *not* in `sparse` (`None` if every one of them is),
    /// which bounds the rate `sparse` was selected at; see [`smallest_n_and_next`]
    /// and [`nominal_screen_c`].
    pub smallest_excluded: Option<u64>,
}

/// A parsed `.syl2db` header. `checksum` is absent for upstream sylph's version 2,
/// whose header has no checksum field.
struct Header {
    len: u64,
    /// A `.syl3db` (magic `SY3D`), whose dense blocks carry repeated k-mers.
    repeats: bool,
    checksum: Option<u64>,
    index_offset: u64,
    footer_offset: u64,
}

/// Parse the magic + version header of either readable version.
///
/// Version 2 is upstream sylph's: the same layout minus the 8-byte whole-file
/// checksum, so its header is 8 bytes shorter and its offsets sit 8 bytes earlier.
/// Everything after the header -- dense blocks, screen index, footer -- is identical
/// between the two, so a sylph-built database is read here directly (and vice versa
/// once sylph learns to skip the extra 8 bytes); only the on-demand integrity check
/// is unavailable for a v2 file.
///
/// A `.syl3db` (magic `SY3D`) has the version-3 header layout under its own magic and
/// version numbering.
fn parse_header(hdr: &[u8]) -> io::Result<Header> {
    if hdr.len() < HEADER_LEN_V2 as usize {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a sylph two-stage database",
        ));
    }
    let repeats = if &hdr[0..4] == MAGIC {
        false
    } else if &hdr[0..4] == MAGIC_REPEATS {
        true
    } else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a sylph two-stage database",
        ));
    };
    let version = hdr[4];
    let (len, checksum_bytes) = match (repeats, version) {
        (false, VERSION) | (true, VERSION_REPEATS) => (HEADER_LEN, Some(5..13)),
        (false, VERSION_NO_CHECKSUM) => (HEADER_LEN_V2, None),
        (false, other) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{} database is version {}, but only versions {} and {} are readable; rebuild it with db-convert",
                    TWO_STAGE_DB_SUFFIX, other, VERSION_NO_CHECKSUM, VERSION
                ),
            ))
        }
        (true, other) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{} database is version {}, but only version {} is readable; rebuild it with db-convert",
                    REPEAT_DB_SUFFIX, other, VERSION_REPEATS
                ),
            ))
        }
    };
    if (hdr.len() as u64) < len {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "two-stage database header is truncated",
        ));
    }
    let checksum = checksum_bytes.map(|r| u64::from_le_bytes(hdr[r].try_into().unwrap()));
    let offsets_at = len as usize - 16;
    let index_offset = u64::from_le_bytes(hdr[offsets_at..offsets_at + 8].try_into().unwrap());
    let footer_offset =
        u64::from_le_bytes(hdr[offsets_at + 8..offsets_at + 16].try_into().unwrap());
    Ok(Header {
        len,
        repeats,
        checksum,
        index_offset,
        footer_offset,
    })
}

/// Assemble a `TwoStageDb` from its parsed footer + screen index + backing store.
fn build_db(
    footer: Footer,
    header: &Header,
    screen_index: ScreenIndex,
    data: DenseData,
) -> TwoStageDb {
    TwoStageDb {
        c: footer.c,
        k: footer.k,
        screen_c: footer.screen_c,
        checksum: header.checksum,
        header_len: header.len,
        repeats: header.repeats,
        index_offset: header.index_offset,
        genomes: footer.genomes,
        screen_index,
        small_screen: None,
        data,
        cache: Mutex::new(FxHashMap::default()),
    }
}

/// Assemble a sharded database (see [`crate::sharded_db`]) from its main file's
/// footer and screen index, and its shards.
pub(crate) fn from_shards(
    footer: Footer,
    repeats: bool,
    screen_index: ScreenIndex,
    shards: crate::sharded_db::ShardSet,
) -> TwoStageDb {
    TwoStageDb {
        c: footer.c,
        k: footer.k,
        screen_c: footer.screen_c,
        checksum: None,
        header_len: 0,
        repeats,
        index_offset: 0,
        genomes: footer.genomes,
        screen_index,
        small_screen: None,
        data: DenseData::Sharded(Box::new(shards)),
        cache: Mutex::new(FxHashMap::default()),
    }
}

/// Parse the header + index + footer of a `.syl2db` already resident in `data`.
fn from_bytes(data: DenseData) -> io::Result<TwoStageDb> {
    let bytes = data.bytes();
    let header = parse_header(bytes)?;
    if header.index_offset > header.footer_offset || header.footer_offset as usize > bytes.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "two-stage database offsets out of range",
        ));
    }
    let footer: Footer = bincode::deserialize(&bytes[header.footer_offset as usize..])
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    let screen_index = ScreenIndex::read(
        &bytes[header.index_offset as usize..header.footer_offset as usize],
        footer.screen_c,
        footer.k,
    )?;
    Ok(build_db(footer, &header, screen_index, data))
}

/// Open a `.syl2db` from an in-memory reader (reads it all into memory).
pub fn open<R: Read>(mut r: R) -> io::Result<TwoStageDb> {
    let mut v = Vec::new();
    r.read_to_end(&mut v)?;
    from_bytes(DenseData::Owned(v))
}

impl TwoStageDb {
    pub fn len(&self) -> usize {
        self.genomes.len()
    }
    pub fn is_empty(&self) -> bool {
        self.genomes.is_empty()
    }

    /// Whether this is a `.syl3db`, storing every genome's repeated k-mers (which
    /// `profile --reassign em` requires).
    pub fn tracks_repeats(&self) -> bool {
        self.repeats
    }

    /// The file suffix of this database's format (`.syl2db` or `.syl3db`).
    pub fn format_suffix(&self) -> &'static str {
        if self.repeats {
            REPEAT_DB_SUFFIX
        } else {
            TWO_STAGE_DB_SUFFIX
        }
    }

    /// The on-disk format version, within its format (see [`TwoStageDb::format_suffix`]).
    pub fn version(&self) -> u8 {
        if self.repeats {
            VERSION_REPEATS
        } else if self.checksum.is_some() || self.is_sharded() {
            // A sharded database's blocks are in the layout of the version written here.
            VERSION
        } else {
            VERSION_NO_CHECKSUM
        }
    }

    /// Whether this database was opened from a sharded directory
    /// (`db-convert --sharded`) rather than a single file.
    pub fn is_sharded(&self) -> bool {
        matches!(self.data, DenseData::Sharded(_))
    }

    /// Source file name of genome `g` (for `--screen-dump` and diagnostics).
    pub fn genome_file_name(&self, g: u32) -> &str {
        &self.genomes[g as usize].file_name
    }

    /// The `n` smallest hashes of genome `g`'s dense block -- exactly the sparse set a
    /// `--min-sparse-kmers n` (`loosen`) build would have stored for it, since
    /// `read_hashes` returns the block in ascending order. Decodes only the
    /// `genome_kmers` part of the block, not the (longer) pseudotax one.
    pub fn dense_sparse_prefix(&self, g: u32, n: usize) -> io::Result<Vec<u64>> {
        let mut hashes = self.with_block(g, |bytes| {
            let mut cur = bytes;
            read_hashes(&mut cur)
        })?;
        hashes.truncate(n);
        Ok(hashes)
    }

    /// [`TwoStageDb::dense_sparse_prefix`] for each of `genomes`, in order, reading
    /// blocks that sit next to each other on disk in one go.
    ///
    /// The genomes this is called for at open time (the small ones) are scattered
    /// through a single-file database, but a sharded one keeps them all together (see
    /// [`crate::sharded_db`]), so there they come back in a few large sequential reads
    /// rather than one small read per genome -- which matters when there are millions
    /// of them and the shards sit on network storage.
    fn dense_sparse_prefixes(&self, genomes: &[u32], n: usize) -> io::Result<Vec<Vec<u64>>> {
        /// Most bytes one coalesced read spans (unless a single block is larger).
        const MAX_RUN_BYTES: u64 = 64 << 20;
        let mut order: Vec<(usize, u64, u64, usize)> = genomes
            .iter()
            .enumerate()
            .map(|(i, &g)| {
                let (file, start, end) = self.block_range(g);
                (file, start, end, i)
            })
            .collect();
        order.sort_unstable();
        // Runs of blocks that abut in the same file: (file, start, end, members), each
        // member being (start, end, index into `genomes`).
        type Run = (usize, u64, u64, Vec<(u64, u64, usize)>);
        let mut runs: Vec<Run> = Vec::new();
        for (file, start, end, i) in order {
            match runs.last_mut() {
                Some(run) if run.0 == file && run.2 == start && end - run.1 <= MAX_RUN_BYTES => {
                    run.2 = end;
                    run.3.push((start, end, i));
                }
                _ => runs.push((file, start, end, vec![(start, end, i)])),
            }
        }
        let decoded: Vec<Vec<(usize, Vec<u64>)>> = runs
            .par_iter()
            .map(|(file, run_start, run_end, members)| {
                let bytes = self.read_range(*file, *run_start, *run_end)?;
                members
                    .iter()
                    .map(|&(start, end, i)| {
                        let mut cur =
                            &bytes[(start - run_start) as usize..(end - run_start) as usize];
                        let mut hashes = read_hashes(&mut cur)?;
                        hashes.truncate(n);
                        Ok((i, hashes))
                    })
                    .collect::<io::Result<Vec<_>>>()
            })
            .collect::<io::Result<Vec<_>>>()?;
        let mut out: Vec<Vec<u64>> = vec![Vec::new(); genomes.len()];
        for (i, hashes) in decoded.into_iter().flatten() {
            out[i] = hashes;
        }
        Ok(out)
    }

    /// Build the reader-side small-genome screen (see [`SmallGenomeScreen`]): every
    /// genome with fewer than `floor` *stored* screen k-mers gets its `floor`
    /// smallest dense hashes read back and retained in memory. `floor` plays the part
    /// of a build's `--min-sparse-kmers`; 0 disables the screen.
    ///
    /// A retained set is a superset of whatever the stored index holds for that
    /// genome (both are value-ordered prefixes of its dense hashes), so on a database
    /// that was already built with a floor this changes nothing.
    pub fn enable_small_genome_screen(&mut self, floor: usize) -> io::Result<()> {
        if floor == 0 {
            self.small_screen = None;
            return Ok(());
        }
        let genome_ids: Vec<u32> = (0..self.len() as u32)
            .filter(|&g| (self.screen_index.sparse_count[g as usize] as usize) < floor)
            .collect();
        let per_genome = self.dense_sparse_prefixes(&genome_ids, floor)?;

        // Row offsets are u32, as everywhere else in this format. A large enough
        // `floor` on a large enough reference would wrap silently, so refuse.
        let total_kmers: usize = per_genome.iter().map(Vec::len).sum();
        if total_kmers > u32::MAX as usize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "--screen-small-genomes {} would retain {} k-mers across {} genomes, more \
                     than this index can address; use a smaller value",
                    floor,
                    total_kmers,
                    genome_ids.len()
                ),
            ));
        }
        let mut offsets: Vec<u32> = Vec::with_capacity(genome_ids.len() + 1);
        offsets.push(0);
        let mut hashes: Vec<u64> = Vec::with_capacity(total_kmers);
        let mut counts: FxHashMap<u32, u32> =
            FxHashMap::with_capacity_and_hasher(genome_ids.len(), Default::default());
        let mut densest_thresh = 0u64;
        for (&g, v) in genome_ids.iter().zip(&per_genome) {
            counts.insert(g, v.len() as u32);
            // `dense_sparse_prefix` returns the block in ascending order, so the
            // last hash is this genome's own (densest) screen threshold.
            if let Some(&last) = v.last() {
                densest_thresh = densest_thresh.max(last.saturating_add(1));
            }
            hashes.extend_from_slice(v);
            offsets.push(hashes.len() as u32);
        }
        self.small_screen = Some(SmallGenomeScreen {
            genome_ids,
            offsets,
            hashes,
            counts,
            densest_thresh,
        });
        Ok(())
    }

    /// Stage-1 screen k-mer count for genome `g` (the screen-ANI denominator), taking
    /// whichever screen actually covers it.
    #[inline]
    pub fn screen_kmers(&self, g: u32) -> u32 {
        if let Some(s) = &self.small_screen {
            if let Some(&c) = s.counts.get(&g) {
                return c;
            }
        }
        self.screen_index.sparse_count[g as usize]
    }

    /// The densest stage-1 screen rate anything in this database is screened at.
    /// Coarse-rate assumptions (e.g. scaling `-M` from the dense rate to the screen
    /// rate) must use this, not the footer's nominal `screen_c`, or they over-reject
    /// the genomes that needed a denser rate.
    pub fn effective_screen_c(&self) -> usize {
        let mut thresh = screen_threshold(self.screen_c);
        if let Some(s) = &self.small_screen {
            thresh = thresh.max(s.densest_thresh);
        }
        (u64::MAX / thresh.max(1)).max(1) as usize
    }

    /// Stage 1: matched coverage counts per genome, from the pooled index and, if
    /// enabled, the reader-side small-genome screen.
    pub fn screen(&self, sample: &SequencesSketch) -> FxHashMap<u32, Vec<u32>> {
        let mut hits = self.screen_index.gather_hits(sample);
        if let Some(s) = &self.small_screen {
            // The retained prefix is a superset of whatever the stored index holds
            // for these genomes, so it replaces (never adds to) their entry --
            // otherwise shared k-mers would be counted twice.
            let extra: Vec<(u32, Vec<u32>)> = (0..s.genome_ids.len())
                .into_par_iter()
                .filter_map(|i| {
                    let (lo, hi) = (s.offsets[i] as usize, s.offsets[i + 1] as usize);
                    let covs: Vec<u32> = s.hashes[lo..hi]
                        .iter()
                        .filter_map(|h| sample.kmer_counts.get(h).copied())
                        .filter(|&cnt| cnt != 0)
                        .collect();
                    if covs.is_empty() {
                        None
                    } else {
                        Some((s.genome_ids[i], covs))
                    }
                })
                .collect();
            for (g, covs) in extra {
                hits.insert(g, covs);
            }
        }
        hits
    }

    /// `(file_name, gn_size)` for every genome. Used by `profile --apply-unknown`
    /// to look up genome sizes without decoding any dense block.
    pub fn genome_sizes(&self) -> Vec<(&str, usize)> {
        self.genomes
            .iter()
            .map(|g| (g.file_name.as_str(), g.gn_size))
            .collect()
    }

    /// End offset of genome `g`'s region (start of the next genome's block, or
    /// the screen index for the last genome). Genomes are stored in ascending
    /// offset, and the index block immediately follows the last dense block.
    fn block_end(&self, g: u32) -> u64 {
        let gi = g as usize;
        if gi + 1 < self.genomes.len() {
            self.genomes[gi + 1].dense_offset
        } else {
            self.index_offset
        }
    }

    /// Run `f` on genome `g`'s whole on-disk region (`genome_kmers` block, the
    /// pseudotax flag, and the optional pseudotax block). For the file backing
    /// this is one positional read of just that region; for the owned backing it
    /// is a zero-copy slice. No shared cursor, so it is safe to call concurrently
    /// from many threads.
    fn with_block<T>(&self, g: u32, f: impl FnOnce(&[u8]) -> io::Result<T>) -> io::Result<T> {
        let start = self.genomes[g as usize].dense_offset as usize;
        match &self.data {
            DenseData::Owned(v) => f(&v[start..]),
            DenseData::File(_) | DenseData::Sharded(_) => {
                let (file, start, end) = self.block_range(g);
                f(&self.read_range(file, start, end)?)
            }
        }
    }

    /// Where genome `g`'s dense region lives: `(file, start, end)`, where `file` is
    /// the shard index of a sharded database and 0 otherwise. Unlike the
    /// `with_block` slice of the owned backing, `end` is exact.
    pub(crate) fn block_range(&self, g: u32) -> (usize, u64, u64) {
        match &self.data {
            DenseData::Sharded(s) => {
                let loc = &s.locs[g as usize];
                (loc.shard as usize, loc.offset, loc.offset + loc.len)
            }
            DenseData::File(_) | DenseData::Owned(_) => {
                (0, self.genomes[g as usize].dense_offset, self.block_end(g))
            }
        }
    }

    /// Bytes `start..end` of backing file `file` (see [`TwoStageDb::block_range`]).
    fn read_range(&self, file: usize, start: u64, end: u64) -> io::Result<Vec<u8>> {
        let read = |f: &File| -> io::Result<Vec<u8>> {
            let mut buf = vec![0u8; (end - start) as usize];
            f.read_exact_at(&mut buf, start)?;
            Ok(buf)
        };
        match &self.data {
            DenseData::Owned(v) => Ok(v[start as usize..end as usize].to_vec()),
            DenseData::File(f) => read(f),
            DenseData::Sharded(s) => read(&s.files[file]),
        }
    }

    /// Genome `g`'s dense region exactly as it sits on disk.
    pub(crate) fn raw_block(&self, g: u32) -> io::Result<Vec<u8>> {
        let (file, start, end) = self.block_range(g);
        self.read_range(file, start, end)
    }

    /// The footer as stored, with each genome's `dense_offset` replaced by `offsets`.
    pub(crate) fn footer_with_offsets(&self, offsets: &[u64]) -> Footer {
        Footer {
            c: self.c,
            k: self.k,
            screen_c: self.screen_c,
            genomes: self
                .genomes
                .iter()
                .zip(offsets)
                .map(|(m, &o)| GenomeMeta {
                    dense_offset: o,
                    ..m.clone()
                })
                .collect(),
        }
    }

    /// Decode genome `g`'s full dense `GenomeSketch` without touching the cache.
    /// Concurrent calls from different threads do not contend on any shared
    /// cursor (each does its own positional read). The two-stage pass-1 uses this
    /// to decode each survivor into a short-lived sketch, probe it, and drop it
    /// unless it passes -- so the discarded majority is never cached.
    pub fn decode_dense(&self, g: u32) -> io::Result<GenomeSketch> {
        let meta = &self.genomes[g as usize];
        let (genome_kmers, pseudotax, repeat_kmers) = self.with_block(g, |bytes| {
            let mut cur = bytes;
            let gk = read_hashes(&mut cur)?;
            let mut flag = [0u8; 1];
            cur.read_exact(&mut flag)?;
            let pt = if flag[0] != 0 {
                Some(read_hashes(&mut cur)?)
            } else {
                None
            };
            let rep = if self.repeats {
                Some(read_hashes(&mut cur)?)
            } else {
                None
            };
            Ok((gk, pt, rep))
        })?;
        Ok(GenomeSketch {
            genome_kmers,
            pseudotax_tracked_nonused_kmers: pseudotax,
            repeat_kmers,
            file_name: meta.file_name.clone(),
            first_contig_name: meta.first_contig_name.clone(),
            c: self.c,
            k: self.k,
            gn_size: meta.gn_size,
            min_spacing: meta.min_spacing,
        })
    }

    /// Metadata of genome `g`, as stored in the footer.
    pub fn genome_meta(&self, g: u32) -> &GenomeMeta {
        &self.genomes[g as usize]
    }

    /// Everything needed to copy genome `g` into another database: its dense region
    /// exactly as it sits on disk (so it is never re-encoded), plus its stage-1
    /// sparse k-mers.
    ///
    /// The sparse set has to be recovered by decoding the block, because the pooled
    /// `ScreenIndex` stores only the inverted k-mer → owners mapping and cannot hand
    /// the per-genome sparse sets back. One positional read serves both.
    ///
    /// It is recovered from the stored *count* rather than by re-subsampling at
    /// `screen_c`: a genome's sparse set is always the smallest `n` of its dense
    /// hashes (see [`select_sparse`]), and `n` is in the screen index, so this
    /// reproduces the original selection exactly — including for a small genome that
    /// was selected at a denser genome-specific rate, which re-subsampling at the
    /// database's screen rate would silently change.
    pub fn raw_block_and_sparse(&self, g: u32) -> io::Result<CopiedGenome> {
        let n_sparse = self.screen_index.sparse_count[g as usize] as usize;
        self.with_block(g, |bytes| {
            // The owned backing hands back everything from the block's start, so trim
            // to this genome's region; the file backing already reads exactly it.
            let len = match &self.data {
                DenseData::Owned(_) => {
                    (self.block_end(g) - self.genomes[g as usize].dense_offset) as usize
                }
                DenseData::File(_) | DenseData::Sharded(_) => bytes.len(),
            };
            let block = &bytes[..len];
            let mut cur = block;
            let gk = read_hashes(&mut cur)?;
            let (sparse, smallest_excluded) = smallest_n_and_next(&gk, n_sparse);
            Ok(CopiedGenome {
                block: block.to_vec(),
                sparse,
                smallest_excluded,
            })
        })
    }

    /// Re-hash the whole file and compare against the checksum in its header. This
    /// reads every byte, so it is on-demand (`weebill inspect`) rather than part of
    /// opening the database.
    ///
    /// `Ok(false)` means the file carries no checksum to check (an upstream sylph v2
    /// database), as opposed to `Ok(true)` for a verified one.
    ///
    /// A sharded database instead checks every one of its files against the size and
    /// checksum recorded for it in its `CONTENTS.json`.
    pub fn verify_checksum(&self) -> io::Result<bool> {
        if let DenseData::Sharded(s) = &self.data {
            s.verify()?;
            return Ok(true);
        }
        let Some(expected) = self.checksum else {
            return Ok(false);
        };
        let got = match &self.data {
            DenseData::Owned(v) => crate::checksum::hash_reader(&v[self.header_len as usize..])?,
            DenseData::File(file) => {
                let mut r = BufReader::with_capacity(1 << 20, file.try_clone()?);
                r.seek(SeekFrom::Start(self.header_len))?;
                crate::checksum::hash_reader(r)?
            }
            DenseData::Sharded(_) => unreachable!("verified above"),
        };
        if got != expected {
            return Err(crate::checksum::mismatch(
                "the two-stage database",
                expected,
                got,
            ));
        }
        Ok(true)
    }

    /// Decode genome `g`'s full dense `GenomeSketch`, caching it across calls.
    pub fn load_dense(&self, g: u32) -> io::Result<Arc<GenomeSketch>> {
        if let Some(a) = self.cache.lock().unwrap().get(&g) {
            return Ok(a.clone());
        }
        let sketch = Arc::new(self.decode_dense(g)?);
        self.cache.lock().unwrap().insert(g, sketch.clone());
        Ok(sketch)
    }
}

/// Open a `.syl2db` file from a path. Only the header + footer (the stage-1
/// sparse index) are read up front; dense blocks are read positionally on demand
/// during profiling, so opening is cheap and RSS stays low.
///
/// A directory is opened as a sharded database (`db-convert --sharded`; see
/// [`crate::sharded_db`]), which behaves identically once open.
pub fn open_file(path: &str) -> io::Result<TwoStageDb> {
    if Path::new(path).is_dir() {
        return crate::sharded_db::open_dir(Path::new(path));
    }
    let file = File::open(path)?;
    let mut hdr = [0u8; HEADER_LEN as usize];
    // A v2 (upstream sylph) database is 8 bytes shorter in the header, and could in
    // principle be a file of only HEADER_LEN_V2 bytes, so a short read is not fatal
    // here; `parse_header` rejects anything genuinely too short.
    let read = read_at_most(&file, &mut hdr, 0)?;
    let header = parse_header(&hdr[..read])?;
    let flen = file.metadata()?.len();
    if header.index_offset > header.footer_offset || header.footer_offset > flen {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "two-stage database offsets out of range",
        ));
    }
    let mut fbytes = vec![0u8; (flen - header.footer_offset) as usize];
    file.read_exact_at(&mut fbytes, header.footer_offset)?;
    let footer: Footer =
        bincode::deserialize(&fbytes).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    let mut ibytes = vec![0u8; (header.footer_offset - header.index_offset) as usize];
    file.read_exact_at(&mut ibytes, header.index_offset)?;
    let screen_index = ScreenIndex::read(&ibytes, footer.screen_c, footer.k)?;
    Ok(build_db(
        footer,
        &header,
        screen_index,
        DenseData::File(file),
    ))
}

/// Positional read of up to `buf.len()` bytes, returning how many were read.
fn read_at_most(file: &File, buf: &mut [u8], offset: u64) -> io::Result<usize> {
    let mut done = 0;
    while done < buf.len() {
        match file.read_at(&mut buf[done..], offset + done as u64)? {
            0 => break,
            n => done += n,
        }
    }
    Ok(done)
}

// --- CLI handler ------------------------------------------------------------

/// Load every genome sketch from a database, in either the legacy bincode
/// (`.syldb`) or compressed (`.syldbc`) encoding — detected by content, as
/// everywhere else, not by extension.
fn load_genome_sketches(path: &str) -> Vec<GenomeSketch> {
    let file = File::open(path).unwrap_or_else(|_| panic!("Could not open {}", path));
    let mut reader = BufReader::with_capacity(10_000_000, file);
    if crate::compress::peek_is_compressed(&mut reader).unwrap_or(false) {
        crate::compress::read_genome_sketches_compressed(&mut reader)
            .unwrap_or_else(|e| panic!("{} is not a valid compressed database sketch: {}", path, e))
    } else {
        bincode::deserialize_from(&mut reader)
            .unwrap_or_else(|_| panic!("{} is not a valid database sketch (.syldb/.syldbc)", path))
    }
}

pub fn run_db_convert(args: DbConvertArgs) {
    let level = if args.trace {
        log::LevelFilter::Trace
    } else if args.debug {
        log::LevelFilter::Debug
    } else {
        log::LevelFilter::Info
    };
    simple_logger::SimpleLogger::new()
        .with_level(level)
        .init()
        .unwrap();
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .ok();

    if let Some(size) = &args.sharded {
        crate::sharded_db::run_db_convert_sharded(&args, size);
        return;
    }

    let mut genome_files = args.genomes.clone();
    if let Some(list) = &args.list_genomes {
        let text = std::fs::read_to_string(list).unwrap_or_else(|e| {
            error!("Could not read genome list {}: {}. Exiting", list, e);
            std::process::exit(1);
        });
        genome_files.extend(
            text.lines()
                .map(str::trim)
                .filter(|l| !l.is_empty())
                .map(String::from),
        );
    }
    let mut transcriptome_files = args.transcriptomes.clone();
    if let Some(list) = &args.list_transcriptomes {
        let text = std::fs::read_to_string(list).unwrap_or_else(|e| {
            error!("Could not read transcriptome list {}: {}. Exiting", list, e);
            std::process::exit(1);
        });
        transcriptome_files.extend(
            text.lines()
                .map(str::trim)
                .filter(|l| !l.is_empty())
                .map(String::from),
        );
    }
    // Each FASTA input with how its repeated k-mers are treated.
    let fasta_inputs: Vec<(String, SeqKind)> = genome_files
        .into_iter()
        .map(|g| (g, SeqKind::Genome))
        .chain(
            transcriptome_files
                .into_iter()
                .map(|t| (t, SeqKind::Transcriptome)),
        )
        .collect();
    if args.files.is_empty() && fasta_inputs.is_empty() {
        error!(
            "No genomes supplied: give database sketches (*.syldb/*.syldbc) as arguments and/or FASTA files with -g/--gl/--transcriptomes/--tl. Exiting"
        );
        std::process::exit(1);
    }

    let mut sketches: Vec<GenomeSketch> = Vec::new();
    for f in &args.files {
        info!("Loading genome sketches from {}", f);
        sketches.extend(load_genome_sketches(f));
    }
    if !fasta_inputs.is_empty() {
        if args.k != 21 && args.k != 31 {
            error!("-k must be 21 or 31. Exiting");
            std::process::exit(1);
        }
        info!(
            "Sketching {} genome/transcriptome fasta(s) at -c {} -k {} --min-spacing {}",
            fasta_inputs.len(),
            args.c,
            args.k,
            args.min_spacing_kmer
        );
        let sketched: Vec<GenomeSketch> = fasta_inputs
            .par_iter()
            .filter_map(|(g, kind)| {
                crate::sketch::sketch_sequence_file(
                    args.c,
                    args.k,
                    g,
                    args.min_spacing_kmer,
                    true,
                    *kind,
                )
            })
            .collect();
        if sketched.len() < fasta_inputs.len() {
            warn!(
                "Only {} of {} genome/transcriptome fasta(s) could be sketched; the rest were skipped",
                sketched.len(),
                fasta_inputs.len()
            );
        }
        sketches.extend(sketched);
    }
    if sketches.is_empty() {
        error!("No genome sketches found in input; exiting");
        std::process::exit(1);
    }

    let c = sketches[0].c;
    let k = sketches[0].k;
    for s in &sketches {
        if s.c != c || s.k != k {
            error!("Input sketches have inconsistent -c/-k; exiting");
            std::process::exit(1);
        }
    }
    if sketches
        .iter()
        .any(|s| s.pseudotax_tracked_nonused_kmers.is_none())
    {
        error!(
            "Some input genomes were sketched with --disable-profiling (no profiling k-mers). \
             A two-stage database is for `profile`; re-sketch without --disable-profiling. Exiting"
        );
        std::process::exit(1);
    }
    if args.screen_c < c {
        error!(
            "--screen-c ({}) must be >= the database -c ({}); the screen can only be made sparser, never denser. Exiting",
            args.screen_c, c
        );
        std::process::exit(1);
    }
    if args.small_genome_screen == SmallGenomeMode::Loosen && args.min_sparse_kmers < 1 {
        error!(
            "--min-sparse-kmers must be >= 1 with --small-genome-screen loosen: a genome with \
             an empty stage-1 screen entry could never pass the screen. Exiting"
        );
        std::process::exit(1);
    }

    // The format follows the output suffix: `.syl3db` records repeats and so needs every
    // genome sketched from FASTA; anything else is a sylph-readable `.syl2db` (dropping any
    // repeats), with the suffix appended unless already there.
    let missing_repeats = sketches.iter().filter(|s| s.repeat_kmers.is_none()).count();
    let (out, repeats) = if args.output.ends_with(REPEAT_DB_SUFFIX) {
        if missing_repeats > 0 {
            error!(
                "A {} records every genome's repeated k-mers, but {} of {} genomes came from a \
                 .syldb, which does not; give them as FASTA (-g/--gl) instead, or write a {}. Exiting",
                REPEAT_DB_SUFFIX,
                missing_repeats,
                sketches.len(),
                TWO_STAGE_DB_SUFFIX
            );
            std::process::exit(1);
        }
        (args.output.clone(), true)
    } else if args.output.ends_with(TWO_STAGE_DB_SUFFIX) {
        (args.output.clone(), false)
    } else {
        (format!("{}{}", args.output, TWO_STAGE_DB_SUFFIX), false)
    };
    if let Some(parent) = Path::new(&out).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).ok();
        }
    }
    info!(
        "Converting {} genomes (dense -c {}, stage-1 screen -c {}, small-genome screen {}) -> {}",
        sketches.len(),
        c,
        args.screen_c,
        args.small_genome_screen,
        out
    );
    if repeats {
        let n: usize = sketches
            .iter()
            .map(|s| s.repeat_kmers.as_ref().map_or(0, Vec::len))
            .sum();
        info!(
            "Recording {} repeated k-mers across {} genomes in a {} (as `profile --reassign em` \
             requires; not readable by sylph)",
            n,
            sketches.len(),
            REPEAT_DB_SUFFIX
        );
    } else {
        info!(
            "Writing a {} (sylph-compatible, no repeated k-mers). `profile --reassign em` needs \
             a {} instead: build one from FASTA (-g/--gl) with an output name ending in {}.",
            TWO_STAGE_DB_SUFFIX, REPEAT_DB_SUFFIX, REPEAT_DB_SUFFIX
        );
    }
    let w =
        BufWriter::new(File::create(&out).unwrap_or_else(|_| panic!("Could not create {}", out)));
    let floor = args.small_genome_screen.sparse_floor(args.min_sparse_kmers);
    write_two_stage_db(w, &sketches, args.screen_c, floor, repeats)
        .unwrap_or_else(|e| panic!("Failed to write {}: {}", out, e));
    info!("Wrote two-stage database to {}", out);
}

/// Resolve the output path for `db-add`, appending the database's own suffix (`.syl2db`
/// or `.syl3db`) if absent. `None` if the output has the other format's suffix: `db-add`
/// keeps a database's format.
fn suffixed_output(output: &str, suffix: &str) -> Option<String> {
    let other = if suffix == REPEAT_DB_SUFFIX {
        TWO_STAGE_DB_SUFFIX
    } else {
        REPEAT_DB_SUFFIX
    };
    if output.ends_with(suffix) {
        Some(output.to_string())
    } else if output.ends_with(other) {
        None
    } else {
        Some(format!("{}{}", output, suffix))
    }
}

pub fn run_db_add(args: DbAddArgs) {
    let level = if args.trace {
        log::LevelFilter::Trace
    } else if args.debug {
        log::LevelFilter::Debug
    } else {
        log::LevelFilter::Info
    };
    simple_logger::SimpleLogger::new()
        .with_level(level)
        .init()
        .unwrap();
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .ok();

    if args.files.is_empty() && args.genomes.is_empty() && args.transcriptomes.is_empty() {
        error!(
            "No genomes to add: give database sketches (*.syldb/*.syldbc) as arguments and/or FASTA files with -g/--transcriptomes. Exiting"
        );
        std::process::exit(1);
    }

    // Open the existing database first (loading only its stage-1 index + footer), so
    // its -c/-k/--screen-c dictate what the new genomes must match and a bad
    // database is reported before anything is sketched or created.
    info!("Opening two-stage database {}", args.database);
    let db = open_file(&args.database).unwrap_or_else(|e| {
        error!("{} is not a valid two-stage database: {}", args.database, e);
        std::process::exit(1);
    });
    if db.is_sharded() && args.output.is_none() {
        error!(
            "{} is a sharded database, which db-add cannot grow in place. Give -o to write the \
             grown database as a single {} file, then re-shard that with db-convert --sharded. \
             Exiting",
            args.database,
            db.format_suffix()
        );
        std::process::exit(1);
    }
    if !args.no_verify {
        info!("Verifying {} before growing it...", args.database);
        let verified = db.verify_checksum().unwrap_or_else(|e| {
            error!("{}. Refusing to grow a corrupt database; exiting", e);
            std::process::exit(1);
        });
        if !verified {
            warn!(
                "{} was written by upstream sylph and carries no whole-file checksum, so it \
                 cannot be verified; growing it regardless. The database written here will \
                 carry one.",
                args.database
            );
        }
    }
    info!(
        "{} holds {} genomes (dense -c {}, -k {}, stage-1 screen -c {})",
        args.database,
        db.len(),
        db.c,
        db.k,
        db.screen_c
    );

    // Collect the new genomes: pre-sketched databases, plus any FASTAs sketched
    // here at the existing database's -c/-k (so they are directly comparable).
    let mut new_sketches: Vec<GenomeSketch> = Vec::new();
    for f in &args.files {
        info!("Loading genome sketches from {}", f);
        new_sketches.extend(load_genome_sketches(f));
    }
    // Each FASTA input with how its repeated k-mers are treated.
    let fasta_inputs: Vec<(&String, SeqKind)> = args
        .genomes
        .iter()
        .map(|g| (g, SeqKind::Genome))
        .chain(
            args.transcriptomes
                .iter()
                .map(|t| (t, SeqKind::Transcriptome)),
        )
        .collect();
    if !fasta_inputs.is_empty() {
        // Default the spacing to whatever the existing genomes used: a mismatch
        // changes which k-mers a genome contributes, so the added genomes would be
        // sketched on subtly different terms from the ones they are profiled against.
        let min_spacing = args.min_spacing_kmer.unwrap_or_else(|| {
            if db.is_empty() {
                30
            } else {
                db.genome_meta(0).min_spacing
            }
        });
        info!(
            "Sketching {} genome/transcriptome fasta(s) at -c {} -k {} --min-spacing {} (matching {})",
            fasta_inputs.len(),
            db.c,
            db.k,
            min_spacing,
            args.database
        );
        let sketched: Vec<GenomeSketch> = fasta_inputs
            .par_iter()
            .filter_map(|(g, kind)| {
                crate::sketch::sketch_sequence_file(db.c, db.k, g, min_spacing, true, *kind)
            })
            .collect();
        if sketched.len() < fasta_inputs.len() {
            warn!(
                "Only {} of {} genome/transcriptome fasta(s) could be sketched; the rest were skipped",
                sketched.len(),
                fasta_inputs.len()
            );
        }
        new_sketches.extend(sketched);
    }
    if new_sketches.is_empty() {
        error!("No genome sketches found in the inputs to add; exiting");
        std::process::exit(1);
    }

    // The new genomes must match the database exactly: FracMinHash lets a sketch be
    // made sparser but never denser, and a -c/-k mismatch would silently make the
    // added genomes' k-mers incomparable to the existing ones.
    for s in &new_sketches {
        if db.tracks_repeats() && s.repeat_kmers.is_none() {
            error!(
                "{} is a {}, which records every genome's repeated k-mers, but genome '{}' came \
                 from a .syldb, which does not; add it from its FASTA with -g. Exiting",
                args.database, REPEAT_DB_SUFFIX, s.file_name
            );
            std::process::exit(1);
        }
        if s.c != db.c || s.k != db.k {
            error!(
                "Genome '{}' was sketched with -c {} -k {}, but {} is -c {} -k {}; re-sketch the added genomes to match. Exiting",
                s.file_name, s.c, s.k, args.database, db.c, db.k
            );
            std::process::exit(1);
        }
        if s.pseudotax_tracked_nonused_kmers.is_none() {
            error!(
                "Genome '{}' was sketched with --disable-profiling (no profiling k-mers). A two-stage database is for `profile`; re-sketch without --disable-profiling. Exiting",
                s.file_name
            );
            std::process::exit(1);
        }
    }

    // A .syl2db identifies genomes by `file_name` (that is all a profile TSV
    // reports, and all the dense-sketch cache and --apply-unknown can key on), so a
    // duplicate name would make two genomes indistinguishable downstream.
    let mut existing: FxHashSet<&str> = FxHashSet::default();
    for g in 0..db.len() as u32 {
        existing.insert(db.genome_file_name(g));
    }
    let mut kept: Vec<GenomeSketch> = Vec::with_capacity(new_sketches.len());
    let mut seen_new: FxHashSet<String> = FxHashSet::default();
    let mut skipped = 0usize;
    for s in new_sketches {
        if existing.contains(s.file_name.as_str()) {
            if args.skip_existing {
                skipped += 1;
                continue;
            }
            error!(
                "Genome '{}' is already in {}. Pass --skip-existing to ignore genomes already present. Exiting",
                s.file_name, args.database
            );
            std::process::exit(1);
        }
        if !seen_new.insert(s.file_name.clone()) {
            error!(
                "Genome '{}' appears more than once in the genomes to add; each genome must be distinct. Exiting",
                s.file_name
            );
            std::process::exit(1);
        }
        kept.push(s);
    }
    if skipped > 0 {
        info!(
            "Skipping {} genome(s) already present in {}",
            skipped, args.database
        );
    }
    // Only reachable under --skip-existing (a duplicate is otherwise fatal above),
    // where the point is idempotence: re-running the same add is a no-op, not a
    // failure. An in-place run has nothing to do; an `-o` run still owes the caller
    // the output file, so it falls through and writes the copy.
    let new_sketches = kept;
    if new_sketches.is_empty() {
        if args.output.is_none() {
            info!(
                "Every genome given is already in {}; leaving it unchanged.",
                args.database
            );
            return;
        }
        info!(
            "Every genome given is already in {}; the output will be an unchanged copy of it.",
            args.database
        );
    }

    let out = match &args.output {
        Some(o) => suffixed_output(o, db.format_suffix()).unwrap_or_else(|| {
            error!(
                "{} is a {}, and db-add keeps a database's format, so the output must be a {} too \
                 (got {}). Exiting",
                args.database,
                db.format_suffix(),
                db.format_suffix(),
                o
            );
            std::process::exit(1);
        }),
        // Default is in-place: write a sibling temp file and rename over the
        // original only once it is complete, so an interrupted run cannot leave a
        // half-written database in place of a good one.
        None => args.database.clone(),
    };
    if let Some(parent) = Path::new(&out).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).ok();
        }
    }
    // Never truncate an existing output directly. Besides making replacement
    // atomic, this protects the source when `-o` is a hard link or symlink to it:
    // path canonicalization alone cannot identify hard links.
    let replace_existing = Path::new(&out).exists();
    let tmp = format!("{}.tmp{}", out, std::process::id());
    let write_path = if replace_existing {
        tmp.clone()
    } else {
        out.clone()
    };

    info!(
        "Adding {} genome(s) to {} existing -> {} ({} genomes total)",
        new_sketches.len(),
        db.len(),
        out,
        db.len() + new_sketches.len()
    );

    // Copy every existing dense block through verbatim (Golomb-Rice re-encoding
    // would be pure waste), then append the new ones. The stage-1 index cannot be
    // extended in place -- its MPHF is built over the pooled key set -- so it is
    // rebuilt from every genome's sparse k-mers, which is why the copied blocks are
    // still decoded on the way past.
    let result = (|| -> io::Result<()> {
        let replacement_permissions = if replace_existing {
            Some(std::fs::metadata(&out)?.permissions())
        } else {
            None
        };
        let file = File::create(&write_path)?;
        if let Some(permissions) = replacement_permissions {
            file.set_permissions(permissions)?;
        }
        let w = BufWriter::with_capacity(1 << 20, file);
        // The existing genomes' sparse sets are reproduced from their stored counts, so
        // the floor (if any) only applies to the genomes being added. The rate those are
        // selected at is set once the existing genomes have been copied through, to the
        // nominal rate recovered from them (see `nominal_screen_c`); the database's
        // recorded rate is only the fallback for a database that says nothing about its
        // nominal one.
        let floor = args
            .small_genome_screen
            .sparse_floor(args.min_sparse_kmers.max(1));
        // The copied blocks keep their layout, so the output keeps the input's version.
        let mut builder = DbBuilder::new(w, db.c, db.k, db.screen_c, floor, db.tracks_repeats())?;
        // Chunked so the reads/decodes of a chunk run in parallel while the writer
        // stays sequential (block order defines the footer offsets). Keeping at most
        // one decoded block per Rayon worker bounds transient dense-block memory by
        // the requested concurrency rather than an arbitrary genome count.
        let copy_chunk = rayon::current_num_threads().max(1);
        // Smallest hash any existing genome left out of its sparse set, which is what
        // pins down the rate they were selected at (see `nominal_screen_c`).
        let mut smallest_excluded: Option<u64> = None;
        for chunk_start in (0..db.len()).step_by(copy_chunk) {
            let chunk_end = (chunk_start + copy_chunk).min(db.len());
            let decoded: Vec<io::Result<CopiedGenome>> = (chunk_start..chunk_end)
                .into_par_iter()
                .map(|g| db.raw_block_and_sparse(g as u32))
                .collect();
            for (i, d) in decoded.into_iter().enumerate() {
                let copied = d?;
                let g = (chunk_start + i) as u32;
                builder.push_encoded(&copied.block, copied.sparse, db.genome_meta(g))?;
                if let Some(h) = copied.smallest_excluded {
                    smallest_excluded = Some(smallest_excluded.map_or(h, |m: u64| m.min(h)));
                }
            }
            info!("Copied {}/{} existing genomes", chunk_end, db.len());
        }
        let nominal_screen_c = nominal_screen_c(db.screen_c, smallest_excluded);
        if nominal_screen_c != db.screen_c {
            info!(
                "Selecting the added genomes' stage-1 screen k-mers at -c {}: {}'s recorded screen \
                 -c ({}) is denser than the rate its genomes were selected at, because the \
                 --min-sparse-kmers floor applied to at least one small genome.",
                nominal_screen_c, args.database, db.screen_c
            );
        }
        builder.set_screen_c(nominal_screen_c);
        for gs in &new_sketches {
            builder.push_sketch(gs)?;
        }
        builder.finish()
    })();
    if let Err(e) = result {
        let _ = std::fs::remove_file(&write_path);
        error!("Failed to write {}: {}. Exiting", write_path, e);
        std::process::exit(1);
    }
    if replace_existing {
        if let Err(e) = std::fs::rename(&tmp, &out) {
            let _ = std::fs::remove_file(&tmp);
            error!("Could not replace {} with the grown database: {}", out, e);
            std::process::exit(1);
        }
    }
    info!(
        "Wrote two-stage database with {} genomes to {}",
        db.len() + new_sketches.len(),
        out
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn roundtrip_hashes(input: &[u64]) {
        let mut expected = input.to_vec();
        expected.sort_unstable();
        let mut buf = Vec::new();
        write_hashes(&mut buf, input);
        let mut r = &buf[..];
        assert_eq!(read_hashes(&mut r).unwrap(), expected);
        assert!(r.is_empty(), "read_hashes left trailing bytes");
    }

    #[test]
    fn hashes_roundtrip_various() {
        roundtrip_hashes(&[]);
        roundtrip_hashes(&[0]);
        roundtrip_hashes(&[42]);
        roundtrip_hashes(&[5, 5, 5]); // duplicates -> zero gaps
        roundtrip_hashes(&[u64::MAX, 0, 1, u64::MAX / 2]);
        roundtrip_hashes(&[10, 9, 8, 7, 6, 5, 4, 3, 2, 1]);
        // many uniformly-spread hashes (the realistic FracMinHash case)
        let mut v = Vec::new();
        let mut x = 0xdead_beef_u64;
        for _ in 0..5000 {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            v.push(x >> 8); // keep them in a sub-range like a fracminhash threshold
        }
        roundtrip_hashes(&v);
    }

    /// `write_two_stage_db` patches its header at the end and so needs `Seek`; a
    /// bare `Vec<u8>` is not seekable, hence the cursor.
    fn write_db_to_vec(sketches: &[GenomeSketch], screen_c: usize) -> Vec<u8> {
        write_db_to_vec_min_sparse(sketches, screen_c, 1)
    }

    fn write_db_to_vec_min_sparse(
        sketches: &[GenomeSketch],
        screen_c: usize,
        min_sparse_kmers: usize,
    ) -> Vec<u8> {
        let mut cur = std::io::Cursor::new(Vec::new());
        write_two_stage_db(&mut cur, sketches, screen_c, min_sparse_kmers, false).unwrap();
        cur.into_inner()
    }

    fn write_syl3db_to_vec(sketches: &[GenomeSketch], screen_c: usize) -> Vec<u8> {
        let mut cur = std::io::Cursor::new(Vec::new());
        write_two_stage_db(&mut cur, sketches, screen_c, 1, true).unwrap();
        cur.into_inner()
    }

    fn gsketch(name: &str, kmers: Vec<u64>, pt: Option<Vec<u64>>) -> GenomeSketch {
        GenomeSketch {
            genome_kmers: kmers,
            pseudotax_tracked_nonused_kmers: pt,
            file_name: name.to_string(),
            first_contig_name: format!("{}_c1", name),
            c: 50,
            k: 31,
            gn_size: 12345,
            min_spacing: 30,
            repeat_kmers: None,
        }
    }

    /// A .syl3db (magic SY3D) gives every genome's repeats back on decode; a .syl2db
    /// written from the same sketches drops them, and its decoded sketches report the
    /// repeats as unknown. A genome without repeats cannot go into a .syl3db.
    #[test]
    fn repeat_kmers_roundtrip_and_version() {
        let mut g0 = gsketch("g0.fa", vec![1, 2, 3, 40], Some(vec![9]));
        g0.repeat_kmers = Some(vec![5, 77, 1_000_000_007]);
        let mut g1 = gsketch("g1.fa", vec![6, 7], Some(vec![]));
        g1.repeat_kmers = Some(vec![]);

        let bytes = write_syl3db_to_vec(&[g0.clone(), g1.clone()], 200);
        assert_eq!(&bytes[0..4], MAGIC_REPEATS);
        let db = open(std::io::Cursor::new(bytes)).unwrap();
        assert!(db.tracks_repeats());
        assert_eq!(db.version(), VERSION_REPEATS);
        assert_eq!(db.format_suffix(), REPEAT_DB_SUFFIX);
        let d0 = db.decode_dense(0).unwrap();
        assert_eq!(d0.repeat_kmers, Some(vec![5, 77, 1_000_000_007]));
        assert_eq!(d0.genome_kmers, vec![1, 2, 3, 40]);
        assert_eq!(d0.pseudotax_tracked_nonused_kmers, Some(vec![9]));
        assert_eq!(db.decode_dense(1).unwrap().repeat_kmers, Some(vec![]));
        assert!(db.verify_checksum().unwrap());

        let bytes = write_db_to_vec(&[g0.clone(), g1.clone()], 200);
        assert_eq!(&bytes[0..4], MAGIC);
        let db2 = open(std::io::Cursor::new(bytes)).unwrap();
        assert!(!db2.tracks_repeats());
        assert_eq!(db2.version(), VERSION);
        assert_eq!(db2.format_suffix(), TWO_STAGE_DB_SUFFIX);
        assert_eq!(db2.decode_dense(0).unwrap().repeat_kmers, None);
        assert_eq!(db2.decode_dense(0).unwrap().genome_kmers, vec![1, 2, 3, 40]);

        g1.repeat_kmers = None;
        let mut cur = std::io::Cursor::new(Vec::new());
        assert!(write_two_stage_db(&mut cur, &[g0, g1], 200, 1, true).is_err());
    }

    /// A .syl3db builder refuses a genome whose repeats are unknown rather than
    /// silently recording it as repeat-free.
    #[test]
    fn repeat_builder_rejects_unknown_repeats() {
        let mut cur = std::io::Cursor::new(Vec::new());
        let mut b = DbBuilder::new(&mut cur, 50, 31, 200, 1, true).unwrap();
        let err = b
            .push_sketch(&gsketch("g.fa", vec![1, 2], Some(vec![])))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    }

    #[test]
    fn db_write_open_load_roundtrip() {
        // screen_c = 200 (coarser than c = 50): the sparse subset keeps hashes
        // below u64::MAX/200.
        let thresh = u64::MAX / 200;
        let g0_kmers: Vec<u64> = vec![1, 2, 3, thresh - 1, thresh + 10, thresh * 3, 9_000_000_000];
        let g1_kmers: Vec<u64> = vec![7, thresh + 1, thresh * 2, 123_456_789_000];
        let sketches = vec![
            gsketch("g0.fa", g0_kmers.clone(), Some(vec![100, 200, 300])),
            gsketch("g1.fa", g1_kmers.clone(), Some(vec![])),
        ];

        let db = open(std::io::Cursor::new(write_db_to_vec(&sketches, 200))).unwrap();

        assert_eq!(db.c, 50);
        assert_eq!(db.k, 31);
        assert_eq!(db.screen_c, 200);
        assert_eq!(db.len(), 2);

        // stage-1 index: per-genome sparse count = fracminhash subset size at screen_c
        let expect_sparse = |ks: &[u64]| -> Vec<u64> {
            let mut v: Vec<u64> = ks.iter().copied().filter(|&h| h < thresh).collect();
            v.sort_unstable();
            v
        };
        assert_eq!(db.screen_c, 200);
        assert_eq!(
            db.screen_index.sparse_count[0] as usize,
            expect_sparse(&g0_kmers).len()
        );
        assert_eq!(
            db.screen_index.sparse_count[1] as usize,
            expect_sparse(&g1_kmers).len()
        );

        // stage-2 dense block reconstructs the exact genome k-mers + pseudotax
        let d0 = db.load_dense(0).unwrap();
        let mut got = d0.genome_kmers.clone();
        got.sort_unstable();
        let mut exp = g0_kmers.clone();
        exp.sort_unstable();
        assert_eq!(got, exp);
        assert_eq!(d0.c, 50);
        assert_eq!(d0.k, 31);
        assert_eq!(d0.gn_size, 12345);
        assert_eq!(d0.file_name, "g0.fa");
        assert_eq!(
            d0.pseudotax_tracked_nonused_kmers,
            Some(vec![100, 200, 300])
        );

        let d1 = db.load_dense(1).unwrap();
        let mut got1 = d1.genome_kmers.clone();
        got1.sort_unstable();
        let mut exp1 = g1_kmers.clone();
        exp1.sort_unstable();
        assert_eq!(got1, exp1);
        assert_eq!(d1.pseudotax_tracked_nonused_kmers, Some(vec![]));

        // second load hits the cache and returns the same data
        let d0b = db.load_dense(0).unwrap();
        assert_eq!(d0b.genome_kmers, d0.genome_kmers);
    }

    fn sample_from(counts: &[(u64, u32)]) -> SequencesSketch {
        let mut s = SequencesSketch::new(String::new(), 50, 31, false, None, 0.0);
        for &(h, c) in counts {
            s.kmer_counts.insert(h, c);
        }
        s
    }

    /// `gather_hits` must reproduce, per genome, the exact coverage multiset that
    /// the per-genome `get_stats` loop collects: intersection of the genome's
    /// sparse k-mers with the sample, with duplicate k-mers counted per
    /// occurrence and shared k-mers credited to every owner.
    #[test]
    fn screen_index_matches_per_genome_intersection() {
        let screen_c = 100usize;
        let thresh = screen_threshold(screen_c);
        // All below threshold so every k-mer is "sparse". g0 has a duplicate (5);
        // 5 and 9 are shared across genomes.
        let sparse = vec![
            vec![5u64, 5, 9, 11],  // g0: duplicate 5
            vec![9u64, 11, 20],    // g1
            vec![5u64, 30, 40, 9], // g2
        ];
        for v in &sparse {
            assert!(v.iter().all(|&h| h < thresh));
        }
        let idx = ScreenIndex::build(&sparse, screen_c, 31);
        assert_eq!(idx.sparse_count, vec![4u32, 3, 4]);

        // Sample: some matching k-mers (with counts), a zero-count k-mer (ignored),
        // a k-mer above threshold (ignored), and a foreign k-mer (no owner).
        let sample = sample_from(&[
            (5, 7),
            (9, 3),
            (11, 2),
            (40, 9),
            (99, 0),         // zero count -> ignored
            (thresh + 1, 5), // above screen threshold -> ignored
            (123456, 4),     // foreign -> no owner
        ]);

        let hits = idx.gather_hits(&sample);

        // Brute-force per-genome reference (mirrors get_stats winner_map=None).
        let mut expected: FxHashMap<u32, Vec<u32>> = FxHashMap::default();
        for (g, v) in sparse.iter().enumerate() {
            for &h in v {
                if h < thresh {
                    if let Some(&c) = sample.kmer_counts.get(&h) {
                        if c != 0 {
                            expected.entry(g as u32).or_default().push(c);
                        }
                    }
                }
            }
        }
        let norm = |m: &FxHashMap<u32, Vec<u32>>| -> Vec<(u32, Vec<u32>)> {
            let mut out: Vec<(u32, Vec<u32>)> = m
                .iter()
                .map(|(&g, v)| {
                    let mut v = v.clone();
                    v.sort_unstable();
                    (g, v)
                })
                .collect();
            out.sort();
            out
        };
        assert_eq!(norm(&hits), norm(&expected));
        // g0 sees 5 twice (duplicate) + 9 + 11 -> covs {7,7,3,2}
        let mut g0 = hits[&0].clone();
        g0.sort_unstable();
        assert_eq!(g0, vec![2, 3, 7, 7]);
    }

    /// Growing a database by copying existing dense blocks verbatim and appending a
    /// new one must produce exactly what writing all the sketches at once produces:
    /// same genome metadata, same decoded dense k-mers, and a stage-1 index that
    /// screens a sample identically (including for the appended genome).
    #[test]
    fn db_add_matches_building_all_at_once() {
        let screen_c = 200usize;
        let thresh = screen_threshold(screen_c);
        let g0 = vec![1u64, 2, thresh - 1, thresh + 10, 9_000_000_000];
        let g1 = vec![7u64, thresh + 1, 123_456_789_000];
        let g2 = vec![3u64, 5, thresh - 2, thresh * 4];
        let s0 = gsketch("g0.fa", g0.clone(), Some(vec![100, 200]));
        let s1 = gsketch("g1.fa", g1.clone(), Some(vec![]));
        let s2 = gsketch("g2.fa", g2.clone(), Some(vec![7, 8, 9]));

        // Two genomes, then grow by copying their blocks through and appending g2.
        let base = open(std::io::Cursor::new(write_db_to_vec(
            &[s0.clone(), s1.clone()],
            screen_c,
        )))
        .unwrap();
        let mut cur = std::io::Cursor::new(Vec::new());
        let mut builder =
            DbBuilder::new(&mut cur, base.c, base.k, base.screen_c, 1, false).unwrap();
        for g in 0..base.len() as u32 {
            let copied = base.raw_block_and_sparse(g).unwrap();
            builder
                .push_encoded(&copied.block, copied.sparse, base.genome_meta(g))
                .unwrap();
        }
        builder.push_sketch(&s2).unwrap();
        builder.finish().unwrap();
        let grown = open(std::io::Cursor::new(cur.into_inner())).unwrap();

        let all = open(std::io::Cursor::new(write_db_to_vec(
            &[s0, s1, s2],
            screen_c,
        )))
        .unwrap();

        assert_eq!(grown.len(), 3);
        assert_eq!(grown.c, all.c);
        assert_eq!(grown.k, all.k);
        assert_eq!(grown.screen_c, all.screen_c);
        for g in 0..3u32 {
            assert_eq!(grown.genome_meta(g), all.genome_meta(g));
            let a = grown.decode_dense(g).unwrap();
            let b = all.decode_dense(g).unwrap();
            assert_eq!(a, b, "dense block {} differs after db-add", g);
        }
        assert_eq!(
            grown.screen_index.sparse_count,
            all.screen_index.sparse_count
        );

        // The rebuilt stage-1 index must screen identically, including for the
        // appended genome's k-mers.
        let sample = sample_from(&[
            (1, 4),
            (2, 2),
            (3, 6),
            (5, 1),
            (7, 3),
            (thresh - 1, 5),
            (thresh - 2, 8),
        ]);
        let norm = |m: FxHashMap<u32, Vec<u32>>| -> Vec<(u32, Vec<u32>)> {
            let mut out: Vec<(u32, Vec<u32>)> = m
                .into_iter()
                .map(|(g, mut v)| {
                    v.sort_unstable();
                    (g, v)
                })
                .collect();
            out.sort();
            out
        };
        let from_grown = norm(grown.screen_index.gather_hits(&sample));
        assert_eq!(from_grown, norm(all.screen_index.gather_hits(&sample)));
        // g2 was the appended genome; it must be screened, not silently absent.
        assert!(
            from_grown.iter().any(|(g, _)| *g == 2),
            "appended genome missing from the rebuilt screen index"
        );
    }

    /// The index survives a serialize/parse round-trip through the file format.
    #[test]
    fn screen_index_roundtrips_through_db() {
        let thresh = u64::MAX / 200;
        let g0 = vec![5u64, 5, thresh - 1, thresh + 9]; // last is above screen thresh
        let g1 = vec![5u64, 7, thresh - 2];
        let sketches = vec![
            gsketch("g0.fa", g0.clone(), Some(vec![1])),
            gsketch("g1.fa", g1.clone(), Some(vec![2])),
        ];
        let db = open(std::io::Cursor::new(write_db_to_vec(&sketches, 200))).unwrap();

        let sample = sample_from(&[(5, 4), (7, 6), (thresh - 1, 1), (thresh - 2, 9)]);
        let hits = db.screen_index.gather_hits(&sample);
        // g0: 5 twice + (thresh-1) once -> {4,4,1}; g1: 5 + 7 + (thresh-2) -> {4,6,9}
        let mut g0h = hits[&0].clone();
        g0h.sort_unstable();
        assert_eq!(g0h, vec![1, 4, 4]);
        let mut g1h = hits[&1].clone();
        g1h.sort_unstable();
        assert_eq!(g1h, vec![4, 6, 9]);
    }

    /// Both header layouts are parsed, with the offsets read from the right place in
    /// each: upstream sylph's version 2 has no checksum field, so its offsets sit 8
    /// bytes earlier than in the version 3 written here.
    #[test]
    fn parses_both_header_versions() {
        let mut v3 = Vec::new();
        v3.extend_from_slice(MAGIC);
        v3.push(VERSION);
        v3.extend_from_slice(&0xdead_beef_u64.to_le_bytes()); // checksum
        v3.extend_from_slice(&111u64.to_le_bytes()); // index offset
        v3.extend_from_slice(&222u64.to_le_bytes()); // footer offset
        assert_eq!(v3.len(), HEADER_LEN as usize);
        let h = parse_header(&v3).unwrap();
        assert_eq!(h.len, HEADER_LEN);
        assert_eq!(h.checksum, Some(0xdead_beef));
        assert_eq!((h.index_offset, h.footer_offset), (111, 222));

        let mut v2 = Vec::new();
        v2.extend_from_slice(MAGIC);
        v2.push(VERSION_NO_CHECKSUM);
        v2.extend_from_slice(&111u64.to_le_bytes());
        v2.extend_from_slice(&222u64.to_le_bytes());
        assert_eq!(v2.len(), HEADER_LEN_V2 as usize);
        let h = parse_header(&v2).unwrap();
        assert_eq!(h.len, HEADER_LEN_V2);
        assert_eq!(h.checksum, None);
        assert_eq!((h.index_offset, h.footer_offset), (111, 222));
        // A v2 file is exactly HEADER_LEN_V2 long here, i.e. shorter than the buffer a
        // v3 read would fill; that must not be mistaken for truncation.
        assert!(parse_header(&v2[..v2.len() - 1]).is_err());

        assert!(!h.repeats);

        // A .syl3db has version 3's header layout under its own magic and versions.
        let mut syl3 = v3.clone();
        syl3[0..4].copy_from_slice(MAGIC_REPEATS);
        syl3[4] = VERSION_REPEATS;
        let h = parse_header(&syl3).unwrap();
        assert!(h.repeats);
        assert_eq!(h.len, HEADER_LEN);
        assert_eq!(h.checksum, Some(0xdead_beef));
        assert_eq!((h.index_offset, h.footer_offset), (111, 222));
        // .syl2db version numbers are not valid under the .syl3db magic, nor vice versa.
        let mut bad = syl3.clone();
        bad[4] = VERSION;
        assert!(parse_header(&bad).is_err());
        let mut bad = v3.clone();
        bad[4] = 4;
        assert!(parse_header(&bad).is_err());

        // Unknown version, and a v3 header cut short.
        let mut future = v3.clone();
        future[4] = VERSION + 1;
        assert!(parse_header(&future).is_err());
        assert!(parse_header(&v3[..HEADER_LEN as usize - 1]).is_err());
        assert!(parse_header(b"NOPE").is_err());
    }

    /// A genome too small to reach `--min-sparse-kmers` at the nominal `--screen-c`
    /// gets a denser, genome-specific screen rate, and the database-wide rate recorded
    /// in the file is loosened just enough that its k-mers are still matchable.
    #[test]
    fn small_genome_gets_denser_screen_rate() {
        let screen_c = 3000usize;
        let thresh = screen_threshold(screen_c);
        // A big genome with plenty of sparse k-mers, and a small one with none at all
        // at screen_c (every hash above the nominal threshold).
        let big: Vec<u64> = (0..60u64).map(|i| thresh / 2 + i).collect();
        let small: Vec<u64> = (0..10u64).map(|i| thresh * 7 + i * 13).collect();
        let sketches = vec![
            gsketch("big.fa", big.clone(), Some(vec![1])),
            gsketch("small.fa", small.clone(), Some(vec![2])),
        ];

        // Plain FracMinHash selection leaves the small genome with no screen k-mers at
        // all, i.e. invisible to the stage-1 screen however deeply it is covered.
        assert!(sparse_subset(&small, screen_c).is_empty());

        // With a floor of 5 it stores its 5 smallest k-mers, and the recorded screen
        // rate is denser so those k-mers pass `gather_hits`' threshold.
        let on = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &sketches, screen_c, 5,
        )))
        .unwrap();
        assert_eq!(on.screen_index.sparse_count[1], 5);
        assert!(
            on.screen_c < screen_c,
            "effective screen -c should have been densified, got {}",
            on.screen_c
        );
        // The big genome is unaffected: it clears the floor at the nominal rate, so it
        // keeps exactly its FracMinHash subset.
        assert_eq!(
            on.screen_index.sparse_count[0] as usize,
            sparse_subset(&big, screen_c).len()
        );
        let smallest_five = smallest_n(&small, 5);
        let hits = on
            .screen_index
            .gather_hits(&sample_from(&[(smallest_five[0], 4)]));
        assert_eq!(hits.get(&1).map(|v| v.as_slice()), Some(&[4u32][..]));
    }

    /// `db-add` must reproduce a densified genome's screen entry exactly. Its sparse
    /// set is recovered from the stored count, not by re-subsampling at the database's
    /// screen rate -- which, for a genome selected at a denser rate, would hand back a
    /// different set and change every genome's screen ANI denominator.
    #[test]
    fn db_add_preserves_densified_sparse_sets() {
        let screen_c = 3000usize;
        let thresh = screen_threshold(screen_c);
        let big: Vec<u64> = (0..60u64).map(|i| thresh / 2 + i).collect();
        let small: Vec<u64> = (0..10u64).map(|i| thresh * 7 + i * 13).collect();
        let s0 = gsketch("big.fa", big, Some(vec![1]));
        let s1 = gsketch("small.fa", small, Some(vec![2]));
        let s2 = gsketch(
            "extra.fa",
            (0..80u64).map(|i| thresh / 3 + i).collect(),
            None,
        );

        let base = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &[s0.clone(), s1.clone()],
            screen_c,
            5,
        )))
        .unwrap();
        let mut cur = std::io::Cursor::new(Vec::new());
        let mut builder =
            DbBuilder::new(&mut cur, base.c, base.k, base.screen_c, 5, false).unwrap();
        for g in 0..base.len() as u32 {
            let copied = base.raw_block_and_sparse(g).unwrap();
            builder
                .push_encoded(&copied.block, copied.sparse, base.genome_meta(g))
                .unwrap();
        }
        builder.push_sketch(&s2).unwrap();
        builder.finish().unwrap();
        let grown = open(std::io::Cursor::new(cur.into_inner())).unwrap();

        // The copied genomes keep exactly the screen entries they were built with.
        assert_eq!(
            &grown.screen_index.sparse_count[..2],
            &base.screen_index.sparse_count[..]
        );
        assert_eq!(grown.screen_c, base.screen_c);
        let sample = sample_from(&[(smallest_n(&s1.genome_kmers, 5)[0], 3)]);
        assert_eq!(
            grown.screen_index.gather_hits(&sample).get(&1),
            base.screen_index.gather_hits(&sample).get(&1)
        );
    }

    /// The nominal screen rate is recovered from the smallest excluded hash, and never
    /// reported denser than the rate recorded in the database.
    #[test]
    fn nominal_screen_c_recovers_the_build_rate() {
        // A genome selected at 3000 excludes hashes at or above the 3000 threshold, so
        // the smallest one it excluded pins the rate down to within integer rounding --
        // even when the database's recorded rate was densified to 400.
        let thresh = screen_threshold(3000);
        for recorded in [400usize, 3000] {
            let got = nominal_screen_c(recorded, Some(thresh));
            assert!(
                (2999..=3000).contains(&got),
                "recovered {} from recorded {}",
                got,
                recorded
            );
        }
        // A genome whose sparse set had to reach down past the nominal threshold (the
        // floor) only gives a weaker bound, and a database whose genomes excluded
        // nothing at all gives none: neither may report a rate denser than the recorded
        // one, which is known to be safe.
        assert_eq!(nominal_screen_c(400, Some(screen_threshold(100))), 400);
        assert_eq!(nominal_screen_c(400, None), 400);
        // Degenerate inputs must not divide by zero or return a rate of 0.
        assert_eq!(nominal_screen_c(1, Some(0)), u64::MAX as usize);
        assert_eq!(nominal_screen_c(1, Some(u64::MAX)), 1);
    }

    /// A small genome forces a database's *recorded* screen rate far denser than the
    /// `--screen-c` it was built with. Genomes added later must still be selected at that
    /// nominal rate: at the recorded rate they would contribute several times more
    /// stage-1 k-mers than a from-scratch `db-convert` of all the genomes would give
    /// them, inflating the screen index for good.
    #[test]
    fn db_add_selects_new_genomes_at_the_nominal_screen_rate() {
        let screen_c = 3000usize;
        let thresh = screen_threshold(screen_c);
        // big: 40 k-mers below the nominal threshold plus one just above it, so the
        // smallest hash it excludes sits immediately above that threshold.
        let mut big: Vec<u64> = (0..40u64).map(|i| thresh / 2 + i).collect();
        big.push(thresh);
        // small: nothing at all at the nominal rate, so the floor of 5 takes its 5
        // smallest k-mers and drags the recorded rate down with them.
        let small: Vec<u64> = (0..10u64).map(|i| thresh * 7 + i * 13).collect();
        // added: 25 k-mers below the nominal threshold, and 50 more between it and the
        // recorded (densified) rate's threshold -- the ones that must NOT be selected.
        let mut added: Vec<u64> = (0..25u64).map(|i| thresh / 3 + i).collect();
        added.extend((0..50u64).map(|i| thresh * 2 + i * 7));
        let s0 = gsketch("big.fa", big.clone(), Some(vec![1]));
        let s1 = gsketch("small.fa", small, Some(vec![2]));
        let s2 = gsketch("added.fa", added.clone(), Some(vec![3]));

        let base = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &[s0.clone(), s1.clone()],
            screen_c,
            5,
        )))
        .unwrap();
        assert!(
            base.screen_c < screen_c / 2,
            "test needs a database whose recorded rate was densified, got {}",
            base.screen_c
        );
        // At the recorded rate the added genome would contribute all 75 of its k-mers.
        assert_eq!(sparse_subset(&added, base.screen_c).len(), 75);

        // What `run_db_add` does: copy the existing blocks through with their stored
        // sparse sets, then select the new genome at the recovered nominal rate.
        let mut cur = std::io::Cursor::new(Vec::new());
        let mut builder =
            DbBuilder::new(&mut cur, base.c, base.k, base.screen_c, 5, false).unwrap();
        let mut smallest_excluded: Option<u64> = None;
        for g in 0..base.len() as u32 {
            let copied = base.raw_block_and_sparse(g).unwrap();
            builder
                .push_encoded(&copied.block, copied.sparse, base.genome_meta(g))
                .unwrap();
            if let Some(h) = copied.smallest_excluded {
                smallest_excluded = Some(smallest_excluded.map_or(h, |m: u64| m.min(h)));
            }
        }
        // `big` excluded exactly the hash at the nominal threshold.
        assert_eq!(smallest_excluded, Some(thresh));
        builder.set_screen_c(nominal_screen_c(base.screen_c, smallest_excluded));
        builder.push_sketch(&s2).unwrap();
        builder.finish().unwrap();
        let grown = open(std::io::Cursor::new(cur.into_inner())).unwrap();

        // Identical to converting all three genomes at the original --screen-c: same
        // screen entry for the added genome (25 k-mers, not 75), same recorded rate.
        let all = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &[s0, s1, s2],
            screen_c,
            5,
        )))
        .unwrap();
        assert_eq!(grown.screen_index.sparse_count[2], 25);
        assert_eq!(
            grown.screen_index.sparse_count,
            all.screen_index.sparse_count
        );
        assert_eq!(grown.screen_c, all.screen_c);
    }

    // --- reader-side small-genome screen ------------------------------------

    const MODE_SCREEN_C: usize = 3000;
    const FLOOR: usize = 50;

    /// One genome big enough to have plenty of k-mers at the nominal screen rate, and
    /// one so small that *all* of its k-mers sit above the nominal threshold (the
    /// viral/plasmid case that motivates the floor).
    fn big_and_tiny() -> (Vec<GenomeSketch>, Vec<u64>, Vec<u64>) {
        let nominal_thresh = screen_threshold(MODE_SCREEN_C);
        let dense_thresh = screen_threshold(50); // c=50, matching `gsketch`
        let big: Vec<u64> = (1..=100u64).map(|i| i * (nominal_thresh / 200)).collect();
        let step = (dense_thresh - nominal_thresh) / 100;
        let tiny: Vec<u64> = (0..40u64).map(|i| nominal_thresh + 1 + i * step).collect();
        assert!(big.iter().all(|&h| h < nominal_thresh));
        assert!(tiny.iter().all(|&h| h > nominal_thresh && h < dense_thresh));
        let sketches = vec![
            gsketch("big.fa", big.clone(), Some(vec![1])),
            gsketch("tiny.fa", tiny.clone(), Some(vec![2])),
        ];
        (sketches, big, tiny)
    }

    fn sorted_hits(hits: &FxHashMap<u32, Vec<u32>>) -> Vec<(u32, Vec<u32>)> {
        let mut out: Vec<(u32, Vec<u32>)> = hits
            .iter()
            .map(|(&g, v)| {
                let mut v = v.clone();
                v.sort_unstable();
                (g, v)
            })
            .collect();
        out.sort();
        out
    }

    /// `loosen` and `none` + the reader-side screen are different *storage* for the
    /// same stage-1 screen, so they must give the same per-genome k-mer counts and
    /// matched coverages. `none` on its own is the sensitivity loss they exist to
    /// avoid, so it must (and does) miss the tiny genome entirely.
    #[test]
    fn reader_screen_matches_loosen() {
        let (sketches, big, tiny) = big_and_tiny();
        let sample = sample_from(&[(big[0], 4), (tiny[0], 7), (tiny[39], 9)]);

        let loosen = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &sketches,
            MODE_SCREEN_C,
            SmallGenomeMode::Loosen.sparse_floor(FLOOR),
        )))
        .unwrap();
        let mut none = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &sketches,
            MODE_SCREEN_C,
            SmallGenomeMode::None.sparse_floor(FLOOR),
        )))
        .unwrap();

        // Without a floor the tiny genome has no screen k-mers at all and is
        // invisible, however much of it the sample contains.
        assert_eq!(none.screen_kmers(1), 0);
        assert!(none.screen(&sample).get(&1).is_none());
        assert_eq!(none.screen_c, MODE_SCREEN_C);

        none.enable_small_genome_screen(FLOOR).unwrap();
        let reader = none;

        for db in [&loosen, &reader] {
            assert_eq!(db.screen_kmers(0) as usize, big.len());
            assert_eq!(db.screen_kmers(1) as usize, tiny.len());
        }
        let expected = sorted_hits(&loosen.screen(&sample));
        assert_eq!(expected, vec![(0, vec![4]), (1, vec![7, 9])]);
        assert_eq!(sorted_hits(&reader.screen(&sample)), expected);

        // Only `loosen` pays for the tiny genome database-wide (the stored rate); both
        // report the same densest (effective) rate for downstream k-mer-count scaling.
        assert!(loosen.screen_c < MODE_SCREEN_C);
        assert_eq!(reader.screen_c, MODE_SCREEN_C);
        assert_eq!(reader.effective_screen_c(), loosen.effective_screen_c());
    }

    /// A `none` build is strictly smaller than a `loosen` one -- the extra keys are
    /// what widening the pooled index costs -- and ignores `--min-sparse-kmers`.
    #[test]
    fn none_mode_adds_no_keys_and_ignores_the_floor() {
        let (sketches, _, _) = big_and_tiny();
        let none = write_db_to_vec_min_sparse(&sketches, MODE_SCREEN_C, 0);
        let loosen = write_db_to_vec_min_sparse(&sketches, MODE_SCREEN_C, FLOOR);
        assert!(none.len() < loosen.len());
        assert_eq!(
            none,
            write_db_to_vec_min_sparse(
                &sketches,
                MODE_SCREEN_C,
                SmallGenomeMode::None.sparse_floor(500)
            )
        );
    }

    /// The reader reconstructs a genome's sparse prefix from its dense block: the `n`
    /// smallest hashes, which is exactly what a `loosen` build stores. Enabling it on
    /// a database that already densified must therefore change nothing.
    #[test]
    fn reader_screen_is_a_noop_on_a_loosened_database() {
        let (sketches, big, tiny) = big_and_tiny();
        let db = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &sketches,
            MODE_SCREEN_C,
            0,
        )))
        .unwrap();
        let mut expected: Vec<u64> = big.clone();
        expected.sort_unstable();
        expected.truncate(10);
        assert_eq!(db.dense_sparse_prefix(0, 10).unwrap(), expected);
        // Asking for more than the genome has yields all of it, sorted.
        assert_eq!(db.dense_sparse_prefix(1, 1000).unwrap(), tiny);

        let mut loosened = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &sketches,
            MODE_SCREEN_C,
            FLOOR,
        )))
        .unwrap();
        let sample = sample_from(&[(tiny[0], 7)]);
        let before = sorted_hits(&loosened.screen(&sample));
        let kmers_before = loosened.screen_kmers(1);
        let effective_before = loosened.effective_screen_c();
        loosened.enable_small_genome_screen(FLOOR).unwrap();
        // `big` already cleared the floor, so only the 40-k-mer `tiny` is picked up --
        // and its reconstructed set is the one already stored.
        let small = loosened.small_screen.as_ref().unwrap();
        assert_eq!(small.num_genomes(), 1);
        assert_eq!(small.num_kmers(), tiny.len());
        assert_eq!(loosened.screen_kmers(1), kmers_before);
        assert_eq!(loosened.effective_screen_c(), effective_before);
        assert_eq!(sorted_hits(&loosened.screen(&sample)), before);

        // A floor of 0 turns the reader off again.
        loosened.enable_small_genome_screen(0).unwrap();
        assert!(loosened.small_screen.is_none());
    }

    /// A database made only of genomes with no nominal screen k-mers must still build,
    /// open and screen (reader-side) rather than failing on an empty MPHF.
    #[test]
    fn database_of_only_small_genomes_builds_and_screens() {
        let (sketches, _, tiny) = big_and_tiny();
        let only_tiny = vec![sketches[1].clone()];
        let mut db = open(std::io::Cursor::new(write_db_to_vec_min_sparse(
            &only_tiny,
            MODE_SCREEN_C,
            0,
        )))
        .unwrap();
        assert_eq!(db.screen_kmers(0), 0);
        db.enable_small_genome_screen(FLOOR).unwrap();
        let hits = db.screen(&sample_from(&[(tiny[3], 6)]));
        assert_eq!(sorted_hits(&hits), vec![(0, vec![6])]);
    }
}
