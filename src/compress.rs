//! Compressed sketch (de)serialization.
//!
//! Sketches are sets of FracMinHash hash values: `u64`s drawn (approximately)
//! uniformly from `[0, u64::MAX / c)`. Stored naively (raw little-endian `u64`
//! per hash, as `bincode` does) they barely compress, because a set of uniform
//! integers is high entropy.
//!
//! This module stores the same information far more compactly by exploiting the
//! structure of the data:
//!   1. *Struct-of-arrays*: hashes and their multiplicities are written as two
//!      separate streams instead of interleaved pairs.
//!   2. *Sort + delta + Golomb–Rice*: each hash set is sorted and stored as the
//!      gaps between successive values. Because the hashes are uniform, the gaps
//!      are geometrically distributed, for which Golomb–Rice coding is
//!      near-optimal: each gap is split as `gap = (q << k) | r`, the quotient
//!      `q` is written in unary and the `k`-bit remainder `r` verbatim. The
//!      Rice parameter `k` is chosen per block to minimise the encoded size and
//!      stored in one byte. This reaches the information-theoretic entropy of
//!      the set without a separate generic-compression pass — which matters
//!      because that pass (gzip/DEFLATE) is both the slowest part of writing and
//!      buys nothing on an already near-random bitstream.
//!   3. Small per-hash multiplicities (read sketches only) are stored as
//!      varints in their own stream.
//!   4. The whole payload is wrapped in a zstd frame. The Rice bitstream is at
//!      entropy and passes through incompressibly, but the repetitive metadata
//!      (genome file names, contig names) and the count stream compress well,
//!      and zstd does this at very high throughput — unlike DEFLATE, it adds
//!      negligible time to writing.
//!
//! The on-disk container is a four-byte `SYLZ` magic, a version byte and a
//! sketch-type byte (all in plaintext, ahead of the zstd frame), followed by
//! the zstd-compressed payload. The magic makes the format self-describing and
//! detectable at read time independently of the file extension: a legacy
//! `bincode` file begins with a little-endian length, which could only equal
//! the `SYLZ` magic at ~1.5 billion entries — impossible for a FracMinHash
//! sketch — so the two formats never collide.
//!
//! ## Integrity
//!
//! The zstd frame carries a trailing XXH64 content checksum, so a truncated or
//! bit-rotted file is detected rather than silently decoded into a corrupt
//! sketch. zstd only validates that checksum once the frame's epilogue is
//! reached, which does not happen if the reader stops as soon as it has the
//! bytes it wants — so every reader here ends with [`finish_frame`], which
//! drains the decoder to EOF and thereby forces the check.

use crate::types::*;
use fxhash::FxHashMap;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};

const MAGIC: &[u8; 4] = b"SYLZ";
/// Bumped whenever the payload layout changes. Only this exact version is
/// readable — older files must be re-sketched.
const VERSION: u8 = 5;
const TYPE_GENOME_DB: u8 = 1;
const TYPE_SEQ_SAMPLE: u8 = 2;

/// zstd level for the outer frame. The Rice-coded hashes are already at entropy
/// and pass through incompressibly; the win is the repetitive metadata (genome
/// file names, contig names) and the read-sketch count stream. Level 3 (zstd's
/// default) captures essentially all of that at very high throughput.
const ZSTD_LEVEL: i32 = 3;

/// Returns `true` if the buffered reader is positioned at the start of a
/// compressed sylph sketch, without consuming any bytes.
///
/// Detection is by the four-byte `SYLZ` magic that prefixes the file. The
/// legacy `bincode` format begins with a little-endian length, which could only
/// match this signature at ~1.5 billion entries — far beyond any possible
/// FracMinHash sketch — so legacy sketches are never misclassified and always
/// fall back to the `bincode` reader.
pub fn peek_is_compressed<R: BufRead>(reader: &mut R) -> io::Result<bool> {
    let buf = reader.fill_buf()?;
    Ok(buf.len() >= MAGIC.len() && &buf[..MAGIC.len()] == MAGIC)
}

// --- bit I/O ----------------------------------------------------------------

/// MSB-first bit writer over a byte sink. Bits accumulate until whole bytes can
/// be flushed; `finish` pads the final partial byte with zero bits so that the
/// stream is byte-aligned and byte-oriented fields can follow.
struct BitWriter<'a, W: Write> {
    w: &'a mut W,
    acc: u128,
    nbits: u32,
}

impl<'a, W: Write> BitWriter<'a, W> {
    fn new(w: &'a mut W) -> Self {
        BitWriter {
            w,
            acc: 0,
            nbits: 0,
        }
    }

    #[inline]
    fn flush_bytes(&mut self) -> io::Result<()> {
        while self.nbits >= 8 {
            let byte = (self.acc >> (self.nbits - 8)) as u8;
            self.w.write_all(&[byte])?;
            self.nbits -= 8;
            self.acc &= (1u128 << self.nbits) - 1;
        }
        Ok(())
    }

    /// Write the low `n` bits of `val` (n <= 64).
    #[inline]
    fn write_bits(&mut self, val: u64, n: u32) -> io::Result<()> {
        if n == 0 {
            return Ok(());
        }
        let masked = if n >= 64 {
            val
        } else {
            val & ((1u64 << n) - 1)
        };
        self.acc = (self.acc << n) | masked as u128;
        self.nbits += n;
        self.flush_bytes()
    }

    #[inline]
    fn write_bit(&mut self, bit: u64) -> io::Result<()> {
        self.write_bits(bit & 1, 1)
    }

    /// Write `q` one-bits followed by a terminating zero-bit (unary code).
    #[inline]
    fn write_unary(&mut self, mut q: u64) -> io::Result<()> {
        while q >= 32 {
            self.write_bits(0xFFFF_FFFF, 32)?;
            q -= 32;
        }
        if q > 0 {
            self.write_bits((1u64 << q) - 1, q as u32)?;
        }
        self.write_bit(0)
    }

    /// Pad to the next byte boundary and flush.
    fn finish(mut self) -> io::Result<()> {
        if self.nbits > 0 {
            let pad = 8 - self.nbits;
            self.acc <<= pad;
            self.nbits += pad;
            self.flush_bytes()?;
        }
        Ok(())
    }
}

/// MSB-first bit reader that decodes straight out of a `BufRead`'s buffer.
///
/// Bits are held left-aligned in a 128-bit accumulator, so unary runs are read
/// with one `leading_ones` and fixed-width fields with one shift. Refills copy
/// up to 8 bytes at a time from the reader's buffer *without consuming them*;
/// bytes are only consumed (`BufRead::consume`) when the buffer is exhausted or
/// in [`BitReader::finish`], which hands back any whole bytes that were loaded
/// but not needed. The source therefore ends up positioned exactly after the
/// byte holding the last bit read (matching `BitWriter::finish`'s padding),
/// just as a reader taking one byte at a time would leave it.
struct BitReader<'a, R: BufRead> {
    r: &'a mut R,
    /// Unread bits, left-aligned (the next bit is bit 127); lower bits are zero.
    acc: u128,
    nbits: u32,
    /// Bytes of the reader's current buffer loaded into `acc` but not yet
    /// consumed from the reader.
    pending: usize,
}

impl<'a, R: BufRead> BitReader<'a, R> {
    fn new(r: &'a mut R) -> Self {
        BitReader {
            r,
            acc: 0,
            nbits: 0,
            pending: 0,
        }
    }

    /// Load more bytes into the accumulator (at least one, up to 120 bits held).
    ///
    /// Only called when the current read needs more bits than are held, so every
    /// bit already held will be used: consuming them from the reader when its
    /// buffer runs dry can never consume a byte the stream did not need.
    #[cold]
    #[inline(never)]
    fn refill_slow(&mut self) -> io::Result<()> {
        let avail = self.r.fill_buf()?.len() - self.pending;
        if avail == 0 {
            self.r.consume(self.pending);
            self.pending = 0;
            if self.r.fill_buf()?.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "Golomb-Rice bitstream truncated",
                ));
            }
        }
        self.refill_fast()
    }

    #[inline]
    fn refill_fast(&mut self) -> io::Result<()> {
        let buf = self.r.fill_buf()?;
        let rest = &buf[self.pending..];
        if rest.len() >= 8 && self.nbits <= 56 {
            let w = u64::from_be_bytes(rest[..8].try_into().unwrap());
            self.acc |= (w as u128) << (64 - self.nbits);
            self.nbits += 64;
            self.pending += 8;
        } else if rest.is_empty() {
            return self.refill_slow();
        } else {
            let mut i = 0;
            while i < rest.len() && self.nbits <= 112 {
                self.acc |= (rest[i] as u128) << (120 - self.nbits);
                self.nbits += 8;
                i += 1;
            }
            self.pending += i;
        }
        Ok(())
    }

    #[inline]
    fn skip(&mut self, n: u32) {
        // n <= nbits <= 128; a shift by 128 would overflow, so special-case it.
        self.acc = if n >= 128 { 0 } else { self.acc << n };
        self.nbits -= n;
    }

    /// Read `n` (<= 64) bits as an unsigned integer, MSB first.
    #[inline]
    fn read_bits(&mut self, n: u32) -> io::Result<u64> {
        debug_assert!(n <= 64);
        if n == 0 {
            return Ok(0);
        }
        while self.nbits < n {
            self.refill_fast()?;
        }
        let v = (self.acc >> (128 - n)) as u64;
        self.skip(n);
        Ok(v)
    }

    /// Read a unary-coded quotient (count of one-bits before the terminating
    /// zero). Decoding trusts the input: there is deliberately no length guard, so
    /// legitimately large quotients are fine (e.g. 4097 on SRR20217209 logan
    /// contigs). A corrupt/truncated stream can only loop until the underlying
    /// reader hits EOF — which errors — so there is no DoS, but the format is not
    /// hardened against deliberately malformed bitstreams.
    #[inline]
    fn read_unary(&mut self) -> io::Result<u64> {
        let mut q = 0u64;
        loop {
            if self.nbits == 0 {
                self.refill_fast()?;
            }
            // Bits below the held ones are zero, so this never counts past
            // `nbits`; equality means every held bit was a one.
            let ones = self.acc.leading_ones().min(self.nbits);
            q += ones as u64;
            if ones < self.nbits {
                self.skip(ones + 1);
                return Ok(q);
            }
            self.skip(ones);
        }
    }

    /// Discard the rest of the current byte and leave the reader positioned at
    /// the next byte boundary: whole bytes loaded but not needed are handed back
    /// by not consuming them.
    fn finish(self) {
        let unused_bytes = (self.nbits / 8) as usize;
        debug_assert!(unused_bytes <= self.pending);
        self.r.consume(self.pending - unused_bytes);
    }
}

// --- primitive encoders -----------------------------------------------------

pub(crate) fn write_uvarint<W: Write>(w: &mut W, mut x: u64) -> io::Result<()> {
    loop {
        let mut byte = (x & 0x7f) as u8;
        x >>= 7;
        if x != 0 {
            byte |= 0x80;
        }
        w.write_all(&[byte])?;
        if x == 0 {
            return Ok(());
        }
    }
}

pub(crate) fn read_uvarint<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut result: u64 = 0;
    let mut shift: u32 = 0;
    loop {
        let mut byte = [0u8; 1];
        r.read_exact(&mut byte)?;
        result |= ((byte[0] & 0x7f) as u64) << shift;
        if byte[0] & 0x80 == 0 {
            return Ok(result);
        }
        shift += 7;
        if shift >= 64 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "varint overflows u64",
            ));
        }
    }
}

pub(crate) fn write_string<W: Write>(w: &mut W, s: &str) -> io::Result<()> {
    write_uvarint(w, s.len() as u64)?;
    w.write_all(s.as_bytes())
}

pub(crate) fn read_string<R: Read>(r: &mut R) -> io::Result<String> {
    let len = read_uvarint(r)? as usize;
    let mut buf = vec![0u8; len];
    r.read_exact(&mut buf)?;
    String::from_utf8(buf).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

fn write_bool<W: Write>(w: &mut W, b: bool) -> io::Result<()> {
    w.write_all(&[b as u8])
}

fn read_bool<R: Read>(r: &mut R) -> io::Result<bool> {
    let mut byte = [0u8; 1];
    r.read_exact(&mut byte)?;
    Ok(byte[0] != 0)
}

fn write_f64<W: Write>(w: &mut W, x: f64) -> io::Result<()> {
    w.write_all(&x.to_le_bytes())
}

fn read_f64<R: Read>(r: &mut R) -> io::Result<f64> {
    let mut buf = [0u8; 8];
    r.read_exact(&mut buf)?;
    Ok(f64::from_le_bytes(buf))
}

#[inline]
fn floor_log2(x: u64) -> u32 {
    63 - x.leading_zeros()
}

/// Total number of bits the sorted block's gaps occupy for Rice parameter `k`.
fn rice_cost(sorted: &[u64], k: u32) -> u128 {
    let mut prev = 0u64;
    let mut bits: u128 = 0;
    for &h in sorted {
        let gap = h - prev;
        prev = h;
        bits += (gap >> k) as u128 + 1 + k as u128;
    }
    bits
}

/// Sort + delta + Golomb–Rice encode a list of hash values. Order is not
/// preserved (hash sets are order-independent for sylph's purposes); duplicates,
/// if any, are preserved as zero gaps. The block is byte-aligned on completion.
pub(crate) fn write_hashes<W: Write>(w: &mut W, hashes: &[u64]) -> io::Result<()> {
    write_uvarint(w, hashes.len() as u64)?;
    if hashes.is_empty() {
        return Ok(());
    }
    let mut sorted = hashes.to_vec();
    sorted.sort_unstable();

    // Choose the Rice parameter k. The mean gap ~ max/n; the optimum is near
    // floor(log2(mean)), so evaluate that and its neighbours and keep the best.
    let n = sorted.len() as u64;
    let max = *sorted.last().unwrap();
    let mean = (max / n).max(1);
    let k0 = floor_log2(mean);
    let mut best_k = k0;
    let mut best_cost = u128::MAX;
    for k in k0.saturating_sub(1)..=(k0 + 1).min(63) {
        let cost = rice_cost(&sorted, k);
        if cost < best_cost {
            best_cost = cost;
            best_k = k;
        }
    }
    w.write_all(&[best_k as u8])?;

    let mut bw = BitWriter::new(w);
    let mut prev = 0u64;
    for &h in &sorted {
        let gap = h - prev;
        prev = h;
        bw.write_unary(gap >> best_k)?;
        bw.write_bits(gap, best_k)?;
    }
    bw.finish()
}

pub(crate) fn read_hashes<R: BufRead>(r: &mut R) -> io::Result<Vec<u64>> {
    let n = read_uvarint(r)? as usize;
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut kbuf = [0u8; 1];
    r.read_exact(&mut kbuf)?;
    let k = kbuf[0] as u32;

    let mut br = BitReader::new(r);
    let mut out = Vec::with_capacity(n);
    let mut prev = 0u64;
    for _ in 0..n {
        let q = br.read_unary()?;
        let rem = br.read_bits(k)?;
        let gap = (q << k) | rem;
        prev = prev.wrapping_add(gap);
        out.push(prev);
    }
    br.finish();
    Ok(out)
}

// --- sketch encoders --------------------------------------------------------

fn write_header<W: Write>(w: &mut W, sketch_type: u8) -> io::Result<()> {
    w.write_all(MAGIC)?;
    w.write_all(&[VERSION, sketch_type])
}

fn read_and_check_header<R: Read>(r: &mut R, expected_type: u8) -> io::Result<()> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != MAGIC {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a compressed sylph sketch (bad magic)",
        ));
    }
    let mut meta = [0u8; 2];
    r.read_exact(&mut meta)?;
    if meta[0] != VERSION {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "compressed sketch is version {}, but only version {} is readable; re-sketch the input",
                meta[0], VERSION
            ),
        ));
    }
    if meta[1] != expected_type {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "compressed sketch is of an unexpected type",
        ));
    }
    Ok(())
}

/// Start a zstd frame that carries a trailing content checksum.
fn frame_encoder<W: Write>(inner: W) -> io::Result<zstd::stream::write::Encoder<'static, W>> {
    let mut enc = zstd::stream::write::Encoder::new(inner, ZSTD_LEVEL)?;
    enc.include_checksum(true)?;
    Ok(enc)
}

/// Read the decompressor to EOF once the payload has been parsed. zstd verifies
/// the frame's content checksum (and reports a truncated frame) only when the
/// epilogue is reached, so a reader that stops at the last byte it needs would
/// never see either error. Any bytes still to come are corruption in their own
/// right — the writers emit exactly the fields the readers consume.
fn finish_frame<R: Read>(mut r: R) -> io::Result<()> {
    let mut buf = [0u8; 4096];
    let mut trailing = 0usize;
    loop {
        match r.read(&mut buf)? {
            0 => break,
            n => trailing += n,
        }
    }
    if trailing > 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{} trailing bytes after the end of the sketch", trailing),
        ));
    }
    Ok(())
}

fn write_genome_sketch<W: Write>(w: &mut W, s: &GenomeSketch) -> io::Result<()> {
    write_string(w, &s.file_name)?;
    write_string(w, &s.first_contig_name)?;
    write_uvarint(w, s.c as u64)?;
    write_uvarint(w, s.k as u64)?;
    write_uvarint(w, s.gn_size as u64)?;
    write_uvarint(w, s.min_spacing as u64)?;
    write_hashes(w, &s.genome_kmers)?;
    match &s.pseudotax_tracked_nonused_kmers {
        Some(kmers) => {
            write_bool(w, true)?;
            write_hashes(w, kmers)?;
        }
        None => write_bool(w, false)?,
    }
    Ok(())
}

fn read_genome_sketch<R: BufRead>(r: &mut R) -> io::Result<GenomeSketch> {
    let file_name = read_string(r)?;
    let first_contig_name = read_string(r)?;
    let c = read_uvarint(r)? as usize;
    let k = read_uvarint(r)? as usize;
    let gn_size = read_uvarint(r)? as usize;
    let min_spacing = read_uvarint(r)? as usize;
    let genome_kmers = read_hashes(r)?;
    let pseudotax_tracked_nonused_kmers = if read_bool(r)? {
        Some(read_hashes(r)?)
    } else {
        None
    };
    Ok(GenomeSketch {
        genome_kmers,
        pseudotax_tracked_nonused_kmers,
        file_name,
        first_contig_name,
        c,
        k,
        gn_size,
        min_spacing,
        repeat_kmers: None,
    })
}

/// Write a database (a list of genome sketches) in the compressed format.
pub fn write_genome_sketches_compressed<W: Write>(
    mut inner: W,
    sketches: &[GenomeSketch],
) -> io::Result<()> {
    write_header(&mut inner, TYPE_GENOME_DB)?;
    let mut w = BufWriter::new(frame_encoder(inner)?);
    write_uvarint(&mut w, sketches.len() as u64)?;
    for s in sketches {
        write_genome_sketch(&mut w, s)?;
    }
    w.into_inner()
        .map_err(|e| io::Error::other(e.to_string()))?
        .finish()?;
    Ok(())
}

/// Read a database (a list of genome sketches) from the compressed format.
pub fn read_genome_sketches_compressed<R: Read>(mut inner: R) -> io::Result<Vec<GenomeSketch>> {
    read_and_check_header(&mut inner, TYPE_GENOME_DB)?;
    let mut r = BufReader::with_capacity(1 << 22, zstd::stream::read::Decoder::new(inner)?);
    let n = read_uvarint(&mut r)? as usize;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(read_genome_sketch(&mut r)?);
    }
    finish_frame(&mut r)?;
    Ok(out)
}

/// Stream a compressed genome database one sketch at a time, invoking `f` for
/// each. Lets callers process huge databases without holding every sketch in RAM.
pub fn stream_genome_sketches_compressed<R: Read, F: FnMut(GenomeSketch) -> io::Result<()>>(
    mut inner: R,
    mut f: F,
) -> io::Result<usize> {
    read_and_check_header(&mut inner, TYPE_GENOME_DB)?;
    let mut r = BufReader::with_capacity(1 << 22, zstd::stream::read::Decoder::new(inner)?);
    let n = read_uvarint(&mut r)? as usize;
    for _ in 0..n {
        let s = read_genome_sketch(&mut r)?;
        f(s)?;
    }
    finish_frame(&mut r)?;
    Ok(n)
}

/// Write a sample (read) sketch in the compressed format.
pub fn write_seq_sketch_compressed<W: Write>(inner: W, s: &SequencesSketch) -> io::Result<()> {
    write_seq_sketch_compressed_with_meta(inner, s, ReadSketchMeta::default())
}

/// Write a sample sketch with extra metadata used for sketch merging.
pub fn write_seq_sketch_compressed_with_meta<W: Write>(
    mut inner: W,
    s: &SequencesSketch,
    meta: ReadSketchMeta,
) -> io::Result<()> {
    write_header(&mut inner, TYPE_SEQ_SAMPLE)?;
    let mut w = BufWriter::new(frame_encoder(inner)?);
    write_uvarint(&mut w, s.c as u64)?;
    write_uvarint(&mut w, s.k as u64)?;
    write_string(&mut w, &s.file_name)?;
    match &s.sample_name {
        Some(name) => {
            write_bool(&mut w, true)?;
            write_string(&mut w, name)?;
        }
        None => write_bool(&mut w, false)?,
    }
    write_bool(&mut w, s.paired)?;
    write_f64(&mut w, s.mean_read_length)?;
    write_uvarint(&mut w, meta.num_reads)?;

    // Struct-of-arrays: Rice-coded sorted keys, then their counts as varints.
    let mut pairs: Vec<(u64, u32)> = s.kmer_counts.iter().map(|(&k, &v)| (k, v)).collect();
    pairs.sort_unstable_by_key(|p| p.0);
    let keys: Vec<u64> = pairs.iter().map(|p| p.0).collect();
    write_hashes(&mut w, &keys)?;
    for (_, count) in &pairs {
        write_uvarint(&mut w, *count as u64)?;
    }

    w.into_inner()
        .map_err(|e| io::Error::other(e.to_string()))?
        .finish()?;
    Ok(())
}

/// Read a sample (read) sketch from the compressed format.
pub fn read_seq_sketch_compressed<R: Read>(inner: R) -> io::Result<SequencesSketch> {
    read_seq_sketch_compressed_with_meta(inner).map(|(sketch, _)| sketch)
}

/// Read a sample sketch plus merge metadata from the compressed format.
pub fn read_seq_sketch_compressed_with_meta<R: Read>(
    mut inner: R,
) -> io::Result<(SequencesSketch, ReadSketchMeta)> {
    read_and_check_header(&mut inner, TYPE_SEQ_SAMPLE)?;
    let mut r = BufReader::with_capacity(1 << 22, zstd::stream::read::Decoder::new(inner)?);
    let c = read_uvarint(&mut r)? as usize;
    let k = read_uvarint(&mut r)? as usize;
    let file_name = read_string(&mut r)?;
    let sample_name = if read_bool(&mut r)? {
        Some(read_string(&mut r)?)
    } else {
        None
    };
    let paired = read_bool(&mut r)?;
    let mean_read_length = read_f64(&mut r)?;
    let meta = ReadSketchMeta {
        num_reads: read_uvarint(&mut r)?,
    };

    let keys = read_hashes(&mut r)?;
    let mut kmer_counts = FxHashMap::with_capacity_and_hasher(keys.len(), Default::default());
    for &key in &keys {
        let count = read_uvarint(&mut r)? as u32;
        kmer_counts.insert(key, count);
    }
    finish_frame(&mut r)?;

    Ok((
        SequencesSketch {
            kmer_counts,
            c,
            k,
            file_name,
            sample_name,
            paired,
            mean_read_length,
        },
        meta,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The original one-bit-per-call decoder, kept as a reference to check the
    /// word-level `BitReader` decodes identically and leaves the source at the
    /// same position.
    fn read_hashes_bitwise<R: Read>(r: &mut R) -> io::Result<Vec<u64>> {
        let n = read_uvarint(r)? as usize;
        if n == 0 {
            return Ok(Vec::new());
        }
        let mut kbuf = [0u8; 1];
        r.read_exact(&mut kbuf)?;
        let k = kbuf[0] as u32;
        let (mut cur, mut nleft) = (0u8, 0u32);
        let mut bit = |r: &mut R| -> io::Result<u64> {
            if nleft == 0 {
                let mut b = [0u8; 1];
                r.read_exact(&mut b)?;
                cur = b[0];
                nleft = 8;
            }
            nleft -= 1;
            Ok(((cur >> nleft) & 1) as u64)
        };
        let mut out = Vec::with_capacity(n);
        let mut prev = 0u64;
        for _ in 0..n {
            let mut q = 0u64;
            while bit(r)? == 1 {
                q += 1;
            }
            let mut rem = 0u64;
            for _ in 0..k {
                rem = (rem << 1) | bit(r)?;
            }
            prev = prev.wrapping_add((q << k) | rem);
            out.push(prev);
        }
        Ok(out)
    }

    /// Encode `hashes` followed by a trailer, decode with both readers, and check
    /// the values and that each reader stops exactly at the trailer.
    fn check_roundtrip(hashes: &[u64]) {
        let mut buf = Vec::new();
        write_hashes(&mut buf, hashes).unwrap();
        let trailer = [0xA5u8, 0x5A, 0xFF, 0x00];
        buf.extend_from_slice(&trailer);
        let mut expected = hashes.to_vec();
        expected.sort_unstable();

        let mut r = &buf[..];
        assert_eq!(read_hashes(&mut r).unwrap(), expected);
        assert_eq!(r, &trailer[..], "fast reader left source at wrong position");

        let mut r2 = &buf[..];
        assert_eq!(read_hashes_bitwise(&mut r2).unwrap(), expected);
        assert_eq!(r2, &trailer[..]);
    }

    #[test]
    fn test_read_hashes_random_densities() {
        let mut rng = fastrand::Rng::with_seed(42);
        // From near-full (k = 0..2) to very sparse (k ~ 60) sets.
        for &(n, max) in &[
            (1usize, u64::MAX),
            (2, 3),
            (100, 128),
            (1000, 1 << 12),
            (1000, 1 << 20),
            (5000, u64::MAX / 100),
            (20000, u64::MAX / 100),
            (3, u64::MAX),
            (50, u64::MAX),
        ] {
            let mut v: Vec<u64> = (0..n).map(|_| rng.u64(0..=max)).collect();
            v.sort_unstable();
            v.dedup();
            check_roundtrip(&v);
        }
    }

    #[test]
    fn test_read_hashes_edge_cases() {
        check_roundtrip(&[]);
        check_roundtrip(&[0]);
        check_roundtrip(&[u64::MAX]);
        check_roundtrip(&[u64::MAX - 1, u64::MAX]);
        // consecutive values: Rice parameter 0, all-unary stream
        check_roundtrip(&(0..1000).collect::<Vec<u64>>());
        // many tiny gaps then one huge one: a unary run of thousands of bits
        let mut v: Vec<u64> = (0..10_000).collect();
        v.push(1 << 40);
        check_roundtrip(&v);
    }

    #[test]
    fn test_read_hashes_back_to_back_blocks() {
        let mut rng = fastrand::Rng::with_seed(7);
        let blocks: Vec<Vec<u64>> = (0..20)
            .map(|i| {
                let mut v: Vec<u64> = (0..(i * 37 + 1)).map(|_| rng.u64(..)).collect();
                v.sort_unstable();
                v.dedup();
                v
            })
            .collect();
        let mut buf = Vec::new();
        for b in &blocks {
            write_hashes(&mut buf, b).unwrap();
        }
        let mut r = &buf[..];
        for b in &blocks {
            assert_eq!(&read_hashes(&mut r).unwrap(), b);
        }
        assert!(r.is_empty());
    }

    #[test]
    fn test_read_hashes_truncated_errors() {
        let v: Vec<u64> = (0..500u64).map(|i| i * 1_000_003).collect();
        let mut buf = Vec::new();
        write_hashes(&mut buf, &v).unwrap();
        for cut in [buf.len() - 1, buf.len() / 2, 3] {
            let mut r = &buf[..cut];
            assert!(read_hashes(&mut r).is_err(), "cut at {cut} should error");
        }
    }

    /// Small `BufReader` capacities force hashes, unary runs and remainders to
    /// straddle buffer refills; the reader must still decode identically and
    /// stop exactly at the trailer.
    #[test]
    fn test_read_hashes_small_bufreader_capacities() {
        let mut rng = fastrand::Rng::with_seed(11);
        let mut sets: Vec<Vec<u64>> = vec![(0..300).collect(), vec![u64::MAX - 1, u64::MAX]];
        let mut long_unary: Vec<u64> = (0..2000).collect();
        long_unary.push(1 << 40);
        sets.push(long_unary);
        for &(n, max) in &[
            (500usize, 1u64 << 16),
            (2000, u64::MAX / 100),
            (40, u64::MAX),
        ] {
            let mut v: Vec<u64> = (0..n).map(|_| rng.u64(0..=max)).collect();
            v.sort_unstable();
            v.dedup();
            sets.push(v);
        }
        let trailer = [0xA5u8, 0x5A, 0xFF, 0x00, 0x42];
        for v in &sets {
            // two blocks back to back, then a trailer
            let mut buf = Vec::new();
            write_hashes(&mut buf, v).unwrap();
            write_hashes(&mut buf, &v[..v.len() / 2]).unwrap();
            buf.extend_from_slice(&trailer);
            for cap in [1usize, 2, 3, 5, 7, 8, 9, 15, 16, 17, 64] {
                let mut r = BufReader::with_capacity(cap, &buf[..]);
                assert_eq!(&read_hashes(&mut r).unwrap(), v, "cap {cap}");
                assert_eq!(read_hashes(&mut r).unwrap(), &v[..v.len() / 2], "cap {cap}");
                let mut rest = Vec::new();
                r.read_to_end(&mut rest).unwrap();
                assert_eq!(rest, trailer, "cap {cap}: wrong position after block");
            }
        }
    }

    #[test]
    fn test_read_hashes_truncated_small_buffer_errors() {
        let v: Vec<u64> = (0..500u64).map(|i| i * 1_000_003).collect();
        let mut buf = Vec::new();
        write_hashes(&mut buf, &v).unwrap();
        for cap in [1usize, 3, 8] {
            let mut r = BufReader::with_capacity(cap, &buf[..buf.len() - 1]);
            assert!(read_hashes(&mut r).is_err(), "cap {cap} should error");
        }
    }
}
