//! Sharded two-stage databases: a `.syl2db`/`.syl3db` split into a directory of files,
//! none bigger than a chosen size (`db-convert --sharded 5G`).
//!
//! A large two-stage database is one big file, which does not fit well into a single
//! container image layer (Docker Hub and most registries cap layers, and huge layers
//! upload and pull poorly). A sharded database holds exactly the same data split
//! across several files, each of which can go in a layer of its own.
//!
//! ## Layout
//!
//! ```text
//! <dir>/
//!   CONTENTS.json             what is here: format, every file's size and XXH64
//!   main.bin                  stage-1 screen index, footer (per-genome metadata),
//!                             and where each genome's dense block is
//!   small_genomes.0000.bin    dense blocks of the small genomes, back to back
//!   dense.0000.bin            dense blocks of every other genome, back to back
//!   dense.0001.bin
//!   ...
//! ```
//!
//! `main.bin` is everything a database needs in memory once open:
//!
//! ```text
//! [4]  magic "SY2S"
//! [1]  version
//! [1]  repeats       (1: dense blocks are in the .syl3db layout, 0: .syl2db)
//! [8]  index_len     (u64 LE)
//! [8]  footer_len    (u64 LE)
//! [8]  locs_len      (u64 LE)
//! ScreenIndex                     (as in a .syl2db)
//! bincode(Footer)                 (as in a .syl2db; dense_offset is within the shard)
//! bincode(Vec<BlockLoc>)          (per genome: shard, offset, length)
//! ```
//!
//! The dense blocks are copied byte for byte out of the source database and genome
//! numbering is unchanged, so the screen index and footer are the source's own and
//! profiling gives identical results. Only where the blocks sit differs: each shard
//! holds whole blocks, as many as fit under the size limit.
//!
//! **Small genomes are kept together.** Genomes with fewer stage-1 screen k-mers
//! than the `profile --screen-small-genomes` default are screened reader-side, which
//! means reading back part of their dense blocks every time the database is opened.
//! In a single-file database those blocks are scattered among the large genomes';
//! here they all go first, into their own `small_genomes.*` shards, so opening reads
//! them in a few large sequential reads (see
//! [`crate::twostage_db::TwoStageDb::enable_small_genome_screen`]).
//!
//! **Integrity.** `CONTENTS.json` records every file's size, checked when the
//! database is opened (so a truncated shard is caught up front), and its XXH64,
//! checked by [`TwoStageDb::verify_checksum`] (`weebill inspect`). It is written
//! last, so a directory left by an interrupted conversion is not a database.

use crate::cmdline::DbConvertArgs;
use crate::constants::*;
use crate::twostage_db::{Footer, ScreenIndex, SmallGenomeMode, TwoStageDb};
use log::*;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

/// Name of the manifest that makes a directory a sharded database.
pub const CONTENTS_FILE: &str = "CONTENTS.json";
const MAIN_FILE: &str = "main.bin";
const MAIN_MAGIC: &[u8; 4] = b"SY2S";
const MAIN_VERSION: u8 = 1;
/// magic (4) + version (1) + repeats (1) + three section lengths (3 x 8)
const MAIN_HEADER_LEN: usize = 30;
/// `format` field of `CONTENTS.json`.
const FORMAT_NAME: &str = "weebill sharded two-stage database";
const FORMAT_VERSION: u32 = 1;

/// Where one genome's dense block is.
#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq)]
pub struct BlockLoc {
    /// Index into `CONTENTS.json`'s `shards`.
    pub shard: u32,
    pub offset: u64,
    pub len: u64,
}

/// One file of the database, as recorded in `CONTENTS.json`.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct FileEntry {
    /// File name within the database directory.
    pub file: String,
    pub size: u64,
    /// XXH64 of the whole file, as 16 hex digits.
    pub xxh64: String,
}

#[derive(Serialize, Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ShardKind {
    /// Dense blocks of genomes screened reader-side (see the module docs).
    SmallGenomes,
    Dense,
}

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct ShardEntry {
    #[serde(flatten)]
    pub file: FileEntry,
    pub kind: ShardKind,
    pub num_genomes: usize,
}

/// `CONTENTS.json`.
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct Contents {
    pub format: String,
    pub format_version: u32,
    /// Format of the database this was split from, and of its dense blocks
    /// (`.syl2db` or `.syl3db`).
    pub database_format: String,
    pub tracks_repeats: bool,
    pub c: usize,
    pub k: usize,
    pub screen_c: usize,
    pub num_genomes: usize,
    /// The `--sharded` limit it was written under: no file here is larger.
    pub max_file_size: u64,
    /// Genomes with fewer stage-1 screen k-mers than this are in the
    /// `small_genomes` shards.
    pub small_genome_floor: usize,
    pub main: FileEntry,
    pub shards: Vec<ShardEntry>,
}

/// The shard files of an open sharded database: the backing store of a
/// [`TwoStageDb`] opened from a directory.
pub struct ShardSet {
    dir: PathBuf,
    pub(crate) files: Vec<File>,
    pub(crate) locs: Vec<BlockLoc>,
    contents: Contents,
}

impl ShardSet {
    /// Check every file against the size and XXH64 recorded in `CONTENTS.json`.
    pub(crate) fn verify(&self) -> io::Result<()> {
        let entries = std::iter::once(&self.contents.main)
            .chain(self.contents.shards.iter().map(|s| &s.file));
        for e in entries {
            let path = self.dir.join(&e.file);
            let file = File::open(&path)?;
            let size = file.metadata()?.len();
            if size != e.size {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "{} is {} bytes, but {} records {}",
                        path.display(),
                        size,
                        CONTENTS_FILE,
                        e.size
                    ),
                ));
            }
            let got = crate::checksum::hash_reader(BufReader::with_capacity(1 << 20, file))?;
            let expected = parse_hex(&e.xxh64)?;
            if got != expected {
                return Err(crate::checksum::mismatch(
                    &path.display().to_string(),
                    expected,
                    got,
                ));
            }
        }
        Ok(())
    }
}

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn parse_hex(s: &str) -> io::Result<u64> {
    u64::from_str_radix(s, 16)
        .map_err(|_| invalid(format!("bad checksum '{}' in {}", s, CONTENTS_FILE)))
}

/// Whether `path` is a sharded database directory (one holding a `CONTENTS.json`).
pub fn is_sharded_dir(path: &str) -> bool {
    let p = Path::new(path);
    p.is_dir() && p.join(CONTENTS_FILE).is_file()
}

/// A file name from `CONTENTS.json`, refused unless it names a file directly inside
/// the database directory: a manifest must not be able to point a reader elsewhere.
fn checked_name(name: &str) -> io::Result<&str> {
    if name.is_empty() || name == "." || name == ".." || name.contains('/') || name.contains('\\') {
        return Err(invalid(format!(
            "{} names a file '{}' outside the database directory",
            CONTENTS_FILE, name
        )));
    }
    Ok(name)
}

/// Open a sharded database directory. Like opening a `.syl2db`, only the stage-1
/// index and metadata (`main.bin`) are read; dense blocks are read on demand.
pub fn open_dir(dir: &Path) -> io::Result<TwoStageDb> {
    let contents_path = dir.join(CONTENTS_FILE);
    let text = std::fs::read_to_string(&contents_path).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!(
                "{} is a directory but has no readable {} ({}), so it is not a sharded database",
                dir.display(),
                CONTENTS_FILE,
                e
            ),
        )
    })?;
    let contents: Contents = serde_json::from_str(&text)
        .map_err(|e| invalid(format!("{} is not valid: {}", contents_path.display(), e)))?;
    if contents.format != FORMAT_NAME {
        return Err(invalid(format!(
            "{} describes a '{}', not a {}",
            contents_path.display(),
            contents.format,
            FORMAT_NAME
        )));
    }
    if contents.format_version != FORMAT_VERSION {
        return Err(invalid(format!(
            "{} is sharded database version {}, but only version {} is readable; re-shard it \
             with db-convert --sharded",
            dir.display(),
            contents.format_version,
            FORMAT_VERSION
        )));
    }

    let main_path = dir.join(checked_name(&contents.main.file)?);
    let main = std::fs::read(&main_path)?;
    if main.len() as u64 != contents.main.size {
        return Err(invalid(format!(
            "{} is {} bytes, but {} records {}; the database is incomplete or corrupt",
            main_path.display(),
            main.len(),
            CONTENTS_FILE,
            contents.main.size
        )));
    }
    let (repeats, footer, screen_index, locs) =
        parse_main(&main).map_err(|e| invalid(format!("{}: {}", main_path.display(), e)))?;
    if repeats != contents.tracks_repeats {
        return Err(invalid(format!(
            "{} and {} disagree on whether repeats are recorded",
            main_path.display(),
            CONTENTS_FILE
        )));
    }
    let n = footer.genomes.len();
    if locs.len() != n || screen_index.num_genomes() != n || contents.num_genomes != n {
        return Err(invalid(format!(
            "{} is inconsistent: {} genomes in its metadata, {} in its screen index, {} block \
             locations, and {} in {}",
            dir.display(),
            n,
            screen_index.num_genomes(),
            locs.len(),
            contents.num_genomes,
            CONTENTS_FILE
        )));
    }

    let mut files = Vec::with_capacity(contents.shards.len());
    for s in &contents.shards {
        let path = dir.join(checked_name(&s.file.file)?);
        let file = File::open(&path)?;
        let size = file.metadata()?.len();
        if size != s.file.size {
            return Err(invalid(format!(
                "{} is {} bytes, but {} records {}; the database is incomplete or corrupt",
                path.display(),
                size,
                CONTENTS_FILE,
                s.file.size
            )));
        }
        files.push(file);
    }
    for (g, loc) in locs.iter().enumerate() {
        let in_range = contents
            .shards
            .get(loc.shard as usize)
            .zip(loc.offset.checked_add(loc.len))
            .is_some_and(|(s, end)| end <= s.file.size);
        if !in_range {
            return Err(invalid(format!(
                "{}: the dense block of genome {} lies outside its shard",
                dir.display(),
                g
            )));
        }
    }
    let shards = ShardSet {
        dir: dir.to_path_buf(),
        files,
        locs,
        contents,
    };
    Ok(crate::twostage_db::from_shards(
        footer,
        repeats,
        screen_index,
        shards,
    ))
}

type MainParts = (bool, Footer, ScreenIndex, Vec<BlockLoc>);

fn parse_main(main: &[u8]) -> io::Result<MainParts> {
    if main.len() < MAIN_HEADER_LEN || &main[0..4] != MAIN_MAGIC {
        return Err(invalid("not the main file of a sharded two-stage database"));
    }
    if main[4] != MAIN_VERSION {
        return Err(invalid(format!(
            "main file version {}, but only {} is readable",
            main[4], MAIN_VERSION
        )));
    }
    let repeats = match main[5] {
        0 => false,
        1 => true,
        x => return Err(invalid(format!("bad repeats flag {}", x))),
    };
    let len_at = |i: usize| u64::from_le_bytes(main[6 + 8 * i..14 + 8 * i].try_into().unwrap());
    let (index_len, footer_len, locs_len) = (len_at(0), len_at(1), len_at(2));
    let total = (MAIN_HEADER_LEN as u64)
        .checked_add(index_len)
        .and_then(|t| t.checked_add(footer_len))
        .and_then(|t| t.checked_add(locs_len));
    if total != Some(main.len() as u64) {
        return Err(invalid("section lengths do not add up to the file size"));
    }
    let index_end = MAIN_HEADER_LEN + index_len as usize;
    let footer_end = index_end + footer_len as usize;
    let footer: Footer =
        bincode::deserialize(&main[index_end..footer_end]).map_err(|e| invalid(e.to_string()))?;
    let screen_index =
        ScreenIndex::read(&main[MAIN_HEADER_LEN..index_end], footer.screen_c, footer.k)?;
    let locs: Vec<BlockLoc> =
        bincode::deserialize(&main[footer_end..]).map_err(|e| invalid(e.to_string()))?;
    Ok((repeats, footer, screen_index, locs))
}

fn build_main(
    repeats: bool,
    screen_index: &ScreenIndex,
    footer: &Footer,
    locs: &[BlockLoc],
) -> io::Result<Vec<u8>> {
    let mut index = Vec::new();
    screen_index.write_to_vec(&mut index)?;
    let footer = bincode::serialize(footer).map_err(io::Error::other)?;
    let locs = bincode::serialize(locs).map_err(io::Error::other)?;
    let mut out = Vec::with_capacity(MAIN_HEADER_LEN + index.len() + footer.len() + locs.len());
    out.extend_from_slice(MAIN_MAGIC);
    out.push(MAIN_VERSION);
    out.push(repeats as u8);
    for len in [index.len(), footer.len(), locs.len()] {
        out.extend_from_slice(&(len as u64).to_le_bytes());
    }
    out.extend_from_slice(&index);
    out.extend_from_slice(&footer);
    out.extend_from_slice(&locs);
    Ok(out)
}

// --- writing ----------------------------------------------------------------

/// Parse a file size such as `5G`, `500M`, `1.5GiB` or `1000000`. Units are binary
/// (K = 1024 bytes, M = 1024 K, ...), as for `split -b`; a trailing `B` or `iB` is
/// allowed and ignored.
pub fn parse_size(s: &str) -> Result<u64, String> {
    let t = s.trim();
    let lower = t.to_ascii_lowercase();
    let stripped = lower
        .strip_suffix("ib")
        .or_else(|| lower.strip_suffix('b'))
        .unwrap_or(&lower);
    let (num, mult) = match stripped.chars().last() {
        Some('k') => (&stripped[..stripped.len() - 1], 1u64 << 10),
        Some('m') => (&stripped[..stripped.len() - 1], 1u64 << 20),
        Some('g') => (&stripped[..stripped.len() - 1], 1u64 << 30),
        Some('t') => (&stripped[..stripped.len() - 1], 1u64 << 40),
        _ => (stripped, 1u64),
    };
    let bad = || {
        format!(
            "'{}' is not a file size; give e.g. 5G, 500M or a number of bytes",
            s
        )
    };
    let num = num.trim();
    let bytes = if let Ok(n) = num.parse::<u64>() {
        n.checked_mul(mult).ok_or_else(bad)?
    } else {
        let f: f64 = num.parse().map_err(|_| bad())?;
        if !f.is_finite() || f < 0. || f * mult as f64 >= u64::MAX as f64 {
            return Err(bad());
        }
        (f * mult as f64).floor() as u64
    };
    if bytes == 0 {
        return Err(format!(
            "the --sharded file size must be above zero (got '{}')",
            s
        ));
    }
    Ok(bytes)
}

struct PlannedShard {
    kind: ShardKind,
    name: String,
    /// Genomes in the order their blocks are written.
    genomes: Vec<u32>,
    size: u64,
}

struct Plan {
    shards: Vec<PlannedShard>,
    locs: Vec<BlockLoc>,
}

/// Why a database cannot be split under the requested limit.
#[derive(Debug, PartialEq)]
enum PlanError {
    /// Genome `.0`'s dense block alone is `.1` bytes.
    BlockTooBig(u32, u64),
}

/// Pack the dense blocks (`block_lens`, by genome) into shards of at most `max`
/// bytes: the `small` genomes first, into their own shards, then the rest, each in
/// genome order and each shard filled until the next block would not fit.
fn plan_shards(block_lens: &[u64], small: &[bool], max: u64) -> Result<Plan, PlanError> {
    let mut shards: Vec<PlannedShard> = Vec::new();
    let mut locs = vec![
        BlockLoc {
            shard: 0,
            offset: 0,
            len: 0
        };
        block_lens.len()
    ];
    for kind in [ShardKind::SmallGenomes, ShardKind::Dense] {
        let mut current: Option<PlannedShard> = None;
        let mut n_of_kind = 0usize;
        for (g, &len) in block_lens.iter().enumerate() {
            if small[g] != (kind == ShardKind::SmallGenomes) {
                continue;
            }
            if len > max {
                return Err(PlanError::BlockTooBig(g as u32, len));
            }
            if current.as_ref().is_some_and(|s| s.size + len > max) {
                shards.push(current.take().unwrap());
            }
            let shard = current.get_or_insert_with(|| {
                let prefix = match kind {
                    ShardKind::SmallGenomes => "small_genomes",
                    ShardKind::Dense => "dense",
                };
                n_of_kind += 1;
                PlannedShard {
                    kind,
                    name: format!("{}.{:04}.bin", prefix, n_of_kind - 1),
                    genomes: Vec::new(),
                    size: 0,
                }
            });
            locs[g] = BlockLoc {
                shard: shards.len() as u32,
                offset: shard.size,
                len,
            };
            shard.genomes.push(g as u32);
            shard.size += len;
        }
        shards.extend(current);
    }
    Ok(Plan { shards, locs })
}

/// Write `file` atomically-ish: to a temporary name, renamed into place once complete.
fn write_whole(path: &Path, bytes: &[u8]) -> io::Result<()> {
    let tmp = path.with_extension(format!("tmp{}", std::process::id()));
    std::fs::write(&tmp, bytes)?;
    std::fs::rename(&tmp, path)
}

fn hex(h: u64) -> String {
    format!("{:016x}", h)
}

/// Split `db` into a sharded database in `out_dir` (which must not exist yet, or be
/// empty), no file larger than `max_file_size`. Everything that could make that
/// impossible is checked before anything is written.
pub fn write_sharded(
    db: &TwoStageDb,
    out_dir: &Path,
    max_file_size: u64,
    small_genome_floor: usize,
) -> io::Result<Contents> {
    let n = db.len();
    let block_lens: Vec<u64> = (0..n as u32)
        .map(|g| {
            let (_, start, end) = db.block_range(g);
            end - start
        })
        .collect();
    let small: Vec<bool> = (0..n)
        .map(|g| (db.screen_index.sparse_count[g] as usize) < small_genome_floor)
        .collect();
    let plan = plan_shards(&block_lens, &small, max_file_size).map_err(|e| match e {
        PlanError::BlockTooBig(g, len) => io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "genome '{}' alone has a {}-byte dense block, larger than the {}-byte limit; \
                 a genome's block cannot be split across files, so give a larger --sharded size",
                db.genome_file_name(g),
                len,
                max_file_size
            ),
        ),
    })?;
    let offsets: Vec<u64> = plan.locs.iter().map(|l| l.offset).collect();
    let main = build_main(
        db.tracks_repeats(),
        &db.screen_index,
        &db.footer_with_offsets(&offsets),
        &plan.locs,
    )?;
    if main.len() as u64 > max_file_size {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "the stage-1 screen index and genome metadata ({}) come to {} bytes, larger \
                 than the {}-byte limit, and cannot be split; give a larger --sharded size",
                MAIN_FILE,
                main.len(),
                max_file_size
            ),
        ));
    }

    match std::fs::read_dir(out_dir) {
        Ok(mut entries) => {
            if entries.next().is_some() {
                return Err(io::Error::new(
                    io::ErrorKind::AlreadyExists,
                    format!(
                        "output directory {} already exists and is not empty",
                        out_dir.display()
                    ),
                ));
            }
        }
        Err(e) if e.kind() == io::ErrorKind::NotFound => std::fs::create_dir_all(out_dir)?,
        Err(e) => {
            return Err(io::Error::new(
                e.kind(),
                format!(
                    "cannot use {} as the output directory: {}",
                    out_dir.display(),
                    e
                ),
            ))
        }
    }

    let result = (|| -> io::Result<Contents> {
        let mut shard_entries = Vec::with_capacity(plan.shards.len());
        // Read a chunk of blocks in parallel, then write them out in order.
        let chunk = (rayon::current_num_threads() * 4).max(1);
        for (i, shard) in plan.shards.iter().enumerate() {
            let path = out_dir.join(&shard.name);
            let mut w = crate::checksum::HashingWriter::new(BufWriter::with_capacity(
                1 << 20,
                File::create(&path)?,
            ));
            for gs in shard.genomes.chunks(chunk) {
                let blocks: Vec<Vec<u8>> = gs
                    .par_iter()
                    .map(|&g| db.raw_block(g))
                    .collect::<io::Result<_>>()?;
                for b in &blocks {
                    w.write_all(b)?;
                }
            }
            let (mut inner, digest) = w.finish();
            inner.flush()?;
            inner.into_inner().map_err(|e| e.into_error())?.sync_all()?;
            let size = std::fs::metadata(&path)?.len();
            if size != shard.size {
                return Err(io::Error::other(format!(
                    "{} came out at {} bytes, expected {}",
                    path.display(),
                    size,
                    shard.size
                )));
            }
            info!(
                "Wrote {} ({} genomes, {} bytes) [{}/{}]",
                path.display(),
                shard.genomes.len(),
                size,
                i + 1,
                plan.shards.len()
            );
            shard_entries.push(ShardEntry {
                file: FileEntry {
                    file: shard.name.clone(),
                    size,
                    xxh64: hex(digest),
                },
                kind: shard.kind,
                num_genomes: shard.genomes.len(),
            });
        }

        write_whole(&out_dir.join(MAIN_FILE), &main)?;
        let contents = Contents {
            format: FORMAT_NAME.to_string(),
            format_version: FORMAT_VERSION,
            database_format: db.format_suffix().to_string(),
            tracks_repeats: db.tracks_repeats(),
            c: db.c,
            k: db.k,
            screen_c: db.screen_c,
            num_genomes: n,
            max_file_size,
            small_genome_floor,
            main: FileEntry {
                file: MAIN_FILE.to_string(),
                size: main.len() as u64,
                xxh64: hex(crate::checksum::hash_reader(&main[..])?),
            },
            shards: shard_entries,
        };
        let mut json = serde_json::to_string_pretty(&contents).map_err(io::Error::other)?;
        json.push('\n');
        if json.len() as u64 > max_file_size {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!(
                    "{} would be {} bytes, larger than the {}-byte limit; give a larger \
                     --sharded size",
                    CONTENTS_FILE,
                    json.len(),
                    max_file_size
                ),
            ));
        }
        // Last, so that until everything else is in place this is not a database.
        write_whole(&out_dir.join(CONTENTS_FILE), json.as_bytes())?;
        Ok(contents)
    })();
    if result.is_err() {
        // Remove only what this run wrote: the directory was empty or absent.
        for name in plan
            .shards
            .iter()
            .map(|s| s.name.as_str())
            .chain([MAIN_FILE, CONTENTS_FILE])
        {
            let _ = std::fs::remove_file(out_dir.join(name));
        }
        let _ = std::fs::remove_dir(out_dir);
    }
    result
}

/// `db-convert --sharded`: split an existing `.syl2db`/`.syl3db` into a directory.
pub fn run_db_convert_sharded(args: &DbConvertArgs, size: &str) {
    let croak = |msg: String| -> ! {
        error!("{}. Exiting", msg);
        std::process::exit(1);
    };
    let max_file_size = parse_size(size).unwrap_or_else(|e| croak(e));
    if !args.genomes.is_empty()
        || args.list_genomes.is_some()
        || !args.transcriptomes.is_empty()
        || args.list_transcriptomes.is_some()
    {
        croak(format!(
            "--sharded splits an existing {} or {} into files; it does not take genomes \
             (-g/--gl/--transcriptomes/--tl). Build the database with db-convert first, then shard it",
            TWO_STAGE_DB_SUFFIX, REPEAT_DB_SUFFIX
        ));
    }
    let input = match args.files.as_slice() {
        [one] => one,
        _ => croak(format!(
            "--sharded needs exactly one input database ({} or {}), got {}",
            TWO_STAGE_DB_SUFFIX,
            REPEAT_DB_SUFFIX,
            args.files.len()
        )),
    };
    if !(input.ends_with(TWO_STAGE_DB_SUFFIX) || input.ends_with(REPEAT_DB_SUFFIX))
        || !Path::new(input).is_file()
    {
        croak(format!(
            "--sharded needs a {} (or {}) file as input, not {}; to shard a .syldb or FASTA \
             genomes, db-convert them to a {} first",
            TWO_STAGE_DB_SUFFIX, REPEAT_DB_SUFFIX, input, TWO_STAGE_DB_SUFFIX
        ));
    }
    // The rest of db-convert's options shape how a database is built, and this one is
    // already built. Say so rather than silently dropping them.
    let ignored: Vec<&str> = [
        (args.screen_c != SCREEN_C_DEFAULT, "--screen-c"),
        (
            args.small_genome_screen != SmallGenomeMode::Profile,
            "--small-genome-screen",
        ),
        (
            args.min_sparse_kmers != SPARSE_TARGET_MIN_DEFAULT,
            "--min-sparse-kmers",
        ),
    ]
    .into_iter()
    .filter_map(|(set, name)| set.then_some(name))
    .collect();
    if !ignored.is_empty() {
        warn!(
            "Ignoring {} with --sharded: the database is copied as it was built",
            ignored.join(", ")
        );
    }

    let db = crate::twostage_db::open_file(input).unwrap_or_else(|e| {
        croak(format!(
            "{} is not a valid two-stage database: {}",
            input, e
        ))
    });
    info!("Verifying {} before sharding it...", input);
    match db.verify_checksum() {
        Ok(true) => {}
        Ok(false) => warn!(
            "{} was written by upstream sylph and carries no whole-file checksum, so it cannot \
             be verified; sharding it regardless. The shards written here carry checksums.",
            input
        ),
        Err(e) => croak(format!("{}. Refusing to shard a corrupt database", e)),
    }
    let out = Path::new(&args.output);
    info!(
        "Sharding {} ({} genomes) into {}, no file over {} bytes",
        input,
        db.len(),
        out.display(),
        max_file_size
    );
    let contents = write_sharded(&db, out, max_file_size, SPARSE_TARGET_MIN_DEFAULT)
        .unwrap_or_else(|e| croak(format!("Cannot shard {}: {}", input, e)));
    let n_small: usize = contents
        .shards
        .iter()
        .filter(|s| s.kind == ShardKind::SmallGenomes)
        .map(|s| s.num_genomes)
        .sum();
    info!(
        "Wrote sharded database {}: {} plus {} shard(s), {} of the {} genomes in the small-genome \
         shard(s). Give the directory to `profile` as you would a {}.",
        out.display(),
        MAIN_FILE,
        contents.shards.len(),
        n_small,
        contents.num_genomes,
        db.format_suffix()
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::GenomeSketch;

    /// A fresh, empty-to-be scratch directory for one test.
    fn scratch(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("weebill_sharded_{}_{}", name, std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    /// Genome `i` with `n` dense k-mers (and a few repeats and pseudotax k-mers).
    fn genome(i: u64, n: u64) -> GenomeSketch {
        let step = u64::MAX / (n + 1);
        let mut kmers: Vec<u64> = (1..=n).map(|j| j * step + i).collect();
        kmers.sort_unstable();
        GenomeSketch {
            genome_kmers: kmers,
            pseudotax_tracked_nonused_kmers: Some(vec![i + 7, i + 1000]),
            repeat_kmers: Some(vec![i + 3]),
            file_name: format!("g{}.fa", i),
            first_contig_name: format!("contig{}", i),
            c: 1,
            k: 31,
            gn_size: n as usize,
            min_spacing: 30,
        }
    }

    /// Big and small genomes interleaved, written as a single-file database.
    fn source_db(repeats: bool, screen_c: usize) -> (Vec<GenomeSketch>, TwoStageDb) {
        let sketches: Vec<GenomeSketch> = (0..8)
            .map(|i| genome(i, if i % 3 == 1 { 20 } else { 3000 }))
            .collect();
        let mut cur = std::io::Cursor::new(Vec::new());
        crate::twostage_db::write_two_stage_db(&mut cur, &sketches, screen_c, 0, repeats).unwrap();
        let db = crate::twostage_db::open(&cur.into_inner()[..]).unwrap();
        (sketches, db)
    }

    #[test]
    fn sharded_roundtrip_matches_source() {
        for repeats in [false, true] {
            let (sketches, src) = source_db(repeats, 10);
            let dir = scratch(&format!("roundtrip_{}", repeats));
            let biggest = (0..src.len() as u32)
                .map(|g| {
                    let (_, s, e) = src.block_range(g);
                    e - s
                })
                .max()
                .unwrap();
            // Room for three big blocks per shard, so the five need two shards.
            let limit = biggest * 3;
            let contents = write_sharded(&src, &dir, limit, 50).unwrap();
            assert!(contents.shards.len() > 2);
            assert_eq!(contents.shards[0].kind, ShardKind::SmallGenomes);
            assert_eq!(contents.shards[0].num_genomes, 3);
            for entry in std::fs::read_dir(&dir).unwrap() {
                assert!(entry.unwrap().metadata().unwrap().len() <= limit);
            }

            let db = open_dir(&dir).unwrap();
            assert!(db.is_sharded());
            assert!(db.verify_checksum().unwrap());
            assert_eq!(db.tracks_repeats(), repeats);
            assert_eq!(db.format_suffix(), src.format_suffix());
            assert_eq!((db.c, db.k, db.screen_c), (src.c, src.k, src.screen_c));
            assert_eq!(db.len(), sketches.len());
            assert_eq!(db.screen_index.sparse_count, src.screen_index.sparse_count);
            for g in 0..db.len() as u32 {
                assert_eq!(db.raw_block(g).unwrap(), src.raw_block(g).unwrap());
                let mut expected = sketches[g as usize].clone();
                if !repeats {
                    expected.repeat_kmers = None;
                }
                assert_eq!(db.decode_dense(g).unwrap(), expected);
            }

            // The reader-side small-genome screen comes out the same, read in bulk.
            let (mut a, mut b) = (src, db);
            a.enable_small_genome_screen(50).unwrap();
            b.enable_small_genome_screen(50).unwrap();
            let (sa, sb) = (a.small_screen.unwrap(), b.small_screen.unwrap());
            assert_eq!(sa.genome_ids, sb.genome_ids);
            assert_eq!(sa.offsets, sb.offsets);
            assert_eq!(sa.hashes, sb.hashes);
            assert_eq!(sa.num_genomes(), 3);
            std::fs::remove_dir_all(&dir).unwrap();
        }
    }

    #[test]
    fn refuses_impossible_limits_before_writing() {
        // Every k-mer in the screen index, so it outweighs any genome's block.
        let (_, src) = source_db(false, 1);
        // A big genome's block does not fit.
        let dir = scratch("too_small_for_block");
        let err = write_sharded(&src, &dir, 100, 50).unwrap_err();
        assert!(err.to_string().contains("dense block"), "{}", err);
        assert!(!dir.exists(), "nothing should be written");

        // Every block fits, but the main file does not.
        let (_, s, e) = src.block_range(0);
        let biggest = e - s;
        let main_len = {
            let offsets = vec![0; src.len()];
            let locs = vec![
                BlockLoc {
                    shard: 0,
                    offset: 0,
                    len: 0
                };
                src.len()
            ];
            build_main(
                false,
                &src.screen_index,
                &src.footer_with_offsets(&offsets),
                &locs,
            )
            .unwrap()
            .len() as u64
        };
        assert!(
            main_len > biggest,
            "test needs a main file bigger than any block"
        );
        let dir = scratch("too_small_for_main");
        let err = write_sharded(&src, &dir, biggest, 50).unwrap_err();
        assert!(err.to_string().contains(MAIN_FILE), "{}", err);
        assert!(!dir.exists(), "nothing should be written");
    }

    #[test]
    fn refuses_a_non_empty_output_directory() {
        let (_, src) = source_db(false, 10);
        let dir = scratch("non_empty");
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("keep.txt"), b"x").unwrap();
        let err = write_sharded(&src, &dir, 1 << 30, 50).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(std::fs::read(dir.join("keep.txt")).unwrap(), b"x");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parses_sizes() {
        assert_eq!(parse_size("5G"), Ok(5 << 30));
        assert_eq!(parse_size("5g"), Ok(5 << 30));
        assert_eq!(parse_size("5GB"), Ok(5 << 30));
        assert_eq!(parse_size("5GiB"), Ok(5 << 30));
        assert_eq!(parse_size("500M"), Ok(500 << 20));
        assert_eq!(parse_size("1.5K"), Ok(1536));
        assert_eq!(parse_size("1T"), Ok(1 << 40));
        assert_eq!(parse_size("1234"), Ok(1234));
        assert_eq!(parse_size("1234B"), Ok(1234));
        assert!(parse_size("0").is_err());
        assert!(parse_size("").is_err());
        assert!(parse_size("G").is_err());
        assert!(parse_size("five gigs").is_err());
        assert!(parse_size("-1G").is_err());
        assert!(parse_size("99999999999T").is_err());
    }

    #[test]
    fn plan_puts_small_genomes_first_and_respects_the_limit() {
        let lens = [40, 5, 30, 6, 50, 7];
        let small = [false, true, false, true, false, true];
        let plan = plan_shards(&lens, &small, 60).unwrap();
        let names: Vec<&str> = plan.shards.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(
            names,
            [
                "small_genomes.0000.bin",
                "dense.0000.bin",
                "dense.0001.bin",
                "dense.0002.bin"
            ]
        );
        let members: Vec<&[u32]> = plan.shards.iter().map(|s| s.genomes.as_slice()).collect();
        assert_eq!(members, [&[1, 3, 5][..], &[0][..], &[2][..], &[4][..]]);
        assert!(plan.shards.iter().all(|s| s.size <= 60));
        // Every block placed exactly where its shard's running size said.
        assert_eq!(
            plan.locs[1],
            BlockLoc {
                shard: 0,
                offset: 0,
                len: 5
            }
        );
        assert_eq!(
            plan.locs[3],
            BlockLoc {
                shard: 0,
                offset: 5,
                len: 6
            }
        );
        assert_eq!(
            plan.locs[5],
            BlockLoc {
                shard: 0,
                offset: 11,
                len: 7
            }
        );
        assert_eq!(
            plan.locs[4],
            BlockLoc {
                shard: 3,
                offset: 0,
                len: 50
            }
        );
        // A block exactly at the limit fits; one byte over does not.
        assert!(plan_shards(&[60], &[false], 60).is_ok());
        assert_eq!(
            plan_shards(&[10, 61], &[false, false], 60).err(),
            Some(PlanError::BlockTooBig(1, 61))
        );
        // Nothing small: no small-genome shard.
        let plan = plan_shards(&[10, 10], &[false, false], 60).unwrap();
        assert_eq!(plan.shards.len(), 1);
        assert_eq!(plan.shards[0].kind, ShardKind::Dense);
    }

    #[test]
    fn refuses_names_outside_the_directory() {
        assert!(checked_name("dense.0000.bin").is_ok());
        for bad in ["", ".", "..", "../x", "/etc/passwd", "a/b", "a\\b"] {
            assert!(checked_name(bad).is_err(), "{}", bad);
        }
    }
}
