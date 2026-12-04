use crate::cmdline::*;
use rand::SeedableRng;
use scalable_cuckoo_filter::ScalableCuckooFilter;
use scalable_cuckoo_filter::ScalableCuckooFilterBuilder;

/// Fixed seed for the dedup cuckoo filters' eviction RNG. The default builder seeds
/// from entropy, which makes a handful of dedup decisions (and thus a few k-mer counts)
/// vary run-to-run; a constant seed makes read sketches reproducible.
const DEDUP_RNG_SEED: u64 = 0;

use fxhash::FxHashMap;
use fxhash::FxHashSet;
use fxhash::FxHasher;
use memory_stats::memory_stats;
use std::fs;
use std::thread;
use std::time::Duration;

use crate::constants::*;
use crate::merge::merge_sketches;
use crate::refdelta;
use crate::seeding::*;
use crate::types::*;
use log::*;
use needletail::parse_fastx_file;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::io::BufWriter;
use std::io::{prelude::*, BufReader};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;
type Marker = u32;

/// Everything the `--reference` output path needs: the loaded index, the reference DB
/// path recorded inside each `*.sylspr`, and the compression tunables from the command
/// line. `opts.meta` is a placeholder here; each sketch supplies its own via
/// [`RefTarget::opts_with_meta`].
struct RefTarget<'a> {
    idx: &'a refdelta::RefIndex,
    db_name: &'a str,
    opts: refdelta::CompressOpts,
}

impl RefTarget<'_> {
    fn opts_with_meta(&self, meta: ReadSketchMeta) -> refdelta::CompressOpts {
        refdelta::CompressOpts {
            meta,
            ..self.opts.clone()
        }
    }
}

/// Write a single read (sample) sketch to disk, in either the legacy `bincode`
/// format or, when a `--compressed-database` directory is given, the compressed
/// format.
fn write_read_sketch_file(
    read_sketch: &SequencesSketch,
    meta: ReadSketchMeta,
    sketch_name: &str,
    paired: bool,
    sample_output_dir: &str,
    compressed_sample_output_dir: &Option<String>,
    ref_target: Option<&RefTarget>,
) {
    let (dir, output_kind) = if ref_target.is_some() {
        (sample_output_dir, REF_SAMPLE_SUFFIX)
    } else {
        match compressed_sample_output_dir {
            Some(d) => (d.as_str(), SAMPLE_COMP_FILE_SUFFIX),
            None => (sample_output_dir, SAMPLE_FILE_SUFFIX),
        }
    };
    std::fs::create_dir_all(dir)
        .expect("Could not create directory for output sample files. Exiting...");
    let read_file_path = Path::new(sketch_name).file_name().unwrap();
    let file_path = Path::new(dir).join(read_file_path);
    let file_path_str = if paired {
        format!("{}.paired{}", file_path.to_str().unwrap(), output_kind)
    } else {
        format!("{}{}", file_path.to_str().unwrap(), output_kind)
    };
    let mut read_sk_file = BufWriter::new(
        File::create(&file_path_str)
            .unwrap_or_else(|_| panic!("{} path not valid; exiting ", file_path_str)),
    );
    if let Some(target) = ref_target {
        refdelta::compress_seq_with_opts(
            &mut read_sk_file,
            read_sketch,
            target.idx,
            target.db_name,
            target.opts_with_meta(meta),
        )
        .unwrap_or_else(|_| {
            panic!(
                "Failed to write reference-compressed sketch {}",
                file_path_str
            )
        });
    } else if compressed_sample_output_dir.is_some() {
        crate::compress::write_seq_sketch_compressed_with_meta(
            &mut read_sk_file,
            read_sketch,
            meta,
        )
        .unwrap_or_else(|_| panic!("Failed to write compressed sketch {}", file_path_str));
    } else {
        bincode::serialize_into(&mut read_sk_file, read_sketch).unwrap();
    }
    info!("Sketching {} complete.", file_path_str);
}

/// Resolve the `--merge` output path for `base` given the encoding selected by the output
/// flags (`expected`). If `base` already ends in a known sample suffix it must be the one
/// matching `expected` — otherwise `write_single_merged_sketch` would write, say, a
/// reference-delta payload to a `.sylsp` path that can never be decoded back. A conflicting
/// suffix is rejected; a missing suffix is appended.
fn resolve_merged_output_path(base: &str, expected: &'static str) -> String {
    for known in [
        SAMPLE_FILE_SUFFIX,
        SAMPLE_COMP_FILE_SUFFIX,
        REF_SAMPLE_SUFFIX,
    ] {
        if base.ends_with(known) {
            if known != expected {
                error!(
                    "--merge output '{}' ends with '{}', but the output flags select the {} encoding. Use a path ending in '{}' (or drop the suffix so it is added automatically). Exiting.",
                    base, known, expected, expected
                );
                std::process::exit(1);
            }
            return base.to_string();
        }
    }
    format!("{}{}", base, expected)
}

/// Resolve the single output file path and encoding for `--merge`, mirroring the
/// per-sample output-kind selection in `write_read_sketch_file`.
fn merged_output_target(args: &SketchArgs) -> (String, &'static str) {
    if args.reference.is_some() {
        (
            resolve_merged_output_path(&args.sample_output_dir, REF_SAMPLE_SUFFIX),
            REF_SAMPLE_SUFFIX,
        )
    } else if let Some(dir) = &args.compressed_sample_output_dir {
        (
            resolve_merged_output_path(dir, SAMPLE_COMP_FILE_SUFFIX),
            SAMPLE_COMP_FILE_SUFFIX,
        )
    } else {
        (
            resolve_merged_output_path(&args.sample_output_dir, SAMPLE_FILE_SUFFIX),
            SAMPLE_FILE_SUFFIX,
        )
    }
}

/// Write the single merged read sketch produced by `--merge` to `out_path` in the
/// encoding named by `out_kind`.
fn write_single_merged_sketch(
    out_path: &str,
    out_kind: &'static str,
    merged: &SequencesSketch,
    meta: ReadSketchMeta,
    ref_target: Option<&RefTarget>,
) {
    if let Some(parent) = Path::new(out_path).parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .unwrap_or_else(|_| panic!("Could not create output directory for '{}'", out_path));
        }
    }
    let mut writer = BufWriter::new(
        File::create(out_path).unwrap_or_else(|_| panic!("{} path not valid; exiting ", out_path)),
    );
    match out_kind {
        REF_SAMPLE_SUFFIX => {
            let target = ref_target.expect("reference index must be loaded for *.sylspr output");
            refdelta::compress_seq_with_opts(
                &mut writer,
                merged,
                target.idx,
                target.db_name,
                target.opts_with_meta(meta),
            )
            .unwrap_or_else(|e| panic!("Could not write reference-compressed output: {}", e));
        }
        SAMPLE_COMP_FILE_SUFFIX => {
            crate::compress::write_seq_sketch_compressed_with_meta(&mut writer, merged, meta)
                .unwrap_or_else(|e| panic!("Could not write compressed output: {}", e));
        }
        _ => {
            bincode::serialize_into(&mut writer, merged).unwrap();
        }
    }
}

pub fn check_vram_and_block(max_ram: usize, file: &str) {
    if let Some(usage) = memory_stats() {
        let mut gb_usage_curr = usage.virtual_mem as f64 / 1_000_000_000_f64;
        if (max_ram as f64) < gb_usage_curr {
            log::debug!(
                "Max memory reached. Blocking sketch for {}. Curr memory {}, max mem {}",
                file,
                gb_usage_curr,
                max_ram
            );
        }
        while (max_ram as f64) < gb_usage_curr {
            let five_second = Duration::from_secs(1);
            thread::sleep(five_second);
            if let Some(usage) = memory_stats() {
                gb_usage_curr = usage.virtual_mem as f64 / 1_000_000_000_f64;
                if (max_ram as f64) >= gb_usage_curr {
                    log::debug!("Sketching for {} freed", file);
                }
            } else {
                break;
            }
        }
    }
}

/// Which k-mer extraction kernel `extract_markers{,_positions}` dispatch to.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub enum SimdBackend {
    /// AVX-512 for sequences at least [`AVX512_MIN_SEQ_LEN`] long, AVX2 below it.
    Auto,
    /// AVX-512 for every sequence, however short.
    Avx512,
    Avx2,
    Scalar,
}

/// Sequence length at or above which the AVX-512 kernel is used in [`SimdBackend::Auto`]
/// — in [`extract_markers`] only; [`extract_markers_positions`] never uses it
/// automatically (see the comment there).
///
/// Both SIMD kernels split the sequence into equal lanes and prime each lane with
/// `k - 1` bases before its rolling hash produces anything, so priming costs
/// `lanes * (k - 1)` byte loads regardless of sequence length. AVX-512 has twice
/// the lanes, so it pays twice the priming for half as many inner-loop iterations:
/// on a short sequence that fixed cost dominates and it *loses* to AVX2, while on a
/// long one it is amortised away and the wider vectors win.
///
/// Measured with `cargo run --release --example bench_seeding` on an AMD EPYC 9684X
/// (Zen 4), k=31, c=200 (AVX-512 throughput relative to AVX2):
///
/// | seq len | 100  | 150  | 250  | 500  | 1000 | 1500 | 2000 | 10000 |
/// |---------|------|------|------|------|------|------|------|-------|
/// | speedup | 0.46 | 0.65 | 0.72 | 0.86 | 0.99 | 1.01 | 1.05 | 1.08  |
///
/// The crossover is ~1 kbp; 2 kbp is past the noise. Short reads (100-250 bp) -- the
/// dominant `sketch`/`profile` input -- were 1.4-2.2x *slower* under AVX-512 before
/// this split (27% slower end to end on single-threaded paired sketching), which is
/// why upstream sylph measured AVX-512 as a regression. What is left above the
/// threshold is long-read (Nanopore/PacBio) sketching, worth ~1.08x.
pub const AVX512_MIN_SEQ_LEN: usize = 2000;

/// Pick the kernel once: the widest one this CPU supports, unless `WEEBILL_SIMD`
/// (`auto`/`avx512`/`avx2`/`scalar`) overrides it.
///
/// The override exists to benchmark the kernels against each other in a real run
/// and to reproduce another machine's sketch here. The AVX2 and AVX-512 paths are
/// interchangeable -- they emit the same multiset of hashes (see
/// `avx512_seeding.rs`), which is what makes the length-based `Auto` split safe --
/// but `scalar` is *not*: it also sketches the trailing `(n - k + 1) % 4` windows
/// of each sequence that both SIMD paths drop, so forcing it changes sketch
/// contents slightly.
#[cfg(target_arch = "x86_64")]
pub fn simd_backend() -> SimdBackend {
    static BACKEND: std::sync::OnceLock<SimdBackend> = std::sync::OnceLock::new();
    *BACKEND.get_or_init(|| {
        let detected = if is_x86_feature_detected!("avx512f") {
            SimdBackend::Auto
        } else if is_x86_feature_detected!("avx2") {
            SimdBackend::Avx2
        } else {
            SimdBackend::Scalar
        };
        let requested = std::env::var("WEEBILL_SIMD").ok();
        match requested.as_deref().map(str::trim) {
            None | Some("") => detected,
            Some("auto") => detected,
            Some("scalar") => SimdBackend::Scalar,
            Some("avx2") if is_x86_feature_detected!("avx2") => SimdBackend::Avx2,
            Some("avx512") if is_x86_feature_detected!("avx512f") => SimdBackend::Avx512,
            Some(other) => {
                warn!(
                    "WEEBILL_SIMD='{}' is not a known backend, or is not supported by this CPU \
                     (expected one of auto/avx512/avx2/scalar); using {:?}",
                    other, detected
                );
                detected
            }
        }
    })
}

#[cfg(not(target_arch = "x86_64"))]
pub fn simd_backend() -> SimdBackend {
    SimdBackend::Scalar
}

pub fn extract_markers(string: &[u8], kmer_vec: &mut Vec<u64>, c: usize, k: usize) {
    #[cfg(target_arch = "x86_64")]
    {
        let backend = match simd_backend() {
            SimdBackend::Auto if string.len() >= AVX512_MIN_SEQ_LEN => SimdBackend::Avx512,
            SimdBackend::Auto => SimdBackend::Avx2,
            other => other,
        };
        match backend {
            SimdBackend::Avx512 => {
                use crate::avx512_seeding::*;
                unsafe {
                    extract_markers_avx512(string, kmer_vec, c, k);
                }
            }
            SimdBackend::Avx2 => {
                use crate::avx2_seeding::*;
                unsafe {
                    extract_markers_avx2(string, kmer_vec, c, k);
                }
            }
            SimdBackend::Scalar | SimdBackend::Auto => fmh_seeds(string, kmer_vec, c, k),
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        fmh_seeds(string, kmer_vec, c, k);
    }
}

pub fn extract_markers_positions(
    string: &[u8],
    kmer_vec: &mut Vec<(usize, usize, u64)>,
    c: usize,
    k: usize,
    contig_number: usize,
) {
    #[cfg(target_arch = "x86_64")]
    {
        // Unlike `extract_markers`, this path never picks AVX-512 automatically,
        // whatever the sequence length. It emits `(contig, position, hash)` tuples, so
        // the survivors cannot be compacted with `vpcompressq`: both kernels store
        // their lane hashes and loop over them scalar-wise, which is where the time
        // goes, and AVX-512 only adds its doubled per-lane priming. Measured on an AMD
        // EPYC 9684X (Zen 4) over a 5 Mbp contig it is 0.88x AVX2 at c=200 and 0.90x at
        // c=50 -- and genome sketching, the only caller, showed the same ~7% loss end
        // to end. `WEEBILL_SIMD=avx512` still forces it, for re-measuring on other CPUs.
        let backend = match simd_backend() {
            SimdBackend::Auto => SimdBackend::Avx2,
            other => other,
        };
        match backend {
            SimdBackend::Avx512 => {
                use crate::avx512_seeding::*;
                unsafe {
                    extract_markers_avx512_positions(string, kmer_vec, c, k, contig_number);
                }
            }
            SimdBackend::Avx2 => {
                use crate::avx2_seeding::*;
                unsafe {
                    extract_markers_avx2_positions(string, kmer_vec, c, k, contig_number);
                }
            }
            SimdBackend::Scalar | SimdBackend::Auto => {
                fmh_seeds_positions(string, kmer_vec, c, k, contig_number)
            }
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        fmh_seeds_positions(string, kmer_vec, c, k, contig_number);
    }
}

pub fn is_fastq(file: &str) -> bool {
    file.ends_with(".fq")
        || file.ends_with(".fnq")
        || file.ends_with(".fastq")
        || file.ends_with(".fq.gz")
        || file.ends_with(".fnq.gz")
        || file.ends_with(".fastq.gz")
}

pub fn is_fasta(file: &str) -> bool {
    file.ends_with(".fa")
        || file.ends_with(".fna")
        || file.ends_with(".fasta")
        || file.ends_with(".fa.gz")
        || file.ends_with(".fna.gz")
        || file.ends_with(".fasta.gz")
}

fn check_args_valid(args: &SketchArgs) {
    let level;
    if args.trace {
        level = log::LevelFilter::Trace;
    } else if args.debug {
        level = log::LevelFilter::Debug;
    } else {
        level = log::LevelFilter::Info;
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build_global()
        .unwrap();

    simple_logger::SimpleLogger::new()
        .with_level(level)
        .init()
        .unwrap();

    if args.files.is_empty()
        && args.list_sequence.is_none()
        && args.first_pair.is_empty()
        && args.second_pair.is_empty()
        && args.interleaved.is_empty()
        && args.genomes.is_none()
        && args.reads.is_none()
        && args.list_genomes.is_none()
        && args.transcriptomes.is_none()
        && args.list_transcriptomes.is_none()
        && args.list_reads.is_none()
        && args.list_first_pair.is_none()
        && args.list_second_pair.is_none()
    {
        error!("No input sequences found; see sylph sketch -h for help. Exiting.");
        std::process::exit(1);
    }

    if args.fpr < 0. || args.fpr >= 1. {
        error!("Invalid FPR for sketching. Must be in [0,1).");
        std::process::exit(1);
    }
    if args.reference.is_some() && args.compressed_sample_output_dir.is_some() {
        error!("--reference writes *.sylspr sample sketches directly and cannot be combined with --compressed-database.");
        std::process::exit(1);
    }
    if args.merge {
        // The merged output path is the value of --compressed-database, or of -d
        // (also used verbatim for --reference's *.sylspr). It names a single FILE.
        // A directory-style value -- the default "./", a trailing separator, or an
        // existing directory -- would get the suffix appended directly and silently
        // write a hidden file like `results/.sylspc` that downstream commands won't
        // find, so require an explicit file path regardless of the output mode.
        let effective_base = match &args.compressed_sample_output_dir {
            Some(dir) => dir.as_str(),
            None => args.sample_output_dir.as_str(),
        };
        let ends_with_sep =
            effective_base.ends_with('/') || effective_base.ends_with(std::path::MAIN_SEPARATOR);
        if effective_base.is_empty() || ends_with_sep || Path::new(effective_base).is_dir() {
            error!(
                "--merge writes the merged sketch to a single FILE, but the output path '{}' is empty or a directory. Give an explicit file path (e.g. '{}/merged') via --compressed-database (compressed), -d with --reference (*.sylspr), or -d (legacy). Exiting.",
                effective_base,
                effective_base.trim_end_matches('/').trim_end_matches(std::path::MAIN_SEPARATOR)
            );
            std::process::exit(1);
        }
    }
}

fn parse_ambiguous_files(
    args: &SketchArgs,
    read_inputs: &mut Vec<String>,
    genome_inputs: &mut Vec<String>,
) {
    let mut all_files = vec![];
    if args.list_sequence.is_some() {
        let file_list = args.list_sequence.as_ref().unwrap();
        parse_line_file(file_list, &mut all_files);
    }

    all_files.extend(args.files.clone());

    for file in all_files {
        if is_fastq(&file) {
            read_inputs.push(file);
        } else if is_fasta(&file) {
            genome_inputs.push(file);
        } else {
            warn!(
                "{} does not have a fasta/fastq/gzip type extension; skipping",
                file
            );
        }
    }
}

fn parse_reads_and_genomes(
    args: &SketchArgs,
    read_inputs: &mut Vec<String>,
    genome_inputs: &mut Vec<String>,
) {
    if let Some(genomes_syl_in) = args.genomes.clone() {
        for gn_file in genomes_syl_in {
            genome_inputs.push(gn_file);
        }
    }
    if let Some(reads_syl_in) = args.reads.clone() {
        for rd_file in reads_syl_in {
            read_inputs.push(rd_file);
        }
    }

    if args.list_reads.is_some() {
        let file_reads = args.list_reads.as_ref().unwrap();
        parse_line_file(file_reads, read_inputs);
    }

    if args.list_genomes.is_some() {
        let file_genomes = args.list_genomes.as_ref().unwrap();
        parse_line_file(file_genomes, genome_inputs);
    }
}

/// `--transcriptomes` / `--tl` inputs.
fn parse_transcriptomes(args: &SketchArgs) -> Vec<String> {
    let mut out = args.transcriptomes.clone().unwrap_or_default();
    if let Some(list) = &args.list_transcriptomes {
        parse_line_file(list, &mut out);
    }
    out
}

fn parse_paired_end_reads(
    args: &SketchArgs,
    first_pairs: &mut Vec<String>,
    second_pairs: &mut Vec<String>,
) {
    if args.first_pair.len() != args.second_pair.len() {
        error!("Different number of paired sequences. Exiting.");
        std::process::exit(1);
    }

    for f in args.first_pair.iter() {
        first_pairs.push(f.clone());
    }

    for f in args.second_pair.iter() {
        second_pairs.push(f.clone());
    }

    if args.list_first_pair.is_some() {
        let file_first_pair = args.list_first_pair.as_ref().unwrap();
        parse_line_file(file_first_pair, first_pairs);
    }

    if args.list_second_pair.is_some() {
        let file_second_pair = args.list_second_pair.as_ref().unwrap();
        parse_line_file(file_second_pair, second_pairs)
    }

    if first_pairs.len() != second_pairs.len() {
        error!("Different number of paired sequences. Exiting.");
        std::process::exit(1);
    }
}

fn parse_line_file(file_name: &str, vec: &mut Vec<String>) {
    let file = File::open(file_name).unwrap();
    let reader = BufReader::new(file);
    for line in reader.lines() {
        vec.push(line.unwrap());
    }
}

fn parse_sample_names(args: &SketchArgs) -> Option<Vec<String>> {
    if args.list_sample_names.is_none() && args.sample_names.is_none() {
        None
    } else {
        let mut sample_names = vec![];
        if let Some(file) = &args.list_sample_names {
            parse_line_file(file, &mut sample_names);
            return Some(sample_names);
        }
        if let Some(vec) = &args.sample_names {
            sample_names.extend(vec.clone());
        }
        Some(sample_names)
    }
}

pub fn sketch(args: SketchArgs) {
    let mut read_inputs = vec![];
    let mut genome_inputs = vec![];
    let mut first_pairs = vec![];
    let mut second_pairs = vec![];

    check_args_valid(&args);
    parse_ambiguous_files(&args, &mut read_inputs, &mut genome_inputs);
    parse_reads_and_genomes(&args, &mut read_inputs, &mut genome_inputs);
    // Each database input with how its repeated k-mers are treated.
    let genome_inputs: Vec<(String, SeqKind)> = genome_inputs
        .into_iter()
        .map(|g| (g, SeqKind::Genome))
        .chain(
            parse_transcriptomes(&args)
                .into_iter()
                .map(|t| (t, SeqKind::Transcriptome)),
        )
        .collect();
    parse_paired_end_reads(&args, &mut first_pairs, &mut second_pairs);
    let interleaved_inputs = args.interleaved.clone();
    let ref_index = args.reference.as_ref().map(|path| {
        let file = File::open(path).unwrap_or_else(|_| panic!("Could not open {}", path));
        refdelta::open_ref_index_file_for_compress(file)
            .unwrap_or_else(|e| panic!("{} is not a valid reference DB: {}", path, e))
    });
    let ref_target = ref_index.as_ref().map(|idx| RefTarget {
        idx,
        db_name: args.reference.as_deref().unwrap(),
        opts: refdelta::CompressOpts {
            ref_screen_ani: args.ref_screen_ani,
            min_dense_kmers_for_error: args.min_dense_kmers_for_error,
            min_coverage_for_error: args.min_coverage_for_error,
            min_error_shrink: args.min_error_shrink,
            enable_error_kmers: !args.no_error_kmer,
            ..refdelta::CompressOpts::default()
        },
    });

    // In --merge mode all read inputs collapse into one sketch, so per-input sample
    // names don't apply; the first supplied name (if any) names the merged sample.
    let parsed_sample_names = parse_sample_names(&args);
    let (sample_names, merged_sample_name) = if args.merge {
        // Always name the merged sample explicitly. Without this, merge_sketches would fall
        // back to sketches[0].file_name, but the read-sketching passes push into the shared
        // collector in completion order, so which input lands first (and thus names the
        // merged sample) would vary between runs and leak into inspect/profile output. Use
        // the first supplied -S name, else a fixed default.
        let name = parsed_sample_names
            .as_ref()
            .and_then(|v| v.first().cloned())
            .unwrap_or_else(|| "merged".to_string());
        (None, Some(name))
    } else {
        (parsed_sample_names, None)
    };
    if let Some(names) = &sample_names {
        if names.len() != first_pairs.len() + interleaved_inputs.len() + read_inputs.len() {
            log::error!("Sample name length is not equal to the number of reads. Exiting");
            std::process::exit(1);
        }
    }
    let collected_read_sketches: Mutex<Vec<(SequencesSketch, ReadSketchMeta)>> = Mutex::new(vec![]);
    // Inputs that failed to sketch (missing/invalid file) while merging. A merged sketch that
    // silently omits an input violates the promise to combine all inputs, so any failure aborts
    // the whole merge rather than writing a partial sketch. Mirrors the `profile --merge` path.
    let merge_failed_inputs: Mutex<Vec<String>> = Mutex::new(vec![]);
    // Total reads drawn from all read streams (paired + interleaved + single). If read
    // inputs were requested but every stream turned out empty, we sketched nothing and
    // must croak rather than silently write nothing (or an empty merged sketch).
    let total_reads_sketched = AtomicU64::new(0);

    let mut max_ram = usize::MAX;
    if args.max_ram.is_some() {
        max_ram = args.max_ram.unwrap();
        if max_ram < 7 {
            log::error!("Max ram must be >= 7. Exiting.");
            std::process::exit(1);
        }
    }

    if genome_inputs.is_empty() && args.db_out_name != "database" {
        log::warn!(
            "-o is set but no genomes are present. -o only applies to genomes; see -d for reads"
        );
    }

    // Drain the paired, interleaved, and single-end read passes concurrently. When these
    // inputs are FIFOs fed by a single upstream writer (e.g. sracat streaming R1/R2 and
    // orphan reads into split pipes), consuming them in separate sequential passes lets the
    // not-yet-read pipes fill their kernel buffers and block the writer, stalling the whole
    // pipeline. Running the passes concurrently keeps every stream drained at once.
    //
    // The global rayon pool has `--threads` workers, which may be 1 — the common case for
    // streaming a single sample. A plain `rayon::scope` there would run the spawned passes
    // one at a time on that lone worker and re-serialize the streams, so build a dedicated
    // pool with at least one thread per non-empty read category (paired / interleaved /
    // single). Each category then gets its own thread to block on I/O, and the per-input
    // `into_par_iter` work inside a pass runs on this same pool. `--threads` still caps
    // within-category batch parallelism whenever it exceeds the number of categories.
    let read_categories = (!first_pairs.is_empty() && !second_pairs.is_empty()) as usize
        + (!interleaved_inputs.is_empty()) as usize
        + (!read_inputs.is_empty()) as usize;
    let read_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.max(read_categories))
        .build()
        .expect("Failed to build read-sketching thread pool");
    read_pool.scope(|scope| {
        scope.spawn(|_| {
            if !first_pairs.is_empty() && !second_pairs.is_empty() {
                info!("Sketching paired sequences...");
                let iter_vec: Vec<usize> = (0..first_pairs.len()).into_iter().collect();
                iter_vec.into_par_iter().for_each(|i| {
                    let read_file1 = &first_pairs[i];
                    let read_file2 = &second_pairs[i];

                    let mut sample_name = None;
                    if let Some(name) = &sample_names {
                        sample_name = Some(name[i].clone());
                    }
                    let read_sketch_opt = sketch_pair_sequences(
                        read_file1,
                        read_file2,
                        args.c,
                        args.k,
                        sample_name.clone(),
                        args.no_dedup,
                        args.fpr,
                        args.tolerate_empty_inputs,
                    );
                    if read_sketch_opt.is_none() {
                        if args.merge {
                            merge_failed_inputs
                                .lock()
                                .unwrap()
                                .push(read_file1.to_string());
                        }
                        return;
                    }
                    if read_sketch_opt.is_some() {
                        if !args.merge {
                            let res = fs::create_dir_all(&args.sample_output_dir);
                            if res.is_err() {
                                error!("Could not create directory at {}", args.sample_output_dir);
                                std::process::exit(1);
                            }
                        }
                        let (read_sketch, meta) = read_sketch_opt.unwrap();
                        total_reads_sketched.fetch_add(meta.num_reads, Ordering::Relaxed);

                        if args.merge {
                            collected_read_sketches
                                .lock()
                                .unwrap()
                                .push((read_sketch, meta));
                            return;
                        }

                        // A tolerated empty pair (zero reads) writes no per-sample sketch,
                        // so a failed all-empty run leaves no stray .sylsp/.sylspc behind.
                        if meta.num_reads == 0 {
                            return;
                        }

                        let sketch_name = if sample_name.is_some() {
                            read_sketch.sample_name.as_ref().unwrap().clone()
                        } else {
                            read_sketch.file_name.clone()
                        };

                        write_read_sketch_file(
                            &read_sketch,
                            meta,
                            &sketch_name,
                            true,
                            &args.sample_output_dir,
                            &args.compressed_sample_output_dir,
                            ref_target.as_ref(),
                        );
                    }
                });
            }
        });

        scope.spawn(|_| {
            if !interleaved_inputs.is_empty() {
                info!("Sketching interleaved sequences...");
                let iter_vec: Vec<usize> = (0..interleaved_inputs.len()).into_iter().collect();
                iter_vec.into_par_iter().for_each(|i| {
                    let read_file = &interleaved_inputs[i];
                    let mut sample_name = None;
                    if let Some(name) = &sample_names {
                        sample_name = Some(name[i + first_pairs.len()].clone());
                    }
                    let read_sketch_opt = sketch_interleaved_sequences(
                        read_file,
                        args.c,
                        args.k,
                        sample_name.clone(),
                        args.no_dedup,
                        args.fpr,
                        args.tolerate_empty_inputs,
                    );
                    if let Some((read_sketch, meta)) = read_sketch_opt {
                        total_reads_sketched.fetch_add(meta.num_reads, Ordering::Relaxed);
                        if args.merge {
                            collected_read_sketches
                                .lock()
                                .unwrap()
                                .push((read_sketch, meta));
                            return;
                        }
                        // A tolerated empty interleaved input (zero reads) writes no
                        // per-sample sketch, leaving no stray artifact behind a failed run.
                        if meta.num_reads == 0 {
                            return;
                        }
                        let sketch_name = if sample_name.is_some() {
                            read_sketch.sample_name.as_ref().unwrap().clone()
                        } else {
                            read_sketch.file_name.clone()
                        };
                        write_read_sketch_file(
                            &read_sketch,
                            meta,
                            &sketch_name,
                            true,
                            &args.sample_output_dir,
                            &args.compressed_sample_output_dir,
                            ref_target.as_ref(),
                        );
                    } else if args.merge {
                        merge_failed_inputs
                            .lock()
                            .unwrap()
                            .push(read_file.to_string());
                    }
                });
            }
        });

        scope.spawn(|_| {
            if !read_inputs.is_empty() {
                info!("Sketching non-paired sequences...");
            }

            let iter_vec: Vec<usize> = (0..read_inputs.len()).into_iter().collect();
            iter_vec.into_par_iter().for_each(|i| {
                if !args.merge {
                    let pref = Path::new(&args.sample_output_dir);
                    std::fs::create_dir_all(pref).expect(
                        "Could not create directory for output sample files (-d). Exiting...",
                    );
                }

                let read_file = &read_inputs[i];

                check_vram_and_block(max_ram, read_file);
                let mut sample_name = None;
                if let Some(name) = &sample_names {
                    sample_name =
                        Some(name[i + first_pairs.len() + interleaved_inputs.len()].clone());
                }

                let read_sketch_opt = sketch_sequences_needle(
                    read_file,
                    args.c,
                    args.k,
                    sample_name.clone(),
                    args.no_dedup,
                    args.tolerate_empty_inputs,
                );

                if read_sketch_opt.is_none() {
                    if args.merge {
                        merge_failed_inputs
                            .lock()
                            .unwrap()
                            .push(read_file.to_string());
                    }
                    return;
                }
                if read_sketch_opt.is_some() {
                    let (read_sketch, meta) = read_sketch_opt.unwrap();
                    total_reads_sketched.fetch_add(meta.num_reads, Ordering::Relaxed);
                    if args.merge {
                        collected_read_sketches
                            .lock()
                            .unwrap()
                            .push((read_sketch, meta));
                        return;
                    }
                    // A tolerated empty input (zero reads) writes no per-sample sketch: a
                    // zero-read .sylsp/.sylspc would be a stray artifact left behind a run
                    // that then fails the all-empty guard below. Skip it.
                    if meta.num_reads == 0 {
                        return;
                    }
                    let sketch_name = if sample_name.is_some() {
                        read_sketch.sample_name.as_ref().unwrap().clone()
                    } else {
                        read_sketch.file_name.clone()
                    };
                    write_read_sketch_file(
                        &read_sketch,
                        meta,
                        &sketch_name,
                        false,
                        &args.sample_output_dir,
                        &args.compressed_sample_output_dir,
                        ref_target.as_ref(),
                    );
                }
            });
        });
    });

    // If the user asked to sketch reads at all (any paired/interleaved/single input) but
    // every stream came back empty, we produced nothing. Silently exiting 0 (or writing an
    // empty merged sketch) would hide the fact that no data arrived -- a real hazard when
    // reads are streamed in through FIFOs and an upstream producer emitted nothing. Croak.
    let read_inputs_present =
        !first_pairs.is_empty() || !interleaved_inputs.is_empty() || !read_inputs.is_empty();
    if read_inputs_present && total_reads_sketched.load(Ordering::Relaxed) == 0 {
        error!("No reads were sketched: every read input stream was empty. Exiting.");
        std::process::exit(1);
    }

    if args.merge {
        let failed = merge_failed_inputs.into_inner().unwrap();
        if !failed.is_empty() {
            error!(
                "--merge: {} read input(s) could not be sketched ({}); refusing to write a partial merged sketch. Exiting.",
                failed.len(),
                failed.join(", ")
            );
            std::process::exit(1);
        }
        let sketches = collected_read_sketches.into_inner().unwrap();
        if sketches.is_empty() {
            error!("--merge was set but no read samples were sketched. Exiting.");
            std::process::exit(1);
        }
        let (out_path, out_kind) = merged_output_target(&args);
        let (merged, meta) = if sketches.len() == 1 {
            let (mut sketch, meta) = sketches.into_iter().next().unwrap();
            if let Some(name) = merged_sample_name.clone() {
                sketch.file_name = name.clone();
                sketch.sample_name = Some(name);
            }
            (sketch, meta)
        } else {
            merge_sketches(&sketches, merged_sample_name.clone())
        };
        write_single_merged_sketch(&out_path, out_kind, &merged, meta, ref_target.as_ref());
        info!(
            "Merged all read inputs into '{}' ({} distinct k-mers, {} reads recorded).",
            out_path,
            merged.kmer_counts.len(),
            meta.num_reads,
        );
    }

    if !genome_inputs.is_empty() {
        info!("Sketching genomes...");
        let iter_vec: Vec<usize> = (0..genome_inputs.len()).into_iter().collect();
        let counter: Mutex<usize> = Mutex::new(0);
        let (db_out_name, db_compressed) = match &args.compressed_db_out_name {
            Some(name) => (name.as_str(), true),
            None => (args.db_out_name.as_str(), false),
        };
        let db_suffix = if db_compressed {
            QUERY_COMP_FILE_SUFFIX
        } else {
            QUERY_FILE_SUFFIX
        };
        let pref = Path::new(db_out_name);
        let file_path_str = format!("{}{}", pref.to_str().unwrap(), db_suffix);
        let path = std::path::Path::new(&file_path_str);
        let prefix = path.parent().unwrap();
        std::fs::create_dir_all(prefix)
            .expect("Could not create directory for output database file (-o). Exiting...");
        // Sketches are collected with their input index and sorted back into input
        // order before writing: genomes finish in a thread-scheduling-dependent
        // order, which would otherwise make the database differ from run to run.
        let all_genome_sketches: Mutex<Vec<(usize, Vec<GenomeSketch>)>> = Mutex::new(vec![]);

        iter_vec.into_par_iter().for_each(|i| {
            let (genome_file, kind) = &genome_inputs[i];
            if args.individual {
                let indiv_gn_sketches = sketch_individual(
                    args.c,
                    args.k,
                    genome_file,
                    args.min_spacing_kmer,
                    !args.no_pseudotax,
                    *kind,
                );
                all_genome_sketches
                    .lock()
                    .unwrap()
                    .push((i, indiv_gn_sketches));
            } else {
                let genome_sketch = sketch_sequence_file(
                    args.c,
                    args.k,
                    genome_file,
                    args.min_spacing_kmer,
                    !args.no_pseudotax,
                    *kind,
                );
                if let Some(genome_sketch) = genome_sketch {
                    all_genome_sketches
                        .lock()
                        .unwrap()
                        .push((i, vec![genome_sketch]));
                }
            }
            let mut c = counter.lock().unwrap();
            *c += 1;
            if (*c).is_multiple_of(100) && *c != 0 {
                info!("{} genomes processed.", *c);
            }
        });

        let mut all_genome_sketches = all_genome_sketches.into_inner().unwrap();
        all_genome_sketches.sort_by_key(|(i, _)| *i);
        let all_genome_sketches: Vec<GenomeSketch> = all_genome_sketches
            .into_iter()
            .flat_map(|(_, sketches)| sketches)
            .collect();

        if all_genome_sketches.is_empty() {
            warn!(
                "No valid genomes to sketch; {} is not output",
                file_path_str
            );
        } else {
            let mut genome_sk_file = BufWriter::new(
                File::create(&file_path_str)
                    .unwrap_or_else(|_| panic!("{} not valid ", file_path_str)),
            );
            info!("Wrote all genome sketches to {}", file_path_str);
            if db_compressed {
                crate::compress::write_genome_sketches_compressed(
                    &mut genome_sk_file,
                    &all_genome_sketches,
                )
                .unwrap_or_else(|_| {
                    panic!("Failed to write compressed database {}", file_path_str)
                });
            } else {
                bincode::serialize_into(&mut genome_sk_file, &all_genome_sketches).unwrap();
            }
        }
    }

    info!("Finished.");
}

/// How a FASTA file's sampled k-mers are treated when it is sketched as a database
/// entry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SeqKind {
    /// A genome: a sampled k-mer seen more than once is a repeat. Repeats are left
    /// out of `genome_kmers`, since a repeat's read count is its copy number times
    /// the coverage, and recorded in `GenomeSketch::repeat_kmers`.
    Genome,
    /// An assembled transcriptome: splice variants (and alleles, fragments) of one
    /// locus share sequence, so a k-mer seen more than once is still taken to be
    /// single-copy in the organism's genome. Each distinct k-mer is kept once, no
    /// repeats are recorded, and the size is the distinct-sequence length (see
    /// [`select_kmers`]).
    Transcriptome,
}

/// The k-mers chosen from one sketched sequence file (or record).
struct SelectedKmers {
    genome_kmers: Vec<Kmer>,
    pseudotax: Vec<Kmer>,
    repeats: Vec<Kmer>,
    /// Distinct sampled k-mers / sampled k-mer occurrences (1 when no k-mer occurs
    /// twice). For a transcriptome, the total sequence length is scaled by this to
    /// estimate the length of distinct sequence, i.e. without the copies of a locus
    /// that its splice variants repeat.
    distinct_fraction: f64,
}

/// Choose a sketch's k-mers from `kmer_vec` (`(contig, position, hash)`, sorted
/// here), keeping k-mers at least `min_spacing` apart along each contig.
fn select_kmers(
    kmer_vec: &mut [(usize, usize, u64)],
    min_spacing: usize,
    pseudotax: bool,
    kind: SeqKind,
) -> SelectedKmers {
    kmer_vec.sort();
    let mut kmer_set = MMHashSet::default();
    let mut duplicate_set = MMHashSet::default();
    for (_, _, km) in kmer_vec.iter() {
        if !kmer_set.insert(km) {
            duplicate_set.insert(km);
        }
    }
    let distinct_fraction = if kmer_vec.is_empty() {
        1.
    } else {
        kmer_set.len() as f64 / kmer_vec.len() as f64
    };

    let mut genome_kmers = Vec::with_capacity(kmer_set.len());
    let mut pseudotax_kmers = vec![];
    // Transcriptome: a k-mer is considered at its first occurrence only, so it is
    // never both kept and spacing-dropped, nor kept twice.
    let mut seen = MMHashSet::default();
    let mut last_pos = 0;
    let mut last_contig = 0;
    for (contig, pos, km) in kmer_vec.iter() {
        let consider = match kind {
            SeqKind::Genome => !duplicate_set.contains(&km),
            SeqKind::Transcriptome => seen.insert(km),
        };
        if consider {
            if last_pos == 0 || last_contig != *contig || pos - last_pos > min_spacing {
                genome_kmers.push(*km);
                last_contig = *contig;
                last_pos = *pos;
            } else if pseudotax {
                pseudotax_kmers.push(*km);
            }
        }
    }
    let repeats = match kind {
        SeqKind::Genome => sorted_repeats(&duplicate_set),
        SeqKind::Transcriptome => vec![],
    };
    SelectedKmers {
        genome_kmers,
        pseudotax: pseudotax_kmers,
        repeats,
        distinct_fraction,
    }
}

/// The size recorded for a sketched sequence of `total_len` bases.
fn sketched_size(total_len: usize, sel: &SelectedKmers, kind: SeqKind) -> usize {
    match kind {
        SeqKind::Genome => total_len,
        SeqKind::Transcriptome => {
            ((total_len as f64 * sel.distinct_fraction).round() as usize).min(total_len)
        }
    }
}

pub fn sketch_genome_individual(
    c: usize,
    k: usize,
    ref_file: &str,
    min_spacing: usize,
    pseudotax: bool,
) -> Vec<GenomeSketch> {
    sketch_individual(c, k, ref_file, min_spacing, pseudotax, SeqKind::Genome)
}

/// Like [`sketch_genome_individual`] / [`sketch_genome`], with `kind` choosing how
/// k-mers occurring more than once are treated (see [`SeqKind`]).
pub fn sketch_individual(
    c: usize,
    k: usize,
    ref_file: &str,
    min_spacing: usize,
    pseudotax: bool,
    kind: SeqKind,
) -> Vec<GenomeSketch> {
    let reader = parse_fastx_file(ref_file);
    if reader.is_err() {
        warn!("{} is not a valid fasta/fastq file; skipping.", ref_file);
        vec![]
    } else {
        let mut reader = reader.unwrap();
        let mut return_vec = vec![];
        while let Some(record) = reader.next() {
            let mut return_genome_sketch = GenomeSketch::default();
            return_genome_sketch.c = c;
            return_genome_sketch.k = k;
            return_genome_sketch.file_name = ref_file.to_string();
            if record.is_ok() {
                let mut kmer_vec = vec![];
                let record =
                    record.unwrap_or_else(|_| panic!("Invalid record for file {} ", ref_file));
                let contig_name = String::from_utf8_lossy(record.id()).to_string();
                let contig_name_notab = contig_name.replace('\t', " ");
                return_genome_sketch.first_contig_name = contig_name_notab.to_owned();
                let seq = record.seq();

                extract_markers_positions(&seq, &mut kmer_vec, c, k, 0);
                let sel = select_kmers(&mut kmer_vec, min_spacing, pseudotax, kind);

                return_genome_sketch.gn_size = sketched_size(seq.len(), &sel, kind);
                return_genome_sketch.genome_kmers = sel.genome_kmers;
                return_genome_sketch.repeat_kmers = Some(sel.repeats);
                return_genome_sketch.min_spacing = min_spacing;
                if pseudotax {
                    return_genome_sketch.pseudotax_tracked_nonused_kmers = Some(sel.pseudotax);
                }
                return_vec.push(return_genome_sketch);
            } else {
                warn!("File {} is not a valid fasta/fastq file", ref_file);
                return vec![];
            }
        }
        return_vec
    }
}

/// The distinct sampled k-mers seen more than once in a genome, sorted (see
/// `GenomeSketch::repeat_kmers`).
fn sorted_repeats(duplicate_set: &MMHashSet<&u64>) -> Vec<Kmer> {
    let mut v: Vec<Kmer> = duplicate_set.iter().map(|&&k| k).collect();
    v.sort_unstable();
    v
}

pub fn sketch_genome(
    c: usize,
    k: usize,
    ref_file: &str,
    min_spacing: usize,
    pseudotax: bool,
) -> Option<GenomeSketch> {
    sketch_sequence_file(c, k, ref_file, min_spacing, pseudotax, SeqKind::Genome)
}

/// Sketch an assembled transcriptome as one database entry: like [`sketch_genome`],
/// but every k-mer is taken to be single-copy (see [`SeqKind::Transcriptome`]).
pub fn sketch_transcriptome(
    c: usize,
    k: usize,
    ref_file: &str,
    min_spacing: usize,
    pseudotax: bool,
) -> Option<GenomeSketch> {
    sketch_sequence_file(
        c,
        k,
        ref_file,
        min_spacing,
        pseudotax,
        SeqKind::Transcriptome,
    )
}

/// Sketch all records of `ref_file` as one database entry, treating k-mers that
/// occur more than once as `kind` says.
pub fn sketch_sequence_file(
    c: usize,
    k: usize,
    ref_file: &str,
    min_spacing: usize,
    pseudotax: bool,
    kind: SeqKind,
) -> Option<GenomeSketch> {
    let reader = parse_fastx_file(ref_file);
    let mut vec = vec![];
    if reader.is_err() {
        warn!("{} is not a valid fasta/fastq file; skipping.", ref_file);
        None
    } else {
        let mut reader = reader.unwrap();
        let mut first = true;
        let mut return_genome_sketch = GenomeSketch::default();
        return_genome_sketch.c = c;
        return_genome_sketch.k = k;
        return_genome_sketch.file_name = ref_file.to_string();
        let mut contig_number = 0;
        let mut total_len = 0;
        while let Some(record) = reader.next() {
            if record.is_ok() {
                let record =
                    record.unwrap_or_else(|_| panic!("Invalid record for file {} ", ref_file));
                if first {
                    let contig_name = String::from_utf8_lossy(record.id()).to_string();
                    let contig_name_notab = contig_name.replace('\t', " ");
                    return_genome_sketch.first_contig_name = contig_name_notab.to_owned();
                    first = false;
                }
                let seq = record.seq();

                total_len += seq.len();
                extract_markers_positions(&seq, &mut vec, c, k, contig_number);

                contig_number += 1
            } else {
                warn!("File {} is not a valid fasta/fastq file", ref_file);
                return None;
            }
        }
        let sel = select_kmers(&mut vec, min_spacing, pseudotax, kind);
        return_genome_sketch.gn_size = sketched_size(total_len, &sel, kind);
        return_genome_sketch.genome_kmers = sel.genome_kmers;
        return_genome_sketch.repeat_kmers = Some(sel.repeats);
        return_genome_sketch.min_spacing = min_spacing;
        if pseudotax {
            return_genome_sketch.pseudotax_tracked_nonused_kmers = Some(sel.pseudotax);
        }
        Some(return_genome_sketch)
    }
}

#[inline]
fn pair_kmer_single(s1: &[u8]) -> Option<([Marker; 2], [Marker; 2])> {
    let k = std::mem::size_of::<Marker>() * 4;
    if s1.len() < 4 * k + 2 {
        None
    } else {
        let mut kmer_f = 0;
        let mut kmer_g = 0;
        let mut kmer_r = 0;
        let mut kmer_t = 0;
        let halfway = s1.len() / 2;
        // len(s1)/2 + (k-1)* 2 + 2 < len(s1)
        for i in 0..k {
            let nuc_1 = BYTE_TO_SEQ[s1[2 * i] as usize] as Marker;
            let nuc_2 = BYTE_TO_SEQ[s1[2 * i + halfway] as usize] as Marker;
            let nuc_3 = BYTE_TO_SEQ[s1[1 + 2 * i] as usize] as Marker;
            let nuc_4 = BYTE_TO_SEQ[s1[1 + 2 * i + halfway] as usize] as Marker;

            kmer_f <<= 2;
            kmer_f |= nuc_1;

            kmer_r <<= 2;
            kmer_r |= nuc_2;

            kmer_g <<= 2;
            kmer_g |= nuc_3;

            kmer_t <<= 2;
            kmer_t |= nuc_4;
        }
        Some(([kmer_f, kmer_r], [kmer_g, kmer_t]))
    }
}

#[inline]
fn pair_kmer(s1: &[u8], s2: &[u8]) -> Option<([Marker; 2], [Marker; 2])> {
    let k = std::mem::size_of::<Marker>() * 4;
    if s1.len() < 2 * k + 1 || s2.len() < 2 * k + 1 {
        None
    } else {
        let mut kmer_f = 0;
        let mut kmer_g = 0;
        let mut kmer_r = 0;
        let mut kmer_t = 0;
        for i in 0..k {
            let nuc_1 = BYTE_TO_SEQ[s1[2 * i] as usize] as Marker;
            let nuc_2 = BYTE_TO_SEQ[s2[2 * i] as usize] as Marker;
            let nuc_3 = BYTE_TO_SEQ[s1[1 + 2 * i] as usize] as Marker;
            let nuc_4 = BYTE_TO_SEQ[s2[1 + 2 * i] as usize] as Marker;

            kmer_f <<= 2;
            kmer_f |= nuc_1;

            kmer_r <<= 2;
            kmer_r |= nuc_2;

            kmer_g <<= 2;
            kmer_g |= nuc_3;

            kmer_t <<= 2;
            kmer_t |= nuc_4;
        }
        Some(([kmer_f, kmer_r], [kmer_g, kmer_t]))
    }
}

fn dup_removal_lsh_full_exact(
    kmer_counts: &mut FxHashMap<Kmer, u32>,
    kmer_to_pair_set: &mut FxHashSet<(u64, [Marker; 2])>,
    //kmer_to_pair_set: &mut ScalableCuckooFilter<(u64,[Marker;2]), FxHasher>,
    //kmer_to_pair_set: &mut GrowableBloom,
    km: &u64,
    kmer_pair: Option<([Marker; 2], [Marker; 2])>,
    num_dup_removed: &mut usize,
    no_dedup: bool,
    threshold: Option<u32>,
) {
    let c = kmer_counts.entry(*km).or_insert(0);
    let mut c_threshold = u32::MAX;
    if let Some(t) = threshold {
        c_threshold = t;
    }
    if !no_dedup && *c < c_threshold {
        if let Some(doublepairs) = kmer_pair {
            let mut ret = false;
            if kmer_to_pair_set.contains(&(*km, doublepairs.0)) {
                //Need this when using approximate data structures
                if *c > 0 {
                    ret = true;
                }
            } else {
                kmer_to_pair_set.insert((*km, doublepairs.0));
            }
            if kmer_to_pair_set.contains(&(*km, doublepairs.1)) {
                if *c > 0 {
                    ret = true;
                }
            } else {
                kmer_to_pair_set.insert((*km, doublepairs.1));
            }
            if ret {
                *num_dup_removed += 1;
                return;
            }
        }
    }
    *c += 1;
}

fn dup_removal_lsh_full<R: rand::Rng>(
    kmer_counts: &mut FxHashMap<Kmer, u32>,
    //kmer_to_pair_set: &mut FxHashSet<(u64,[Marker;2])>,
    kmer_to_pair_set: &mut ScalableCuckooFilter<(u64, [Marker; 2]), FxHasher, R>,
    //kmer_to_pair_set: &mut GrowableBloom,
    km: &u64,
    kmer_pair: Option<([Marker; 2], [Marker; 2])>,
    num_dup_removed: &mut usize,
    no_dedup: bool,
) {
    let c = kmer_counts.entry(*km).or_insert(0);
    if !no_dedup {
        if let Some(doublepairs) = kmer_pair {
            let mut ret = false;
            if kmer_to_pair_set.contains(&(*km, doublepairs.0)) {
                //Need this when using approximate data structures
                if *c > 0 {
                    ret = true;
                }
            } else {
                kmer_to_pair_set.insert(&(*km, doublepairs.0));
            }
            if kmer_to_pair_set.contains(&(*km, doublepairs.1)) {
                if *c > 0 {
                    ret = true;
                }
            } else {
                kmer_to_pair_set.insert(&(*km, doublepairs.1));
            }
            if ret {
                *num_dup_removed += 1;
                return;
            }
        }
    }
    *c += 1;
}

/// Number of records grouped into one channel message by the reader thread.
/// Batching amortizes the per-message channel overhead down to negligible
/// relative to the k-mer work the consumer does per record.
const READER_BATCH_SIZE: usize = 8192;

/// Maximum number of batches allowed to sit unconsumed in the channel. The
/// reader thread blocks once this many are queued, so it never races more than
/// a few batches ahead of processing. This backpressure keeps memory bounded
/// even for an unbounded piped/streamed input, instead of reading it all at
/// once.
const READER_CHANNEL_BOUND: usize = 4;

/// A message handed from a reader thread to the processing thread.
enum ReaderMsg<T> {
    /// A batch of successfully parsed, owned records, in file order.
    Batch(Vec<T>),
    /// A record failed to parse and the reader was asked to abort on error.
    ParseError,
}

/// Spawn a thread that pulls records from `reader`, turns each into an owned
/// value with `map`, and streams them (batched, in file order) down the
/// returned channel.
///
/// The point is to decouple the reading of a fastx stream -- which for a piped
/// or gzipped input is dominated by IO and decompression -- from the CPU-bound
/// k-mer extraction and dedup that the consumer performs. On a single thread the
/// two ping-pong: the CPU stalls while the next record is read, then IO stalls
/// while the record is processed. Splitting them lets the two overlap.
///
/// A *single* consumer drains the channel in file order, so any order-dependent
/// downstream state (the dedup filters) is updated in exactly the same order as
/// the old single-threaded loop, keeping read sketches byte-for-byte
/// reproducible.
///
/// On a record parse error: if `abort_on_error` is set, a [`ReaderMsg::ParseError`]
/// is sent and the thread stops; otherwise the record is skipped, `warn_msg` (if
/// any) is logged, and reading continues -- matching the pre-existing per-path
/// error handling.
fn spawn_fastx_reader<T, F>(
    mut reader: Box<dyn needletail::parser::FastxReader>,
    mut map: F,
    abort_on_error: bool,
    warn_msg: Option<String>,
) -> std::sync::mpsc::Receiver<ReaderMsg<T>>
where
    T: Send + 'static,
    F: FnMut(&needletail::parser::SequenceRecord) -> T + Send + 'static,
{
    let (tx, rx) = std::sync::mpsc::sync_channel(READER_CHANNEL_BOUND);
    thread::spawn(move || {
        let mut batch: Vec<T> = Vec::with_capacity(READER_BATCH_SIZE);
        while let Some(rec_result) = reader.next() {
            match rec_result {
                Ok(rec) => {
                    batch.push(map(&rec));
                    if batch.len() >= READER_BATCH_SIZE {
                        let full =
                            std::mem::replace(&mut batch, Vec::with_capacity(READER_BATCH_SIZE));
                        // A send error means the consumer hung up (returned
                        // early); stop reading rather than spin.
                        if tx.send(ReaderMsg::Batch(full)).is_err() {
                            return;
                        }
                    }
                }
                Err(_) => {
                    if abort_on_error {
                        let _ = tx.send(ReaderMsg::ParseError);
                        return;
                    } else if let Some(msg) = &warn_msg {
                        warn!("{}", msg);
                    }
                }
            }
        }
        if !batch.is_empty() {
            let _ = tx.send(ReaderMsg::Batch(batch));
        }
    });
    rx
}

/// Per-read marker extraction result for a single-end read, computed off the
/// serial dedup path.
///
/// `extract_markers` (and `pair_kmer*`) scan the whole read and dominate the
/// per-read CPU cost, while the dedup fold that consumes their output only
/// touches the handful of surviving markers but must run in file order (the
/// fixed-seed dedup filters are order-dependent, which is what makes the sketch
/// byte-reproducible). Splitting the two lets the extraction run across rayon
/// workers on a batch while the fold stays single-threaded and ordered.
struct SingleMarkers {
    markers: Vec<u64>,
    kmer_pair: Option<([Marker; 2], [Marker; 2])>,
    seq_len: usize,
}

/// Per-pair marker extraction result for a mate pair (paired or interleaved),
/// computed off the serial dedup path. See [`SingleMarkers`].
struct PairMarkers {
    markers1: Vec<u64>,
    markers2: Vec<u64>,
    kmer_pair: Option<([Marker; 2], [Marker; 2])>,
    len1: usize,
    len2: usize,
}

/// Extract the markers for one single-end read. Pure and side-effect free, so
/// it is safe to run across rayon workers.
fn extract_single(seq: &[u8], c: usize, k: usize) -> SingleMarkers {
    let mut markers = vec![];
    extract_markers(seq, &mut markers, c, k);
    // Reads longer than 400bp are treated as long reads and carry no paired
    // k-mer signature (matches the previous inline behaviour).
    let kmer_pair = if seq.len() > 400 {
        None
    } else {
        pair_kmer_single(seq)
    };
    SingleMarkers {
        markers,
        kmer_pair,
        seq_len: seq.len(),
    }
}

/// Extract the markers for one mate pair. Pure and side-effect free, so it is
/// safe to run across rayon workers.
fn extract_pair(seq1: &[u8], seq2: &[u8], c: usize, k: usize) -> PairMarkers {
    let mut markers1 = vec![];
    let mut markers2 = vec![];
    extract_markers(seq1, &mut markers1, c, k);
    extract_markers(seq2, &mut markers2, c, k);
    PairMarkers {
        kmer_pair: pair_kmer(seq1, seq2),
        len1: seq1.len(),
        len2: seq2.len(),
        markers1,
        markers2,
    }
}

pub fn sketch_pair_sequences(
    read_file1: &str,
    read_file2: &str,
    c: usize,
    k: usize,
    sample_name: Option<String>,
    no_dedup: bool,
    dedup_fpr: f64,
    tolerate_empty: bool,
) -> Option<(SequencesSketch, ReadSketchMeta)> {
    let r1o = parse_fastx_file(read_file1);
    let r2o = parse_fastx_file(read_file2);
    let mut read_sketch = SequencesSketch::new(read_file1.to_string(), c, k, true, sample_name, 0.);
    if r1o.is_err() || r2o.is_err() {
        // Both mates being empty is a legitimate zero-read pair (an SRA with no paired
        // spots); tolerate it when opted in. Only one side empty is a real mismatch.
        let both_empty = matches!(&r1o, Err(e) if e.kind == needletail::errors::ParseErrorKind::EmptyFile)
            && matches!(&r2o, Err(e) if e.kind == needletail::errors::ParseErrorKind::EmptyFile);
        if tolerate_empty && both_empty {
            return Some((read_sketch, ReadSketchMeta { num_reads: 0 }));
        }
        log::error!("Paired end reading failed for '{}' and '{}'. Make sure the files are present or the sequences are valid.", read_file1, read_file2);
        std::process::exit(1);
    }

    let mut num_dup_removed = 0;

    let mut reader1 = r1o.unwrap();
    let mut reader2 = r2o.unwrap();

    //let mut kmer_pair_set = FxHashMap::default();
    let mut kmer_pair_set = FxHashSet::default();
    //let mut kmer_pair_set = GrowableBloom::new(0.001, 1_000_000_0);
    let mut fpr = 0.001;
    if dedup_fpr != 0. {
        fpr = dedup_fpr;
    }
    let mut kmer_pair_set_approx = ScalableCuckooFilterBuilder::new()
        .initial_capacity(1_000_000_0)
        .false_positive_probability(fpr)
        .hasher(FxHasher::default())
        // Fixed-seed RNG so the cuckoo filter's random eviction is deterministic,
        // making paired/interleaved read sketches byte-reproducible run-to-run.
        .rng(rand::rngs::StdRng::seed_from_u64(DEDUP_RNG_SEED))
        .finish();

    let mut mean_read_length: f64 = 0.;
    let mut counter: f64 = 0.;
    // Separate count of mates folded into mean_read_length: only mates long
    // enough to emit k-mers (len >= k) are included, so counter (pairs) and
    // len_counter (k-mer-emitting mates) diverge when a mate is sub-k.
    let mut len_counter: f64 = 0.;

    // Read both mate files on a dedicated thread that zips them and streams
    // owned (R1, R2) sequence pairs over, so IO/decompression of both files
    // overlaps with the k-mer extraction and dedup on this thread instead of
    // ping-ponging. The zip logic preserves the previous behaviour exactly: a
    // parse error on R1 aborts (`return None`); a missing or errored R2 for a
    // present R1, or a shorter R2 file, silently drops the unpaired R1 tail;
    // exhausting R1 ends the stream. A single consumer keeps pair/dedup order
    // identical to the old loop.
    let rx: std::sync::mpsc::Receiver<ReaderMsg<(Vec<u8>, Vec<u8>)>> = {
        let (tx, rx) = std::sync::mpsc::sync_channel(READER_CHANNEL_BOUND);
        thread::spawn(move || {
            let mut batch: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(READER_BATCH_SIZE);
            loop {
                let n1 = reader1.next();
                let n2 = reader2.next();
                let Some(rec1_o) = n1 else { break };
                let rec1 = match rec1_o {
                    Ok(rec1) => rec1,
                    Err(_) => {
                        let _ = tx.send(ReaderMsg::ParseError);
                        return;
                    }
                };
                if let Some(Ok(rec2)) = n2 {
                    batch.push((rec1.seq().to_vec(), rec2.seq().to_vec()));
                    if batch.len() >= READER_BATCH_SIZE {
                        let full =
                            std::mem::replace(&mut batch, Vec::with_capacity(READER_BATCH_SIZE));
                        if tx.send(ReaderMsg::Batch(full)).is_err() {
                            return;
                        }
                    }
                }
            }
            if !batch.is_empty() {
                let _ = tx.send(ReaderMsg::Batch(batch));
            }
        });
        rx
    };

    for msg in rx {
        let pairs = match msg {
            ReaderMsg::Batch(pairs) => pairs,
            ReaderMsg::ParseError => return None,
        };
        // Extract markers for every pair in the batch across rayon workers.
        // `collect` preserves file order, so the serial dedup fold below stays
        // byte-identical to processing the pairs one at a time.
        let extracted: Vec<PairMarkers> = pairs
            .par_iter()
            .map(|(seq1, seq2)| extract_pair(seq1, seq2, c, k))
            .collect();
        for pm in &extracted {
            // Moving average over both mates (not just R1) so
            // asymmetric mate lengths are handled correctly. Mates
            // shorter than k emit no k-mers, so they are excluded to
            // avoid biasing the coverage correction and driving
            // `read_length - k + 1` non-positive in contain.rs.
            //
            // Known limitation: for short-insert libraries whose
            // mates overlap, R2's overlapping markers are deduped
            // against R1 below, so the full R2 length counted here
            // slightly overstates the length backing the k-mer
            // observations, mildly inflating the -u / read-count
            // estimates. Left as-is: at default c most reads carry
            // no marker, so weighting length by surviving markers
            // would itself bias the mean toward longer reads.
            counter += 1.;
            for mate_len in [pm.len1, pm.len2] {
                if mate_len >= k {
                    len_counter += 1.;
                    mean_read_length += (mate_len as f64 - mean_read_length) / len_counter;
                }
            }

            for km in pm.markers1.iter() {
                if dedup_fpr == 0. {
                    dup_removal_lsh_full_exact(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                        None,
                    );
                } else {
                    dup_removal_lsh_full(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set_approx,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                    );
                }
                //dup_removal_lsh(&mut read_sketch.kmer_counts, &mut kmer_pair_set, km, kmer_pair, &mut num_dup_removed, no_dedup);
            }
            for km in pm.markers2.iter() {
                if pm.markers1.contains(km) {
                    continue;
                }
                if dedup_fpr == 0. {
                    dup_removal_lsh_full_exact(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                        None,
                    );
                } else {
                    dup_removal_lsh_full(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set_approx,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                    );
                }
                //dup_removal_lsh(&mut read_sketch.kmer_counts, &mut kmer_pair_set, km, kmer_pair, &mut num_dup_removed, no_dedup);
            }
        }
    }
    let percent = (num_dup_removed as f64)
        / ((read_sketch.kmer_counts.values().sum::<u32>() as f64) + num_dup_removed as f64)
        * 100.;
    log::debug!(
        "Number of sketched k-mers removed due to read duplication for {}: {}. Percentage: {:.2}%",
        read_sketch.file_name,
        num_dup_removed,
        percent,
    );
    read_sketch.mean_read_length = mean_read_length;
    Some((
        read_sketch,
        ReadSketchMeta {
            num_reads: counter as u64,
        },
    ))
}

fn base_read_name(id: &[u8]) -> String {
    let full = std::str::from_utf8(id).unwrap_or("");
    let first_token = full.split_whitespace().next().unwrap_or(full);
    first_token
        .strip_suffix("/1")
        .or_else(|| first_token.strip_suffix("/2"))
        .or_else(|| first_token.strip_suffix(".1"))
        .or_else(|| first_token.strip_suffix(".2"))
        .unwrap_or(first_token)
        .to_string()
}

pub fn sketch_interleaved_sequences(
    read_file: &str,
    c: usize,
    k: usize,
    sample_name: Option<String>,
    no_dedup: bool,
    dedup_fpr: f64,
    tolerate_empty: bool,
) -> Option<(SequencesSketch, ReadSketchMeta)> {
    let reader = parse_fastx_file(read_file);
    if let Err(e) = &reader {
        // A zero-read interleaved stream is a valid empty input when the caller opts in.
        if tolerate_empty && e.kind == needletail::errors::ParseErrorKind::EmptyFile {
            return Some((
                SequencesSketch::new(read_file.to_string(), c, k, true, sample_name, 0.),
                ReadSketchMeta { num_reads: 0 },
            ));
        }
        log::error!(
            "Interleaved paired-end reading failed for '{}'. Make sure the file is present and valid.",
            read_file
        );
        std::process::exit(1);
    }

    let reader = reader.unwrap();
    let mut read_sketch = SequencesSketch::new(read_file.to_string(), c, k, true, sample_name, 0.);
    let mut num_dup_removed = 0;
    let mut kmer_pair_set = FxHashSet::default();
    let mut fpr = 0.001;
    if dedup_fpr != 0. {
        fpr = dedup_fpr;
    }
    let mut kmer_pair_set_approx = ScalableCuckooFilterBuilder::new()
        .initial_capacity(1_000_000_0)
        .false_positive_probability(fpr)
        .hasher(FxHasher::default())
        // Fixed-seed RNG so the cuckoo filter's random eviction is deterministic,
        // making paired/interleaved read sketches byte-reproducible run-to-run.
        .rng(rand::rngs::StdRng::seed_from_u64(DEDUP_RNG_SEED))
        .finish();

    let mut mean_read_length: f64 = 0.;
    let mut counter: f64 = 0.;
    // See sketch_pair_sequences: only mates that can emit k-mers (len >= k) are
    // folded into mean_read_length, so this diverges from counter (pairs).
    let mut len_counter: f64 = 0.;
    let mut pending: Option<(String, Vec<u8>)> = None;

    // Decode interleaved records on a reader thread so IO/decompression overlaps
    // with the k-mer processing below. Each record's canonical name and owned
    // sequence are computed on the reader thread and streamed over; a parse
    // error aborts (mirroring the previous `return None`). The single consumer
    // preserves file order, so mate pairing and dedup are unchanged.
    let rx = spawn_fastx_reader(
        reader,
        |rec| (base_read_name(rec.id()), rec.seq().to_vec()),
        true,
        None,
    );
    for msg in rx {
        let records = match msg {
            ReaderMsg::Batch(records) => records,
            ReaderMsg::ParseError => return None,
        };
        // Pair consecutive mates serially (carrying `pending` across batches),
        // validating that each pair's names match. This is cheap (name compare
        // plus moving the owned sequences) and keeps the pairing deterministic.
        let mut mate_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(records.len() / 2 + 1);
        for (current_name, current_seq) in records {
            if let Some((prev_name, prev_seq)) = pending.take() {
                if prev_name != current_name {
                    log::error!(
                    "Interleaved file '{}' has non-matching consecutive read names '{}' and '{}'.",
                    read_file,
                    prev_name,
                    current_name
                );
                    std::process::exit(1);
                }
                mate_pairs.push((prev_seq, current_seq));
            } else {
                pending = Some((current_name, current_seq));
            }
        }
        // Extract markers for the paired mates across rayon workers; `collect`
        // preserves order so the serial dedup fold below stays byte-identical to
        // processing the pairs one at a time.
        let extracted: Vec<PairMarkers> = mate_pairs
            .par_iter()
            .map(|(seq1, seq2)| extract_pair(seq1, seq2, c, k))
            .collect();
        for pm in &extracted {
            counter += 1.;
            // Average over both mates so asymmetric mate lengths are handled
            // correctly; exclude mates shorter than k since they emit no k-mers.
            // Same short-insert overlap limitation as sketch_pair_sequences.
            for mate_len in [pm.len1, pm.len2] {
                if mate_len >= k {
                    len_counter += 1.;
                    mean_read_length += (mate_len as f64 - mean_read_length) / len_counter;
                }
            }

            for km in pm.markers1.iter() {
                if dedup_fpr == 0. {
                    dup_removal_lsh_full_exact(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                        None,
                    );
                } else {
                    dup_removal_lsh_full(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set_approx,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                    );
                }
            }
            for km in pm.markers2.iter() {
                if pm.markers1.contains(km) {
                    continue;
                }
                if dedup_fpr == 0. {
                    dup_removal_lsh_full_exact(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                        None,
                    );
                } else {
                    dup_removal_lsh_full(
                        &mut read_sketch.kmer_counts,
                        &mut kmer_pair_set_approx,
                        km,
                        pm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                    );
                }
            }
        }
    }

    if let Some((name, _)) = pending {
        log::error!(
            "Interleaved file '{}' ended with an unpaired read '{}'.",
            read_file,
            name
        );
        std::process::exit(1);
    }

    let percent = (num_dup_removed as f64)
        / ((read_sketch.kmer_counts.values().sum::<u32>() as f64) + num_dup_removed as f64)
        * 100.;
    log::debug!(
        "Number of sketched k-mers removed due to read duplication for {}: {}. Percentage: {:.2}%",
        read_sketch.file_name,
        num_dup_removed,
        percent,
    );
    read_sketch.mean_read_length = mean_read_length;
    Some((
        read_sketch,
        ReadSketchMeta {
            num_reads: counter as u64,
        },
    ))
}

pub fn sketch_sequences_needle(
    read_file: &str,
    c: usize,
    k: usize,
    sample_name: Option<String>,
    no_dedup: bool,
    tolerate_empty: bool,
) -> Option<(SequencesSketch, ReadSketchMeta)> {
    let mut kmer_map = HashMap::default();
    let ref_file = &read_file;
    let reader = parse_fastx_file(ref_file);
    let mut mean_read_length = 0.;
    let mut counter = 0.;
    let mut kmer_to_pair_table = FxHashSet::default();
    let mut num_dup_removed = 0;

    if let Err(e) = &reader {
        // An empty input (zero reads) is a legitimate stream, not a corrupt file --
        // e.g. a FIFO fed by an SRA that has no unpaired reads. When the caller opts in,
        // treat it as a valid zero-read sketch rather than a failure.
        if tolerate_empty && e.kind == needletail::errors::ParseErrorKind::EmptyFile {
            return Some((
                SequencesSketch::new(read_file.to_string(), c, k, false, sample_name, 0.),
                ReadSketchMeta { num_reads: 0 },
            ));
        }
        warn!("{} is not a valid fasta/fastq file; skipping.", ref_file);
        return None;
    } else {
        let reader = reader.unwrap();
        // Read (and decompress) records on a dedicated thread so that IO
        // overlaps with the k-mer extraction and dedup below, instead of the
        // two ping-ponging on one thread. Invalid records are skipped with a
        // warning, matching the previous behaviour, so the reader does not
        // abort. Owned sequence bytes are streamed over so the consumer can work
        // without borrowing the reader's buffer.
        let rx = spawn_fastx_reader(
            reader,
            |record| record.seq().to_vec(),
            false,
            Some(format!("File {} is not a valid fasta/fastq file", ref_file)),
        );
        for msg in rx {
            let seqs = match msg {
                ReaderMsg::Batch(seqs) => seqs,
                // abort_on_error is false, so ParseError is never sent here.
                ReaderMsg::ParseError => continue,
            };
            // Extract markers for every read in the batch across rayon workers;
            // `collect` preserves file order so the serial dedup fold below is
            // byte-identical to processing the reads one at a time.
            let extracted: Vec<SingleMarkers> = seqs
                .par_iter()
                .map(|seq| extract_single(seq, c, k))
                .collect();
            for sm in extracted {
                for km in sm.markers {
                    dup_removal_lsh_full_exact(
                        &mut kmer_map,
                        &mut kmer_to_pair_table,
                        &km,
                        sm.kmer_pair,
                        &mut num_dup_removed,
                        no_dedup,
                        Some(MAX_DEDUP_COUNT),
                    );
                }
                //moving average
                counter += 1.;
                mean_read_length =
                    mean_read_length + ((sm.seq_len as f64) - mean_read_length) / counter;
            }
        }
    }

    Some((
        SequencesSketch {
            kmer_counts: kmer_map,
            file_name: read_file.to_string(),
            c,
            k,
            paired: false,
            sample_name,
            mean_read_length,
        },
        ReadSketchMeta {
            num_reads: counter as u64,
        },
    ))
}
