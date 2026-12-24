use crate::constants::*;
use crate::twostage_db::SmallGenomeMode;
use clap::{Args, Parser, Subcommand};

/// How `profile` resolves k-mers shared between several candidate genomes.
#[derive(clap::ArgEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReassignMode {
    /// sylph's original rule: every shared k-mer, with its whole count, goes to the
    /// candidate with the highest ANI.
    WinnerTakeAll,
    /// Coverage-aware EM: a shared k-mer's count is deconvolved into per-genome
    /// shares, using each genome's coverage and k-mer presence rate.
    Em,
}

#[derive(Parser)]
#[clap(
    author,
    version,
    about = "Ultrafast genome ANI queries and taxonomic profiling for metagenomic shotgun samples.\n\n--- Preparing inputs by sketching (indexing)\n## fastq (reads) and fasta (genomes all at once)\n## *.sylsp found in -d; *.syldb given by -o\nsylph sketch -t 5 sample1.fq sample2.fq genome1.fa genome2.fa -o genome1+genome2 -d sample_dir\n\n## paired-end reads\nsylph sketch -1 a_1.fq b_1.fq -2 b_2.fq b_2.fq -d paired_sketches\n\n--- Nearest neighbour containment ANI\nsylph query *.syldb *.sylsp > all-to-all-query.tsv\n\n--- Taxonomic profiling with relative abundances and ANI\nsylph profile *.syldb *.sylsp > all-to-all-profile.tsv",
    arg_required_else_help = true,
    disable_help_subcommand = true
)]
pub struct Cli {
    #[clap(subcommand)]
    pub mode: Mode,
}

#[derive(Subcommand)]
pub enum Mode {
    /// Sketch sequences into samples (reads) and databases (genomes). Each sample.fq -> sample.sylsp. All *.fa -> *.syldb.
    #[clap(display_order = 1)]
    Sketch(SketchArgs),
    /// Coverage-adjusted ANI querying between databases and samples.
    #[clap(display_order = 3)]
    Query(ContainArgs),
    ///Species-level taxonomic profiling with abundances and ANIs.
    #[clap(display_order = 2)]
    Profile(ContainArgs),
    ///Inspect sketched .syldb and .sylsp files.
    #[clap(arg_required_else_help = true, display_order = 4)]
    Inspect(InspectArgs),
    /// Merge multiple sample sketches into one.
    #[clap(arg_required_else_help = true, display_order = 5)]
    Merge(MergeArgs),
    ///Build a k-mer dereplicated reference database (.sylref) for reference-delta sample compression.
    #[clap(arg_required_else_help = true, display_order = 6)]
    RefBuild(RefBuildArgs),
    ///Compress sample sketches against a reference DB (.sylsp -> .sylspr), or --decompress to reverse.
    #[clap(arg_required_else_help = true, display_order = 6)]
    RefCompress(RefCompressArgs),
    ///Convert a standard database (.syldb), or genome FASTA files, into a two-stage seekable database for `profile --two-stage`: a .syl2db (sylph-compatible; the default), or, when -o ends in .syl3db, from FASTA a repeat-tracking .syl3db (needed by `profile --reassign em`).
    // `convert-db-two-screen` is what upstream sylph calls this, kept as a hidden alias
    // so a command line written for either tool runs on both.
    #[clap(
        arg_required_else_help = true,
        display_order = 7,
        alias = "convert-db-two-screen"
    )]
    DbConvert(DbConvertArgs),
    ///Add new genomes to an existing two-stage database (.syl2db/.syl3db) without rebuilding it from scratch.
    #[clap(arg_required_else_help = true, display_order = 7)]
    DbAdd(DbAddArgs),
}

#[derive(Args)]
pub struct DbAddArgs {
    #[clap(
        short = 'D',
        long = "database",
        help = "Existing two-stage database (*.syl2db/*.syl3db) to add genomes to"
    )]
    pub database: String,
    #[clap(
        multiple = true,
        help = "Genome database sketches (*.syldb/*.syldbc) whose genomes are added. They must have been sketched with the same -c and -k as the existing database."
    )]
    pub files: Vec<String>,
    #[clap(
        multiple = true,
        short = 'g',
        long = "genomes",
        help = "Genomes in fasta format, sketched here at the existing database's -c and -k"
    )]
    pub genomes: Vec<String>,
    #[clap(
        multiple = true,
        long = "transcriptomes",
        help = "Assembled transcriptomes in fasta format, sketched here at the existing database's -c and -k, every k-mer taken to be single-copy (see `db-convert --transcriptomes`)"
    )]
    pub transcriptomes: Vec<String>,
    #[clap(
        short = 'o',
        long = "output",
        help = "Write the grown database here (the database's own .syl2db/.syl3db suffix appended; the format is kept) instead of updating --database in place. In-place updates are written to a temporary file and renamed, so an interrupted run leaves the original intact."
    )]
    pub output: Option<String>,
    #[clap(
        long = "skip-existing",
        help = "Silently skip genomes whose file name is already in the database instead of exiting with an error"
    )]
    pub skip_existing: bool,
    #[clap(
        long = "no-verify",
        help = "Skip the whole-file checksum verification of the existing database. Verifying reads it end to end (growing it otherwise only reads each dense block once anyway), and refusing to build on a corrupt database is usually what you want."
    )]
    pub no_verify: bool,
    #[clap(
        long = "min-spacing",
        help = "Minimum spacing between selected k-mers when sketching -g genomes. Default: the value the existing database's genomes were sketched with, so the added genomes match."
    )]
    pub min_spacing_kmer: Option<usize>,
    #[clap(long="min-sparse-kmers", default_value_t = SPARSE_TARGET_MIN_DEFAULT, help = "Only with --small-genome-screen loosen: minimum stage-1 sparse/screen k-mers for the genomes being added (see `db-convert --min-sparse-kmers`). The existing genomes keep the screen k-mers they were built with. Must be >= 1.")]
    pub min_sparse_kmers: usize,
    #[clap(long="small-genome-screen", arg_enum, default_value_t = SmallGenomeMode::Profile, help = "How genomes being added that are too small to reach --min-sparse-kmers screen k-mers are handled (see `db-convert --small-genome-screen`). `none` and `profile` (default) store no floor, so nothing is widened and `profile` recovers small genomes reader-side; `loosen` stores one.")]
    pub small_genome_screen: SmallGenomeMode,
    #[clap(
        short,
        long = "threads",
        default_value_t = 3,
        help = "Number of threads"
    )]
    pub threads: usize,
    #[clap(long = "trace", help = "Trace output")]
    pub trace: bool,
    #[clap(long = "debug", help = "Debug output")]
    pub debug: bool,
}

#[derive(Args)]
pub struct DbConvertArgs {
    #[clap(
        multiple = true,
        help = "Standard genome database sketches (*.syldb, or compressed *.syldbc) to convert. These carry no repeated-k-mer information, so a database built from any of them is version 3, which `profile --reassign em` does not accept; use -g/--gl for that."
    )]
    pub files: Vec<String>,
    #[clap(
        multiple = true,
        short = 'g',
        long = "genomes",
        help_heading = "GENOME INPUT",
        help = "Genomes in fasta format, sketched here. When every genome comes from FASTA, the database can be a .syl3db (-o ending in .syl3db), which also records each genome's repeated k-mers, as `profile --reassign em` and --detect-missing-relatives require."
    )]
    pub genomes: Vec<String>,
    #[clap(
        long = "gl",
        help_heading = "GENOME INPUT",
        help = "Newline delimited file of genome fastas, as for -g"
    )]
    pub list_genomes: Option<String>,
    #[clap(
        multiple = true,
        long = "transcriptomes",
        help_heading = "GENOME INPUT",
        help = "Assembled transcriptomes in fasta format, each sketched as one database entry like a genome, except that every k-mer is taken to be single-copy: splice variants of one locus share sequence, so a k-mer seen in several transcripts is kept (once) rather than dropped as a repeat, and no repeats are recorded. The entry's size is its total length scaled by its distinct/total sampled k-mer ratio, an estimate of its non-redundant sequence. Can be mixed with -g genomes, including in a .syl3db (see -o)."
    )]
    pub transcriptomes: Vec<String>,
    #[clap(
        long = "tl",
        help_heading = "GENOME INPUT",
        help = "Newline delimited file of transcriptome fastas, as for --transcriptomes"
    )]
    pub list_transcriptomes: Option<String>,
    #[clap(
        short,
        default_value_t = 31,
        help_heading = "GENOME INPUT",
        help = "Value of k for -g/--gl genomes. Only k = 21, 31 are currently supported"
    )]
    pub k: usize,
    #[clap(
        short,
        default_value_t = 200,
        help_heading = "GENOME INPUT",
        help = "Subsampling rate for -g/--gl genomes"
    )]
    pub c: usize,
    #[clap(
        long = "min-spacing",
        default_value_t = 30,
        help_heading = "GENOME INPUT",
        help = "Minimum spacing between selected k-mers on -g/--gl genomes"
    )]
    pub min_spacing_kmer: usize,
    #[clap(
        short = 'o',
        long = "output",
        help = "Output two-stage database name. A sylph-compatible .syl2db is written by default (.syl2db appended unless the name already ends in it). Ending the name in .syl3db instead writes one that also records each genome's repeated k-mers, as `profile --reassign em` requires; that needs every genome given as FASTA (-g/--gl/--transcriptomes/--tl). With --sharded, the output directory, used as given."
    )]
    pub output: String,
    #[clap(
        long = "sharded",
        value_name = "SIZE",
        conflicts_with_all = &["genomes", "list-genomes", "transcriptomes", "list-transcriptomes"],
        help = "Instead of building a database, split an existing one (a single .syl2db or .syl3db given as the input) into a directory (-o) of files none larger than SIZE, e.g. 5G (binary units: K, M, G, T = 1024^1..4 bytes), so it fits in container image layers. The directory holds a CONTENTS.json, a main file (stage-1 screen index and genome metadata), and the genomes' dense blocks in shards, small genomes together in their own shard(s) so they are read in one go when the database is opened. Give the directory to `profile` and `inspect` in place of the database file; profiles are identical. Exits with an error, before writing anything, if some genome's dense block or the main file alone is larger than SIZE."
    )]
    pub sharded: Option<String>,
    #[clap(long="screen-c", default_value_t = SCREEN_C_DEFAULT, help = "Subsampling rate -c of the small in-memory stage-1 SCREEN index (the bincoded sparse hashes). Must be >= the database -c. A coarser (larger) value gives a smaller/faster screen index. The dense per-genome blocks always keep every k-mer at the database -c.")]
    pub screen_c: usize,
    #[clap(long="small-genome-screen", arg_enum, default_value_t = SmallGenomeMode::Profile, help = "How genomes too small to reach --min-sparse-kmers screen k-mers at --screen-c (viruses, plasmids, short contigs) are handled. `profile` (default) and `none`: no floor is stored, so the stage-1 index stays small and fast however many small genomes there are; `profile` screens them reader-side instead, by reading their smallest dense k-mers back out of the database when it is opened (see `profile --screen-small-genomes`). `loosen`: give each its --min-sparse-kmers smallest k-mers and widen the whole index to the densest rate any genome needed, which slows the screen of every sample (upstream sylph's behaviour).")]
    pub small_genome_screen: SmallGenomeMode,
    #[clap(long="min-sparse-kmers", default_value_t = SPARSE_TARGET_MIN_DEFAULT, help = "Only with --small-genome-screen loosen: minimum stage-1 sparse/screen k-mers per genome; genomes whose nominal --screen-c subsample would fall short use a denser, genome-specific screen rate to reach this floor (or all of their dense k-mers if they have fewer than this to begin with). Must be >= 1.")]
    pub min_sparse_kmers: usize,
    #[clap(
        short,
        long = "threads",
        default_value_t = 3,
        help = "Number of threads"
    )]
    pub threads: usize,
    #[clap(long = "trace", help = "Trace output")]
    pub trace: bool,
    #[clap(long = "debug", help = "Debug output")]
    pub debug: bool,
}

#[derive(Args)]
pub struct RefBuildArgs {
    #[clap(
        multiple = true,
        help = "Genome database sketches (*.syldb) to build the reference from"
    )]
    pub files: Vec<String>,
    #[clap(
        short = 'T',
        long = "taxonomy",
        help_heading = "INPUT",
        help = "TSV with one line per genome: <genome_file_name><TAB><species><TAB><rep|strain>. The genome name matches the sketched path or its basename. Genomes absent from the file are treated as their own single-genome species representative. Strains of a species are placed contiguously, representatives first."
    )]
    pub taxonomy: Option<String>,
    #[clap(
        long = "genome-order",
        help_heading = "INPUT",
        help = "File listing genome file names (or basenames), one per line, in the order the owner-assignment pass should see them. This decides which of several same-tier genomes owns a k-mer too few genomes share to go in the shared pool (see --pool-min-genomes); by default that is the order the sketches sit in their .syldb, which `sketch` does not make reproducible. Giving the same order makes two builds identical. Must list every input genome exactly once."
    )]
    pub genome_order: Option<String>,
    #[clap(
        short = 'o',
        long = "output",
        help = "Output reference database name (.sylref appended)"
    )]
    pub output: String,
    #[clap(
        long = "sparse-c",
        default_value_t = REF_SPARSE_C_DEFAULT,
        help = "FracMinHash -c used for the stage-1 sparse MPHF index. Defaults to c=3000; larger values make the sparse index smaller but coarser. Values denser than the input DB -c are clamped to the DB -c."
    )]
    pub sparse_c: usize,
    #[clap(
        long = "sparse-subsample",
        hide = true,
        help = "Deprecated compatibility alias for the old modulo sparse selector; ignored by the c-scaled sparse MPHF reference format."
    )]
    pub sparse_div_compat: Option<u64>,
    #[clap(
        long = "pool-min-genomes",
        default_value_t = 3,
        help = "Minimum number of same-tier genomes required before a k-mer is placed in the shared pool. With 3, k-mers shared by exactly two reps/strains are assigned to the first such genome instead of the pool."
    )]
    pub pool_min_genomes: u32,
    #[clap(
        long = "store-genomes",
        help = "Store the nucleotide sequence (2-bit packed) of every species representative in the .sylref. This enables single-substitution error-k-mer encoding in `ref-compress`, which losslessly recodes sequencing-error hashes much more compactly. Adds ~1/4 byte per genome base to the reference."
    )]
    pub store_genomes: bool,
    #[clap(
        long = "max-ram",
        help = "Approximate peak RAM target (GB) for building. Sizes the number of on-disk partitions the build streams through; a soft target, not a hard limit."
    )]
    pub max_ram: Option<usize>,
    #[clap(
        long = "tmp-dir",
        help = "Directory for build scratch files (needs roughly the input database size of free space). Default: alongside the output."
    )]
    pub tmp_dir: Option<String>,
    #[clap(
        short,
        long = "threads",
        default_value_t = 3,
        help = "Number of threads"
    )]
    pub threads: usize,
    #[clap(long = "trace", help = "Trace output")]
    pub trace: bool,
}

#[derive(Args)]
pub struct RefCompressArgs {
    #[clap(
        multiple = true,
        help = "Sample sketches (*.sylsp) to compress, or (*.sylspr) with --decompress"
    )]
    pub files: Vec<String>,
    #[clap(
        short = 'r',
        long = "reference",
        help = "Reference database (*.sylref) produced by `weebill ref-build`"
    )]
    pub ref_db: Option<String>,
    #[clap(
        long = "decompress",
        help = "Reverse the operation: reconstruct *.sylsp from *.sylspr"
    )]
    pub decompress: bool,
    #[clap(
        long = "inspect",
        help = "Inspect reference-delta sketches (*.sylspr) and report metadata plus encoded section sizes"
    )]
    pub inspect: bool,
    #[clap(
        long = "verify",
        help = "Verify existing *.sylspr inputs by decompressing them and requiring exact equality to the original sketch path stored in each file"
    )]
    pub verify: bool,
    #[clap(
        short = 'd',
        long = "output-directory",
        default_value = "./",
        help = "Output directory"
    )]
    pub output_dir: String,
    #[clap(
        short,
        long = "threads",
        default_value_t = 3,
        help = "Number of threads"
    )]
    pub threads: usize,
    #[clap(
        long = "ref-screen-ani",
        default_value_t = REF_SCREEN_ANI_DEFAULT,
        help = "Minimum sparse-stage naive ANI (0-100) for a reference genome to be decoded during compression. Lower values improve compression for distant/low-signal samples at higher CPU cost."
    )]
    pub ref_screen_ani: f64,
    #[clap(
        long = "min-dense-kmers-for-error",
        default_value_t = MIN_DENSE_KMERS_FOR_ERROR_DEFAULT,
        help = "Minimum dense exact k-mer hits a hit genome must have before it is scanned for single-substitution error k-mers."
    )]
    pub min_dense_kmers_for_error: usize,
    #[clap(
        long = "min-coverage-for-error",
        default_value_t = MIN_COVERAGE_FOR_ERROR_DEFAULT,
        help = "Minimum estimated coverage depth a hit genome must have before it is scanned for single-substitution error k-mers. Scanning a genome costs a pass over its sequence regardless of how deeply it is covered, while the error k-mers recovered scale with depth, so shallow genomes cost the same and pay back almost nothing."
    )]
    pub min_coverage_for_error: f64,
    #[clap(
        long = "min-error-kmer-shrink",
        default_value_t = MIN_ERROR_SHRINK_DEFAULT,
        help = "Minimum fraction (0-1) by which the error-k-mer scan must be predicted to shrink the output before it is run at all. The scan has a fixed cost that scales with the sample's novel k-mers, so on a diverse, shallowly-covered sample (soil) it can spend minutes to take 2% off the file, while on a high-coverage sample (human gut) it takes a fifth off in seconds. Lower it to trade time for space."
    )]
    pub min_error_shrink: f64,
    #[clap(
        long = "no-error-kmer",
        help = "Disable single-substitution error-k-mer encoding during compression. Stops after dense k-mer partitioning and stores remaining hashes as novel k-mers."
    )]
    pub no_error_kmer: bool,
    #[clap(
        long = "telemetry",
        help = "Write ref-compress screening telemetry TSV to this path. Reports sparse hit counts, assigned exact k-mers, and error k-mers per hit genome."
    )]
    pub telemetry: Option<String>,
    #[clap(long = "trace", help = "Trace output")]
    pub trace: bool,
    #[clap(long = "debug", help = "Debug output")]
    pub debug: bool,
}

#[derive(Args, Default)]
pub struct SketchArgs {
    #[clap(
        multiple = true,
        help_heading = "INPUT",
        help = "fasta/fastq files; gzip optional. Default: fastq file produces a sample sketch (*.sylsp) while fasta files are combined into a database (*.syldb)."
    )]
    pub files: Vec<String>,
    #[clap(
        short = 'o',
        long = "out-name-db",
        default_value = "database",
        help_heading = "OUTPUT",
        help = "Output name for database sketch (with .syldb appended)"
    )]
    pub db_out_name: String,
    #[clap(
        short = 'd',
        long = "sample-output-directory",
        default_value = "./",
        help_heading = "OUTPUT",
        help = "Output directory for sample sketches"
    )]
    pub sample_output_dir: String,
    #[clap(
        long = "compressed-output",
        help_heading = "OUTPUT",
        help = "Like -o, but writes a compressed database sketch (with .syldbc appended). Compressed sketches are smaller on disk and readable by query/profile/inspect"
    )]
    pub compressed_db_out_name: Option<String>,
    #[clap(
        long = "compressed-database",
        help_heading = "OUTPUT",
        help = "Like -d, but writes compressed sample sketches (with .sylspc appended). Compressed sketches are smaller on disk and readable by query/profile/inspect"
    )]
    pub compressed_sample_output_dir: Option<String>,
    #[clap(
        long = "reference",
        help_heading = "OUTPUT",
        help = "Reference database (*.sylref from `weebill ref-build`) used to write sample sketches directly as *.sylspr"
    )]
    pub reference: Option<String>,
    #[clap(
        long = "ref-screen-ani",
        default_value_t = REF_SCREEN_ANI_DEFAULT,
        help_heading = "OUTPUT",
        help = "Minimum sparse-stage naive ANI (0-100) for a reference genome to be decoded during --reference compression. Lower values improve compression for distant/low-signal samples at higher CPU cost."
    )]
    pub ref_screen_ani: f64,
    #[clap(
        long = "min-dense-kmers-for-error",
        default_value_t = MIN_DENSE_KMERS_FOR_ERROR_DEFAULT,
        help_heading = "OUTPUT",
        help = "Minimum dense exact k-mer hits a hit genome must have before it is scanned for single-substitution error k-mers during --reference compression."
    )]
    pub min_dense_kmers_for_error: usize,
    #[clap(
        long = "min-coverage-for-error",
        default_value_t = MIN_COVERAGE_FOR_ERROR_DEFAULT,
        help_heading = "OUTPUT",
        help = "Minimum estimated coverage depth a hit genome must have before it is scanned for single-substitution error k-mers during --reference compression. Scanning a genome costs a pass over its sequence regardless of how deeply it is covered, while the error k-mers recovered scale with depth, so shallow genomes cost the same and pay back almost nothing."
    )]
    pub min_coverage_for_error: f64,
    #[clap(
        long = "min-error-kmer-shrink",
        default_value_t = MIN_ERROR_SHRINK_DEFAULT,
        help_heading = "OUTPUT",
        help = "Minimum fraction (0-1) by which the error-k-mer scan must be predicted to shrink the output before it is run at all. The scan has a fixed cost that scales with the sample's novel k-mers, so on a diverse, shallowly-covered sample (soil) it can spend minutes to take 2% off the file, while on a high-coverage sample (human gut) it takes a fifth off in seconds. Lower it to trade time for space."
    )]
    pub min_error_shrink: f64,
    #[clap(
        long = "no-error-kmer",
        help_heading = "OUTPUT",
        help = "Disable single-substitution error-k-mer encoding during --reference compression. Stops after dense k-mer partitioning and stores remaining hashes as novel k-mers."
    )]
    pub no_error_kmer: bool,
    #[clap(
        short,
        long = "individual-records",
        help_heading = "GENOME INPUT",
        help = "Use individual records (contigs) for database construction"
    )]
    pub individual: bool,
    #[clap(
        multiple = true,
        short,
        long = "reads",
        help_heading = "SINGLE-END INPUT",
        help = "Single-end fasta/fastq reads"
    )]
    pub reads: Option<Vec<String>>,
    #[clap(
        multiple = true,
        short = 'g',
        long = "genomes",
        help_heading = "GENOME INPUT",
        help = "Genomes in fasta format"
    )]
    pub genomes: Option<Vec<String>>,
    #[clap(
        multiple = true,
        long = "transcriptomes",
        help_heading = "GENOME INPUT",
        help = "Assembled transcriptomes in fasta format, each sketched as one database entry like a genome, except that every k-mer is taken to be single-copy: splice variants of one locus share sequence, so a k-mer seen in several transcripts is kept (once) rather than dropped as a repeat, and no repeats are recorded. The entry's size is its total length scaled by its distinct/total sampled k-mer ratio, an estimate of its non-redundant sequence."
    )]
    pub transcriptomes: Option<Vec<String>>,
    #[clap(
        long = "tl",
        help_heading = "GENOME INPUT",
        help = "Newline delimited file; inputs assumed transcriptomes (see --transcriptomes)"
    )]
    pub list_transcriptomes: Option<String>,
    #[clap(
        short,
        long = "list",
        help_heading = "INPUT",
        help = "Newline delimited file with inputs; fastas -> database, fastq -> sample"
    )]
    pub list_sequence: Option<String>,
    #[clap(
        long = "rl",
        hidden = true,
        help_heading = "SINGLE-END INPUT",
        help = "Newline delimited file; inputs assumed reads"
    )]
    pub list_reads: Option<String>,
    #[clap(
        long = "gl",
        help_heading = "GENOME INPUT",
        help = "Newline delimited file; inputs assumed genomes"
    )]
    pub list_genomes: Option<String>,
    #[clap(
        long = "l1",
        help_heading = "PAIRED-END INPUT",
        help = "Newline delimited file; inputs are first pair of PE reads"
    )]
    pub list_first_pair: Option<String>,
    #[clap(
        long = "l2",
        help_heading = "PAIRED-END INPUT",
        help = "Newline delimited file; inputs are second pair of PE reads"
    )]
    pub list_second_pair: Option<String>,
    #[clap(
        long = "lS",
        help_heading = "INPUT",
        help = "Newline delimited file; read sketches are renamed to given sample names"
    )]
    pub list_sample_names: Option<String>,
    #[clap(
        multiple = true,
        short = 'S',
        long = "sample-names",
        help_heading = "INPUT",
        help = "Read sketches are renamed to given sample names"
    )]
    pub sample_names: Option<Vec<String>>,

    #[clap(
        short,
        default_value_t = 31,
        help_heading = "ALGORITHM",
        help = "Value of k. Only k = 21, 31 are currently supported"
    )]
    pub k: usize,
    #[clap(
        short,
        default_value_t = 200,
        help_heading = "ALGORITHM",
        help = "Subsampling rate"
    )]
    pub c: usize,
    #[clap(
        short,
        long = "threads",
        default_value_t = 3,
        help = "Number of threads"
    )]
    pub threads: usize,
    #[clap(
        long = "ram-barrier",
        help = "Stop multi-threaded read sketching when (virtual) RAM is past this value (in GB). Does NOT guarantee max RAM limit",
        hidden = true
    )]
    pub max_ram: Option<usize>,
    #[clap(long = "trace", help = "Trace output (caution: very verbose)")]
    pub trace: bool,
    #[clap(long = "debug", help = "Debug output")]
    pub debug: bool,

    #[clap(
        long = "no-dedup",
        help_heading = "ALGORITHM",
        help = "Disable read deduplication procedure. Reduces memory; not recommended for illumina data"
    )]
    pub no_dedup: bool,
    #[clap(
        long = "disable-profiling",
        help_heading = "ALGORITHM",
        help = "Disable sylph profile usage for databases; may decrease size and make sylph query slightly faster",
        hidden = true
    )]
    pub no_pseudotax: bool,
    #[clap(
        long = "min-spacing",
        default_value_t = 30,
        help_heading = "ALGORITHM",
        help = "Minimum spacing between selected k-mers on the genomes"
    )]
    pub min_spacing_kmer: usize,
    #[clap(long="fpr", default_value_t = DEFAULT_FPR, help_heading = "ALGORITHM", help = "False positive rate for read deduplicate hashing; valid values in [0,1).")]
    pub fpr: f64,
    #[clap(
        short = '1',
        long = "first-pairs",
        multiple = true,
        help_heading = "PAIRED-END INPUT",
        help = "First pairs for paired end reads"
    )]
    pub first_pair: Vec<String>,
    #[clap(
        short = '2',
        long = "second-pairs",
        multiple = true,
        help_heading = "PAIRED-END INPUT",
        help = "Second pairs for paired end reads"
    )]
    pub second_pair: Vec<String>,
    #[clap(
        long = "interleaved",
        multiple = true,
        help_heading = "PAIRED-END INPUT",
        help = "Interleaved paired-end fasta/fastq reads. Consecutive reads with the same name (before the first space) are treated as pairs"
    )]
    pub interleaved: Vec<String>,
    #[clap(
        long = "merge",
        help_heading = "OUTPUT",
        help = "Merge all read inputs (single-end, paired-end, and interleaved) into ONE sample sketch. The value given to --compressed-database (or -d) is then treated as the single output FILE path (suffix appended if missing) rather than a directory. Use -S to name the merged sample."
    )]
    pub merge: bool,
    #[clap(
        long = "tolerate-empty-inputs",
        help_heading = "INPUT",
        help = "Treat a read input that contains zero reads (an empty file or stream, e.g. a FIFO from an SRA that has no unpaired reads) as a valid zero-read sketch instead of a failure. Useful with --merge so an empty single-end/paired-end/interleaved stream does not abort the merge. A run where EVERY read input is empty is still an error."
    )]
    pub tolerate_empty_inputs: bool,
}

#[derive(Args, Clone)]
pub struct ContainArgs {
    #[clap(
        multiple = true,
        help = "Pre-sketched *.syldb/*.sylsp files. Raw single-end fastq/fasta are allowed and will be automatically sketched to .sylsp/.syldb"
    )]
    pub files: Vec<String>,

    #[clap(
        short = 'l',
        long = "list",
        help = "Newline delimited file of file inputs",
        help_heading = "INPUT/OUTPUT"
    )]
    pub file_list: Option<String>,

    #[clap(
        short = 'd',
        long = "databases",
        multiple = true,
        help = "Explicitly specify database files (*.syldb/*.syldbc/*.syl2db/*.syl3db) instead of/in addition to positional input",
        help_heading = "INPUT/OUTPUT"
    )]
    pub databases: Vec<String>,

    #[clap(
        long,
        default_value_t = 3.,
        help_heading = "ALGORITHM",
        help = "Minimum k-mer multiplicity needed for coverage correction. Higher values gives more precision but lower sensitivity"
    )]
    pub min_count_correct: f64,
    #[clap(
        short = 'M',
        long,
        default_value_t = MIN_NUMBER_KMERS_DEFAULT,
        help_heading = "ALGORITHM",
        help = "Discard genomes with fewer than this many sampled k-mers"
    )]
    pub min_number_kmers: f64,
    #[clap(
        long = "min-contain",
        default_value_t = MIN_CONTAIN_DEFAULT,
        help_heading = "ALGORITHM",
        help = "Minimum number of contained k-mers required for a hit"
    )]
    pub min_contain: usize,
    #[clap(
        short,
        long = "minimum-ani",
        help_heading = "ALGORITHM",
        help = "Minimum adjusted ANI to consider (0-100). Default is 90 for query and 95 for profile. Smaller than 95 for profile will give inaccurate results."
    )]
    pub minimum_ani: Option<f64>,
    #[clap(
        short,
        long = "threads",
        default_value_t = 3,
        help = "Number of threads"
    )]
    pub threads: usize,
    #[clap(
        short = 's',
        long = "sample-threads",
        help = "Number of samples to be processed concurrently. Default: the number of input samples, up to the number of threads"
    )]
    pub sample_threads: Option<usize>,
    #[clap(long = "trace", help = "Trace output (caution: very verbose)")]
    pub trace: bool,
    #[clap(long = "debug", help = "Debug output")]
    pub debug: bool,

    #[clap(
        long = "estimate-read-counts",
        help_heading = "ALGORITHM",
        help = "Very roughly estimate read counts in the 'Sequence_abundance' column instead of relative abundance. This forces `-u`, which may have caveats for long reads and complex environments."
    )]
    pub estimate_read_counts: bool,

    #[clap(
        short = 'u',
        long = "estimate-unknown",
        help_heading = "ALGORITHM",
        help = "Estimate true coverage and scale sequence abundance in `profile` by estimated unknown sequence percentage"
    )]
    pub estimate_unknown: bool,

    #[clap(
        short = 'I',
        long = "read-seq-id",
        help_heading = "ALGORITHM",
        help = "Sequence identity (%) of reads. Only used in -u option and overrides automatic detection. "
    )]
    pub seq_id: Option<f64>,

    #[clap(
        long = "apply-unknown",
        help_heading = "ALGORITHM",
        value_name = "PROFILE_TSV",
        help = "Convert an existing profile TSV (produced WITHOUT -u) into the profile that -u would have produced, without re-profiling. Give the same pre-sketched sample(s) and the original database on the command line -- both are required, so per-genome sizes come from the database and the sample's k-mer distribution from its sketch. The named TSV's rows are rescaled in place: Eff_cov becomes True_cov and Sequence_abundance is multiplied by the estimated unknown-sequence fraction (Taxonomic_abundance and ANIs are unchanged by -u). Because the inputs are the already-rounded printed columns (not the full-precision internal values), the result matches a real -u run to the precision of the TSV but is not guaranteed to be bit-for-bit identical: individual True_cov/Sequence_abundance cells may differ by a unit in the last printed place."
    )]
    pub apply_unknown: Option<String>,

    //#[clap(short='l', long="read-length", help_heading = "ALGORITHM", help = "Read length (single-end length for pairs). Only necessary for short-read coverages when using --estimate-unknown. Not needed for long-reads" )]
    //pub read_length: Option<usize>,
    #[clap(
        short = 'R',
        long = "redundancy-threshold",
        help_heading = "ALGORITHM",
        help = "Removes redundant genomes up to a rough ANI percentile when profiling",
        default_value_t = 99.0,
        hidden = true
    )]
    pub redundant_ani: f64,

    #[clap(
        short = 'r',
        long = "reads",
        multiple = true,
        help = "Single-end raw reads (fastx/gzip)",
        display_order = 1,
        help_heading = "SKETCHING"
    )]
    pub reads: Vec<String>,

    #[clap(
        short = '1',
        long = "first-pairs",
        multiple = true,
        help = "First pairs for raw paired-end reads (fastx/gzip)",
        help_heading = "SKETCHING"
    )]
    pub first_pair: Vec<String>,

    #[clap(
        short = '2',
        long = "second-pairs",
        multiple = true,
        help = "Second pairs for raw paired-end reads (fastx/gzip)",
        help_heading = "SKETCHING"
    )]
    pub second_pair: Vec<String>,
    #[clap(
        long = "interleaved",
        multiple = true,
        help = "Interleaved paired-end raw reads (fastx/gzip). Consecutive reads with the same name (before the first space) are treated as pairs",
        help_heading = "SKETCHING"
    )]
    pub interleaved: Vec<String>,
    #[clap(
        long = "merge",
        help_heading = "SKETCHING",
        help = "Merge all read inputs (pre-sketched *.sylsp/*.sylspc/*.sylspr samples plus any raw single-end, paired-end, and interleaved reads) into ONE sample sketch, and profile/query that single merged sample instead of each input separately. Use -S to name it."
    )]
    pub merge: bool,
    #[clap(
        short = 'S',
        long = "sample-name",
        help_heading = "SKETCHING",
        help = "Name for the merged sample produced by --merge (shown in the Sample_file column). Default: 'merged'."
    )]
    pub sample_name: Option<String>,

    #[clap(
        short,
        default_value_t = 200,
        help_heading = "SKETCHING",
        help = "Subsampling rate. Does nothing for pre-sketched files"
    )]
    pub c: usize,
    #[clap(
        short,
        default_value_t = 31,
        help_heading = "SKETCHING",
        help = "Value of k. Only k = 21, 31 are currently supported. Does nothing for pre-sketched files"
    )]
    pub k: usize,
    #[clap(
        short,
        long = "individual-records",
        help_heading = "SKETCHING",
        help = "Use individual records (e.g. contigs) for database construction instead. Does nothing for pre-sketched files"
    )]
    pub individual: bool,
    #[clap(
        long = "min-spacing",
        default_value_t = 30,
        help_heading = "SKETCHING",
        help = "Minimum spacing between selected k-mers on the database genomes. Does nothing for pre-sketched files"
    )]
    pub min_spacing_kmer: usize,

    #[clap(
        short = 'o',
        long = "output-file",
        help = "Output to this file (TSV format). [default: stdout]",
        help_heading = "INPUT/OUTPUT"
    )]
    pub out_file_name: Option<String>,
    #[clap(
        long = "reference",
        help_heading = "INPUT/OUTPUT",
        help = "Reference database (*.sylref from `weebill ref-build`) used to decode reference-delta compressed samples (*.sylspr). Required when any input is a *.sylspr file."
    )]
    pub reference: Option<String>,
    #[clap(
        long = "reference-cache-gb",
        default_value_t = 2.0,
        help_heading = "INPUT/OUTPUT",
        help = "Memory (GB) for reference genomes kept between *.sylspr samples. Decoding a sample loads the reference genomes it was compressed against; they are kept for later samples until this much is held, then all are dropped. 0 drops them after every sample."
    )]
    pub reference_cache_gb: f64,
    #[clap(
        long = "log-reassignments",
        help = "Output information for how k-mers for genomes are reassigned during `profile`. Caution: can be verbose and slows down computation."
    )]
    pub log_reassignments: bool,

    #[clap(
        long = "reassign",
        arg_enum,
        default_value_t = ReassignMode::WinnerTakeAll,
        help_heading = "ALGORITHM",
        help = "How `profile` resolves k-mers shared between candidate genomes. `winner-take-all` (default, sylph's behaviour): each shared k-mer and its whole count go to the highest-ANI genome, which inflates the winner's coverage and can starve a co-occurring relative of k-mers. `em`: estimate each genome's coverage and k-mer presence rate by EM, starting from the winner-take-all assignment, and split each shared k-mer's count between the genomes consistent with it."
    )]
    pub reassign: ReassignMode,
    #[clap(
        long = "detect-missing-relatives",
        help_heading = "ALGORITHM",
        help = "With --reassign em: test each reported genome for a relative that is in the sample but missing from the database. Fits one and two Poisson rates to the counts of the genome's k-mers that no other reported genome carries; a missing relative adds its coverage to the k-mers it shares, giving a second, higher rate. Adds columns Mixture_LLR, Mixture_rates (low,high: when flagged, low is the genome's own coverage and high-low the relative's), Mixture_high_fraction (fraction of those k-mers at the high rate) and Missing_relative (yes/no; NA when there are too few k-mers or the coverage is too low, roughly below 0.5x). Strains above ~99.8% ANI and heterozygous or repeat-rich eukaryotes are not reliably called. Requires a .syl3db (db-convert -g ... -o db.syl3db)."
    )]
    pub detect_missing_relatives: bool,

    #[clap(
        long = "two-stage",
        help_heading = "TWO-STAGE PROFILING",
        help = "Two-stage profiling (profile only): cheaply SCREEN the sample against the (sparse) database, then densely profile ONLY the genomes that pass the screen. Lets a sparse pre-built database (e.g. -c 200 GTDB) deliver dense -c profiling without ever building/loading a dense full database."
    )]
    pub two_stage: bool,
    #[clap(long="dense-c", default_value_t = DENSE_C_DEFAULT, help_heading = "TWO-STAGE PROFILING", help = "Subsampling rate -c for the dense second stage. Genomes passing the screen are (re)sketched at this rate from their source fasta if the database is sparser than this. The sample sketch must have -c <= this value.")]
    pub dense_c: usize,
    #[clap(
        long = "screen-c",
        help_heading = "TWO-STAGE PROFILING",
        help = "Subsampling rate -c for the cheap first-stage screen. Default: the database's own -c. Must be >= the database -c (a sketch can only be made sparser, never denser)."
    )]
    pub screen_c: Option<usize>,
    #[clap(long="screen-ani", default_value_t = SCREEN_MIN_ANI_DEFAULT, help_heading = "TWO-STAGE PROFILING", help = "Minimum adjusted ANI (0-100) for a genome to pass the first-stage screen. Deliberately permissive; the dense stage recovers specificity.")]
    pub screen_ani: f64,
    #[clap(
        long = "screen-min-matches",
        default_value_t = 1,
        help_heading = "TWO-STAGE PROFILING",
        help = "Minimum number of matched stage-1 screen k-mers for a genome to pass the screen and be densely decoded. Default 1 keeps the same results as single-stage; raising it (e.g. with a permissive --screen-ani) cheaply prunes genomes that pass on a handful of chance-shared k-mers, cutting wasted dense decodes at a small sensitivity cost for very-low-coverage genomes."
    )]
    pub screen_min_matches: usize,
    #[clap(
        long = "dense-cache",
        help_heading = "TWO-STAGE PROFILING",
        help = "Directory of cached per-genome dense sketches (*.sylgn). Genomes (re)sketched for the dense stage are stored here and reused across samples/runs, so a dense database is grown lazily only for genomes that actually appear."
    )]
    pub dense_cache: Option<String>,
    #[clap(
        long = "screen-dump",
        hidden = true,
        help_heading = "TWO-STAGE PROFILING",
        help = "Debug: write a TSV of every stage-1 screen survivor (genome, matched/total screen k-mers, naive/adjusted ANI, median coverage) to this file."
    )]
    pub screen_dump: Option<String>,
    #[clap(
        long = "screen-small-genomes",
        default_value_t = SPARSE_TARGET_MIN_DEFAULT,
        help_heading = "TWO-STAGE PROFILING",
        help = "Two-stage databases (.syl2db/.syl3db) only: screen genomes with fewer than this many stored stage-1 k-mers (small genomes: viruses, plasmids, short contigs) directly, by reading back their smallest this-many dense k-mers when the database is opened. This is the same per-genome minimum as upstream sylph's --min-sparse-kmers, applied at profile time, so small genomes stay detectable without the stage-1 index being widened for everyone. Costs time per sample proportional to the number of such genomes; a no-op for genomes a `--small-genome-screen loosen` build already densified. 0 disables."
    )]
    pub screen_small_genomes: usize,

    //Hidden options that are embedded in the args but no longer used...
    #[clap(
        short,
        hidden = true,
        long = "pseudotax",
        help_heading = "ALGORITHM",
        help = "Pseudo taxonomic classification mode. This removes shared k-mers between species by assigning k-mers to the highest ANI species. Requires sketches with --enable-pseudotax option"
    )]
    pub pseudotax: bool,
    #[clap(long = "ratio", hidden = true)]
    pub ratio: bool,
    #[clap(long = "mme", hidden = true)]
    pub mme: bool,
    #[clap(long = "mle", hidden = true)]
    pub mle: bool,
    #[clap(long = "nb", hidden = true)]
    pub nb: bool,
    #[clap(
        long = "no-ci",
        help = "Do not output confidence intervals",
        hidden = true
    )]
    pub no_ci: bool,
    #[clap(long = "no-adjust", hidden = true)]
    pub no_adj: bool,
    #[clap(
        long = "mean-coverage",
        help_heading = "ALGORITHM",
        help = "Use the robust mean coverage estimator instead of median estimator",
        hidden = true
    )]
    pub mean_coverage: bool,
}

#[derive(Args)]
pub struct InspectArgs {
    #[clap(
        multiple = true,
        help = "Sketches (*.syldb/*.sylsp, compressed or not) and databases (*.sylref/*.syl2db/*.syl3db) to inspect. Every file is checked for corruption: the compressed sketch formats are checksummed by their zstd frame, and the seekable databases carry a whole-file checksum that is verified here."
    )]
    pub files: Vec<String>,
    #[clap(
        short = 'o',
        long = "output-file",
        help = "Output to this file (YAML format). [default: stdout]"
    )]
    pub out_file_name: Option<String>,
    #[clap(
        long = "genomes",
        help = "For seekable databases (*.sylref/*.syl2db/*.syl3db), also list the per-genome metadata (names, and for a *.sylref the species/representative assignment and k-mer counts). Off by default: a large reference holds hundreds of thousands of genomes."
    )]
    pub genomes: bool,
}

#[derive(Args)]
pub struct MergeArgs {
    #[clap(
        multiple = true,
        required = true,
        help = "Sample sketch files (*.sylspc or *.sylspr) to merge. Legacy uncompressed *.sylsp samples record no read count and cannot be merged; re-sketch them with --compressed-database first."
    )]
    pub files: Vec<String>,
    #[clap(
        short = 'o',
        long = "output",
        required = true,
        help = "Output file path for merged sketch. Written as compressed *.sylspc by default, or *.sylspr with --ref-compress (suffix appended if missing)."
    )]
    pub output: String,
    #[clap(
        short = 'S',
        long = "sample-name",
        help = "Sample name for the merged sketch"
    )]
    pub sample_name: Option<String>,
    #[clap(
        short = 'r',
        long = "reference",
        help = "Reference database (*.sylref) required for reading *.sylspr inputs and/or writing *.sylspr output"
    )]
    pub reference: Option<String>,
    #[clap(
        long = "ref-compress",
        help = "Write merged output directly as reference-compressed *.sylspr"
    )]
    pub ref_compress: bool,
}
