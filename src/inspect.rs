use crate::cmdline::*;
use crate::constants::*;
use crate::types::*;
use log::*;
use serde::{Deserialize, Serialize};
use std::fs::File;
use std::io::BufReader;
use std::io::BufWriter;
use std::io::Write;

fn pipe_write(text: &str, writer: &mut Box<dyn Write + Send>) {
    let result = write!(writer, "{}", text);
    match result {
        Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => {}
        _other => {}
    }
}

#[derive(Default, Deserialize, Serialize, Debug, PartialEq)]
struct SequencesSketchInspect {
    pub file_name: String,
    pub c: usize,
    pub k: usize,
    pub num_sketched_kmers: usize,
    pub approximate_number_bases: f32,
    pub mean_read_length: f64,
    pub sample_name: Option<String>,
    pub paired: bool,
}

impl From<SequencesSketch> for SequencesSketchInspect {
    fn from(sk: SequencesSketch) -> Self {
        SequencesSketchInspect {
            file_name: sk.file_name,
            num_sketched_kmers: sk.kmer_counts.len(),
            c: sk.c,
            k: sk.k,
            approximate_number_bases: (sk.mean_read_length + sk.k as f64 - 1.) as f32
                / (sk.mean_read_length) as f32
                * sk.c as f32
                * sk.kmer_counts.len() as f32,
            sample_name: sk.sample_name,
            paired: sk.paired,
            mean_read_length: sk.mean_read_length,
        }
    }
}

#[derive(Deserialize, Serialize, Debug, PartialEq, Hash, PartialOrd, Eq, Ord, Default, Clone)]
pub struct GenomeSketchInspect {
    pub file_name: String,
    pub genome_kmers_num: usize,
    pub first_contig_name: String,
    pub genome_size: usize,
}

impl From<GenomeSketch> for GenomeSketchInspect {
    fn from(sk: GenomeSketch) -> Self {
        GenomeSketchInspect {
            genome_kmers_num: sk.genome_kmers.len(),
            file_name: sk.file_name,
            first_contig_name: sk.first_contig_name,
            genome_size: sk.gn_size,
        }
    }
}

#[derive(Deserialize, Serialize, Debug, PartialEq, Hash, PartialOrd, Eq, Ord, Default, Clone)]
pub struct DatabaseSketch {
    pub database_file: String,
    pub c: usize,
    pub k: usize,
    pub min_spacing_parameter: usize,
    pub genome_files: Vec<GenomeSketchInspect>,
}

/// Summary of a seekable database (`.sylref` / `.syl2db` / `.syl3db`), whose stored checksum
/// `inspect` verifies. The single-frame formats need no such entry: reading one at
/// all decodes its whole zstd frame, which validates its checksum.
#[derive(Deserialize, Serialize, Debug, PartialEq)]
struct SeekableDatabaseInspect {
    pub database_file: String,
    pub format: String,
    pub checksum: String,
    pub c: usize,
    pub k: usize,
    /// The stage-1 (sparse screen) FracMinHash rate.
    pub stage1_c: usize,
    pub num_genomes: usize,
    /// `.sylref` only: size of the shared conserved-k-mer pool.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pool_kmers: Option<usize>,
    /// `.sylref` only: whether genome sequences are stored (`ref-build --store-genomes`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stores_genome_sequences: Option<bool>,
    /// `.syl2db`/`.syl3db` only: on-disk format version, within that format.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub version: Option<u8>,
    /// `.syl2db`/`.syl3db` only: whether each genome's repeated k-mers are recorded (a
    /// `.syl3db`), as `profile --reassign em` requires.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tracks_repeats: Option<bool>,
    /// Present (and true) only for a sharded database directory (`db-convert
    /// --sharded`), whose `checksum` covers each of its files.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sharded: Option<bool>,
    /// `.sylref` only: the content fingerprint that binds a `.sylspr` to its
    /// reference, as a hex string. A `.sylspr` decodes only against a reference
    /// with this exact value.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fingerprint: Option<String>,
    /// Per-genome metadata, listed only with `--genomes`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genomes: Option<Vec<SeekableGenomeInspect>>,
}

/// One genome of a seekable database, as listed by `inspect --genomes`. The
/// `.sylref` and two-stage (`.syl2db`/`.syl3db`) formats record different per-genome metadata, so the
/// fields that only one of them has are skipped for the other.
#[derive(Deserialize, Serialize, Debug, PartialEq)]
struct SeekableGenomeInspect {
    /// The genome's id in this database — the index a `.sylspr` refers to, and the
    /// order genomes are stored in.
    pub genome_id: u32,
    pub file_name: String,
    /// `.syl2db`/`.syl3db` only: name of the genome's first contig.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_contig_name: Option<String>,
    /// `.syl2db`/`.syl3db` only: genome size in bases.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub genome_size: Option<usize>,
    /// `.sylref` only: the species this genome was grouped under (its own file name
    /// when `ref-build` got no `--taxonomy`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    /// `.sylref` only: id of that species, shared by a species' representative and
    /// its strains.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub species_id: Option<u32>,
    /// `.sylref` only: whether this genome is its species' representative.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub is_rep: Option<bool>,
    /// `.sylref` only: distinctive k-mers owned by this genome.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub distinctive_kmers: Option<usize>,
    /// `.sylref` only: how many of those live in the stage-1 sparse index.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stage1_kmers: Option<usize>,
    /// `.sylref` only: whether this genome's nucleotide sequence is stored.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stores_sequence: Option<bool>,
}

#[derive(Debug, Default)]
struct DatabaseVisitor {
    c: Option<usize>,
    k: Option<usize>,
    min_spacing: Option<usize>,
    sketches: Vec<GenomeSketchInspect>,
}

impl<'de> serde::de::Visitor<'de> for DatabaseVisitor {
    type Value = Self;
    fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
        formatter.write_str("sequence of struct GenomeSketch")
    }

    fn visit_seq<S>(mut self, mut seq: S) -> Result<Self, S::Error>
    where
        S: serde::de::SeqAccess<'de>,
    {
        while let Some(value) = seq.next_element::<GenomeSketch>()? {
            self.c.get_or_insert(value.c);
            self.k.get_or_insert(value.k);
            self.min_spacing.get_or_insert(value.min_spacing);
            self.sketches.push(value.into());
        }

        Ok(self)
    }
}

impl<'de> Deserialize<'de> for DatabaseVisitor {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::de::Deserializer<'de>,
    {
        let inspector = DatabaseVisitor::default();
        deserializer.deserialize_seq(inspector)
    }
}

pub fn inspect(args: InspectArgs) {
    simple_logger::SimpleLogger::new()
        .with_level(log::LevelFilter::Info)
        .init()
        .unwrap();

    let mut read_sketch_files = Vec::new();
    let mut genome_sketch_files = Vec::new();
    let mut seekable_db_files = Vec::new();

    for file in args.files.iter() {
        let mut genome_sketch_good_suffix = false;
        for suff in QUERY_FILE_SUFFIX_VALID {
            if file.ends_with(suff) {
                genome_sketch_good_suffix = true;
                break;
            }
        }

        let mut sample_sketch_good_suffix = false;
        for suff in SAMPLE_FILE_SUFFIX_VALID {
            if file.ends_with(suff) {
                sample_sketch_good_suffix = true;
                break;
            }
        }

        if genome_sketch_good_suffix {
            genome_sketch_files.push(file);
        } else if sample_sketch_good_suffix {
            read_sketch_files.push(file);
        } else if file.ends_with(REF_DB_SUFFIX)
            || file.ends_with(TWO_STAGE_DB_SUFFIX)
            || file.ends_with(REPEAT_DB_SUFFIX)
            || crate::sharded_db::is_sharded_dir(file)
        {
            seekable_db_files.push(file);
        } else {
            warn!(
                "{} is not a .sylsp/.syldb, .sylref, .syl2db or .syl3db file, or a sharded database directory. Skipping...",
                &file
            );
        }
    }

    let mut out_writer = match args.out_file_name {
        Some(ref x) => Box::new(BufWriter::new(File::create(x).unwrap())) as Box<dyn Write + Send>,
        None => Box::new(BufWriter::new(std::io::stdout())) as Box<dyn Write + Send>,
    };

    let mut seekable_dbs_inspect = Vec::new();
    for file in seekable_db_files.iter() {
        seekable_dbs_inspect.push(get_seekable_db_inspect(file, args.genomes));
    }
    if !seekable_dbs_inspect.is_empty() {
        let yaml = serde_yaml::to_string(&seekable_dbs_inspect).unwrap();
        pipe_write(&yaml, &mut out_writer);
    }

    let mut db_sketches_inspect = Vec::new();
    for file in genome_sketch_files.iter() {
        let db_sketch = get_db_sketch_inspect(file);
        db_sketches_inspect.push(db_sketch);
    }
    let yaml = serde_yaml::to_string(&db_sketches_inspect).unwrap();
    if !db_sketches_inspect.is_empty() {
        pipe_write(&yaml, &mut out_writer);
    }

    let mut seq_sketches_inspect = Vec::new();

    for file in read_sketch_files.iter() {
        let seq_sketch = get_seq_sketch_inspect(file);
        seq_sketches_inspect.push(seq_sketch);
    }
    let yaml = serde_yaml::to_string(&seq_sketches_inspect).unwrap();
    if !seq_sketches_inspect.is_empty() {
        pipe_write(&yaml, &mut out_writer);
    }
}

/// Open a seekable database, verify the checksum in its header against its actual
/// contents, and summarise it. A corrupt database is fatal: reporting metadata read
/// out of a file we know to be damaged would be worse than useless.
fn get_seekable_db_inspect(path: &String, list_genomes: bool) -> SeekableDatabaseInspect {
    let fatal = |e: std::io::Error| -> ! {
        error!("{}: {}", path, e);
        std::process::exit(1);
    };

    if path.ends_with(REF_DB_SUFFIX) {
        let file = File::open(path).unwrap_or_else(|e| fatal(e));
        let idx = crate::refdelta::open_ref_index_file(file).unwrap_or_else(|e| fatal(e));
        idx.verify_checksum().unwrap_or_else(|e| fatal(e));
        info!("Reference database {} verified", path);
        let genomes = list_genomes.then(|| {
            idx.genomes
                .iter()
                .enumerate()
                .map(|(g, meta)| SeekableGenomeInspect {
                    genome_id: g as u32,
                    file_name: meta.file_name.clone(),
                    first_contig_name: None,
                    genome_size: None,
                    species: Some(meta.species.clone()),
                    species_id: Some(meta.species_id),
                    is_rep: Some(meta.is_rep),
                    distinctive_kmers: Some(meta.distinctive_kmers()),
                    stage1_kmers: Some(meta.stage1_kmers()),
                    stores_sequence: Some(meta.stores_seq()),
                })
                .collect()
        });
        SeekableDatabaseInspect {
            database_file: path.clone(),
            format: REF_DB_SUFFIX.to_string(),
            checksum: "ok".to_string(),
            c: idx.c,
            k: idx.k,
            stage1_c: idx.sparse_c(),
            num_genomes: idx.genomes.len(),
            pool_kmers: Some(idx.pool.len()),
            stores_genome_sequences: Some(idx.has_genome_seqs()),
            version: None,
            tracks_repeats: None,
            sharded: None,
            fingerprint: Some(format!("{:016x}", idx.fingerprint())),
            genomes,
        }
    } else {
        let db = crate::twostage_db::open_file(path).unwrap_or_else(|e| fatal(e));
        // An upstream sylph database has no checksum to verify; say so rather than
        // reporting "ok" for a check that never ran.
        let verified = db.verify_checksum().unwrap_or_else(|e| fatal(e));
        if verified {
            info!("Two-stage database {} verified", path);
        } else {
            info!(
                "Two-stage database {} read (upstream sylph format: no whole-file checksum to verify)",
                path
            );
        }
        let genomes = list_genomes.then(|| {
            (0..db.len() as u32)
                .map(|g| {
                    let meta = db.genome_meta(g);
                    SeekableGenomeInspect {
                        genome_id: g,
                        file_name: meta.file_name.clone(),
                        first_contig_name: Some(meta.first_contig_name.clone()),
                        genome_size: Some(meta.gn_size),
                        species: None,
                        species_id: None,
                        is_rep: None,
                        distinctive_kmers: None,
                        stage1_kmers: None,
                        stores_sequence: None,
                    }
                })
                .collect()
        });
        SeekableDatabaseInspect {
            database_file: path.clone(),
            format: db.format_suffix().to_string(),
            checksum: if verified { "ok" } else { "absent" }.to_string(),
            c: db.c,
            k: db.k,
            stage1_c: db.screen_c,
            num_genomes: db.len(),
            pool_kmers: None,
            stores_genome_sequences: None,
            version: Some(db.version()),
            tracks_repeats: Some(db.tracks_repeats()),
            sharded: db.is_sharded().then_some(true),
            fingerprint: None,
            genomes,
        }
    }
}

fn get_db_sketch_inspect(genome_sketch_file: &String) -> DatabaseSketch {
    let file = File::open(genome_sketch_file).unwrap_or_else(|_| {
        panic!(
            "The sketch `{}` could not be opened. Exiting",
            genome_sketch_file
        )
    });
    let mut genome_reader = BufReader::with_capacity(10_000_000, file);

    let visitor: DatabaseVisitor = if crate::compress::peek_is_compressed(&mut genome_reader)
        .unwrap_or(false)
    {
        let sketches = crate::compress::read_genome_sketches_compressed(&mut genome_reader)
            .unwrap_or_else(|_| panic!("The database sketch `{}` is not a valid sketch. Perhaps it is an older, incompatible version ",
                &genome_sketch_file));
        let mut visitor = DatabaseVisitor::default();
        for sketch in sketches {
            visitor.c.get_or_insert(sketch.c);
            visitor.k.get_or_insert(sketch.k);
            visitor.min_spacing.get_or_insert(sketch.min_spacing);
            visitor.sketches.push(sketch.into());
        }
        visitor
    } else {
        bincode::deserialize_from(&mut genome_reader)
            .unwrap_or_else(|_| panic!("The database sketch `{}` is not a valid sketch. Perhaps it is an older, incompatible version ",
                &genome_sketch_file))
    };
    if visitor.sketches.is_empty() {
        warn!(
            "The database sketch `{}` is empty. Skipping...",
            &genome_sketch_file
        );
        return DatabaseSketch::default();
    }

    info!(
        "Database file {} processed with {} genomes",
        genome_sketch_file,
        visitor.sketches.len()
    );

    DatabaseSketch {
        database_file: genome_sketch_file.clone(),
        c: visitor.c.unwrap(),
        k: visitor.k.unwrap(),
        min_spacing_parameter: visitor.min_spacing.unwrap(),
        genome_files: visitor.sketches,
    }
}

fn get_seq_sketch_inspect(read_file: &String) -> SequencesSketchInspect {
    let file = File::open(read_file)
        .unwrap_or_else(|_| panic!("The sketch `{}` could not be opened. Exiting", read_file));
    let mut seq_reader = BufReader::with_capacity(10_000_000, file);
    let seq_sketch: SequencesSketch = if crate::compress::peek_is_compressed(&mut seq_reader)
        .unwrap_or(false)
    {
        crate::compress::read_seq_sketch_compressed(&mut seq_reader)
            .unwrap_or_else(|_| panic!("The sequence sketch `{}` is not a valid sketch. Perhaps it is an older, incompatible version ",
                &read_file))
    } else {
        bincode::deserialize_from(&mut seq_reader)
            .unwrap_or_else(|_| panic!("The sequence sketch `{}` is not a valid sketch. Perhaps it is an older, incompatible version ",
                &read_file))
    };
    info!("Sequence file {} processed", read_file,);
    seq_sketch.into()
}
