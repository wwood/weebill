use assert_cmd::prelude::*; // Add methods on commands
use predicates::prelude::predicate;
use serial_test::serial;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::Path;
use std::process::Command;
use std::str; // Run programs

fn fresh() {
    let dir = "./tests/results/test_sketch_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
}

#[serial]
#[test]
fn test_sketch_commands() {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("test_files/e.coli-EC590.fasta.gz")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-o")
        .arg("tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("./tests/results/test_sketch_dir/o157_reads.fastq.gz.sylsp")
        .arg("./tests/results/test_sketch_dir/db.syldb")
        .assert();
    assert.success().code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("-l")
        .arg("./test_files/list.txt")
        .assert();
    assert.success().code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("./tests/results/test_sketch_dir/o157_reads.fastq.gz.sylsp")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .assert();
    assert.success().code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("-i")
        .arg("-m")
        .arg("90")
        .assert();
    assert.success().code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("./test_files/t1.fq")
        .arg("-2")
        .arg("./test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/t1.fq.paired.sylsp").exists(),
        "Output file was not created"
    );
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("--l1")
        .arg("./test_files/pair_list1.txt")
        .arg("--l2")
        .arg("./test_files/pair_list2.txt")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/t1.fq.paired.sylsp").exists(),
        "Output file was not created"
    );

    fresh();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-g")
        .arg("./test_files/t1.fq")
        .arg("-r")
        .arg("./test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/testdb")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/t2.fq.sylsp").exists(),
        "Output file was not created"
    );
    assert!(
        Path::new("./tests/results/test_sketch_dir/testdb.syldb").exists(),
        "Output file was not created"
    );
}

#[serial]
#[test]
fn test_profile_vs_query() {
    fresh();

    let mut output = Command::cargo_bin("weebill").unwrap();
    let output = output
        .arg("profile")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .output()
        .expect("Output failed");
    let stdout = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    dbg!(stdout.matches('\n').count());
    assert!(stdout.matches('\n').count() == 2);

    let mut output = Command::cargo_bin("weebill").unwrap();
    let output = output
        .arg("query")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .output()
        .expect("Output failed");
    let stdout = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    dbg!(stdout.matches('\n').count());
    println!("{}", stdout);
    assert!(stdout.matches('\n').count() == 4);
}

#[serial]
#[test]
fn test_sketch_list() {
    fresh();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-r")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/e.coli-EC590.fasta.gz.sylsp").exists(),
        "Output file was not created"
    );
    assert!(
        Path::new("./tests/results/test_sketch_dir/o157_reads.fastq.gz.sylsp").exists(),
        "Output file was not created"
    );
    assert!(
        !Path::new("./tests/results/test_sketch_dir/db.syldb").exists(),
        "Output file was created"
    );
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-g")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);
    assert!(
        !Path::new("./tests/results/test_sketch_dir/e.coli-EC590.fasta.gz.sylsp").exists(),
        "Output file was created"
    );
    assert!(
        !Path::new("./tests/results/test_sketch_dir/o157_reads.fastq.gz.sylsp").exists(),
        "Output file was created"
    );
    assert!(
        Path::new("./tests/results/test_sketch_dir/db.syldb").exists(),
        "Output file was not created"
    );
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("--gl")
        .arg("test_files/list.txt")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/db")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/db.syldb").exists(),
        "Output file was not created"
    );
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("--rl")
        .arg("test_files/list.txt")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);
    assert!(
        !Path::new("./tests/results/test_sketch_dir/db.syldb").exists(),
        "Output file was not created"
    );
    assert!(
        Path::new("./tests/results/test_sketch_dir/e.coli-EC590.fasta.gz.sylsp").exists(),
        "Output file was not created"
    );
    assert!(
        Path::new("./tests/results/test_sketch_dir/o157_reads.fastq.gz.sylsp").exists(),
        "Output file was not created"
    );
    fresh();
}
#[serial]
#[test]
fn test_profile_disabling() {
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-g")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("--disable-profiling")
        .assert();
    assert.success().code(0);

    let mut output = Command::cargo_bin("weebill").unwrap();
    let assert = output
        .arg("profile")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./tests/results/test_sketch_dir/db.syldb")
        .assert();
    assert.failure().code(1);

    let mut output = Command::cargo_bin("weebill").unwrap();
    let assert = output
        .arg("query")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./tests/results/test_sketch_dir/db.syldb")
        .assert();
    assert.success().code(0);

    fresh();
}
#[serial]
#[test]
fn test_sketch_fasta_fastq_concord() {
    fresh();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-o")
        .arg("./tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);

    let mut output = Command::cargo_bin("weebill").unwrap();
    let out1 = output
        .arg("profile")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./tests/results/test_sketch_dir/db.syldb")
        .output()
        .expect("Fail");

    let mut output = Command::cargo_bin("weebill").unwrap();
    let out2 = output
        .arg("profile")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .output()
        .expect("Fail");

    let mut output = Command::cargo_bin("weebill").unwrap();
    let out3 = output
        .arg("profile")
        .arg("./tests/results/test_sketch_dir/o157_reads.fastq.gz.sylsp")
        .arg("./tests/results/test_sketch_dir/db.syldb")
        .output()
        .expect("Fail");

    let stdout1 = str::from_utf8(&out1.stdout).expect("Output was not valid UTF-8");
    let stdout2 = str::from_utf8(&out2.stdout).expect("Output was not valid UTF-8");
    let stdout3 = str::from_utf8(&out3.stdout).expect("Output was not valid UTF-8");

    assert!(stdout1 == stdout2);
    assert!(stdout1 == stdout3);
    assert!(stdout2 == stdout3);

    fresh();
}
#[serial]
#[test]
fn test_sample_names() {
    fresh();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("--lS")
        .arg("./test_files/single_sample.txt")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/SAMPLE_TEST.paired.sylsp").exists(),
        "Output file was not created"
    );
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("test_files/t1.fq")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("--lS")
        .arg("./test_files/sample_list.txt")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/S1.sylsp").exists(),
        "Output file was not created"
    );
    assert!(
        Path::new("./tests/results/test_sketch_dir/S2.sylsp").exists(),
        "Output file was not created"
    );

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg("./tests/results/test_sketch_dir/S2.sylsp")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .output()
        .unwrap();
    let stdout = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    dbg!(&stdout);
    assert!(stdout.contains("S2"));
    assert!(!stdout.contains("o157_reads"));

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("-S")
        .arg("SAMPLE_TEST_S")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/SAMPLE_TEST_S.paired.sylsp").exists(),
        "Output file was not created, -S"
    );

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .arg("test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("-S")
        .arg("SAMPLE_TEST_S")
        .arg("SAMPLE_TEST_S1")
        .assert();
    assert.success().code(0);
    assert!(
        Path::new("./tests/results/test_sketch_dir/SAMPLE_TEST_S1.paired.sylsp").exists(),
        "Output file was not created, -S"
    );

    fresh();
}
#[serial]
#[test]
fn test_fpr() {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("0")
        .assert();
    assert.success().code(0);
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("--fpr")
        .arg("0.001")
        .assert();
    assert.success().code(0);
    fresh();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .arg("--fpr")
        .arg("2")
        .assert();
    assert.failure().code(1);
    fresh();
}
#[serial]
#[test]
fn test_raw_inputs_profile_simple() {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-1")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/t2.fq")
        .assert();
    assert.success().code(0);
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-1")
        .arg("test_files/t1.fq")
        .assert();
    assert.failure().code(1);
    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("profile")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("test_files/t1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("test_files/t1.fq")
        .assert();
    assert.success().code(0);
    fresh();
}

#[serial]
#[test]
fn test_estimate_read_counts() {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg("--estimate-read-counts")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .output()
        .expect("output failed");
    let stdout_1 = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    let mut lines = stdout_1.lines();
    dbg!(stdout_1);
    lines.next();
    let output = lines.next().unwrap();
    let split: Vec<&str> = output.split('\t').collect();
    assert!(split[3].parse::<f64>().unwrap() > 1000.0);

    fresh();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .output()
        .expect("output failed");
    let stdout_1 = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    let mut lines = stdout_1.lines();
    dbg!(stdout_1);
    lines.next();
    let output = lines.next().unwrap();
    let split: Vec<&str> = output.split('\t').collect();
    assert!(split[3].parse::<f64>().unwrap() < 101.00);

    fresh();
}

#[serial]
#[test]
fn test_raw_inputs_profile_with_sketch() {
    let mut output = Command::cargo_bin("weebill").unwrap();
    let output = output
        .arg("profile")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .output()
        .expect("Output failed");
    let stdout_1 = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);

    let mut output = Command::cargo_bin("weebill").unwrap();
    let output = output
        .arg("profile")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./tests/results/test_sketch_dir/k12_R1.fq.paired.sylsp")
        .output()
        .expect("Output failed");
    let stdout_2 = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");

    assert!(stdout_1 == stdout_2);
}

#[serial]
#[test]
fn test_inspect() {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("test_files/e.coli-EC590.fasta.gz")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-o")
        .arg("tests/results/test_sketch_dir/db")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let assert = cmd
        .arg("sketch")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-d")
        .arg("./tests/results/test_sketch_dir")
        .assert();
    assert.success().code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("inspect")
        .arg("./tests/results/test_sketch_dir/k12_R1.fq.paired.sylsp")
        .output()
        .expect("Output failed");

    let stdout = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    assert!(stdout.contains("k12_R1.fq"));

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("inspect")
        .arg("./tests/results/test_sketch_dir/db.syldb")
        .output()
        .expect("Output failed");
    let stdout = str::from_utf8(&output.stdout).expect("Output was not valid UTF-8");
    assert!(stdout.contains("e.coli-EC590.fasta.gz"));
    assert!(stdout.contains("e.coli-K12.fasta.gz"));
}

#[serial]
#[test]
fn test_refdelta_query_with_reference() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";

    // sketch a database and a sample
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/e.coli-o157.fasta.gz")
        .arg("test_files/e.coli-EC590.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    // build a reference and compress the sample sketch against it
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(format!("{}/ref", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-compress")
        .arg(format!("{}/o157_reads.fastq.gz.sylsp", dir))
        .arg("-r")
        .arg(format!("{}/ref.sylref", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    assert!(
        Path::new(&format!("{}/o157_reads.fastq.gz.sylspr", dir)).exists(),
        "ref-compress did not produce a .sylspr"
    );

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspect = cmd
        .arg("ref-compress")
        .arg("--inspect")
        .arg(format!("{}/o157_reads.fastq.gz.sylspr", dir))
        .output()
        .expect("Output failed");
    assert!(inspect.status.success());
    let inspect_stdout = str::from_utf8(&inspect.stdout).expect("Output was not valid UTF-8");
    assert!(inspect_stdout.contains("reference_db"));
    assert!(inspect_stdout.contains("assigned_to_genomes"));
    assert!(inspect_stdout.contains(&format!("{}/ref.sylref", dir)));

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-compress")
        .arg("--verify")
        .arg("-r")
        .arg(format!("{}/ref.sylref", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylspr", dir))
        .assert()
        .success()
        .code(0);

    // querying the .sylspr via --reference must match querying the original .sylsp
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let orig = cmd
        .arg("query")
        .arg(format!("{}/db.syldb", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylsp", dir))
        .output()
        .expect("Output failed");
    let orig = str::from_utf8(&orig.stdout).expect("Output was not valid UTF-8");

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let from_ref = cmd
        .arg("query")
        .arg(format!("{}/db.syldb", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylspr", dir))
        .arg("--reference")
        .arg(format!("{}/ref.sylref", dir))
        .output()
        .expect("Output failed");
    let from_ref = str::from_utf8(&from_ref.stdout).expect("Output was not valid UTF-8");

    assert!(orig.contains("e.coli-o157.fasta.gz"));
    assert_eq!(
        orig, from_ref,
        "query of .sylspr via --reference differs from query of original .sylsp"
    );

    // `profile` of several .sylspr must not depend on --reference-cache-gb: 0 drops
    // the cached reference genomes after every sample, so the second copy is
    // decoded from scratch.
    fs::copy(
        format!("{}/o157_reads.fastq.gz.sylspr", dir),
        format!("{}/copy.sylspr", dir),
    )
    .unwrap();
    let profile_with_cache = |gb: &str| -> String {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let out = cmd
            .arg("profile")
            .arg(format!("{}/db.syldb", dir))
            .arg(format!("{}/o157_reads.fastq.gz.sylspr", dir))
            .arg(format!("{}/copy.sylspr", dir))
            .arg("--reference")
            .arg(format!("{}/ref.sylref", dir))
            .arg("--reference-cache-gb")
            .arg(gb)
            .arg("-t")
            .arg("1")
            .output()
            .expect("Output failed");
        assert!(out.status.success());
        let mut lines: Vec<String> = str::from_utf8(&out.stdout)
            .unwrap()
            .lines()
            .map(|l| l.replace("copy.sylspr", "o157_reads.fastq.gz.sylspr"))
            .collect();
        lines.sort();
        lines.join("\n")
    };
    let cached = profile_with_cache("2");
    assert!(cached.contains("e.coli-o157.fasta.gz"));
    assert_eq!(cached, profile_with_cache("0"));

    // a .sylspr without --reference must fail
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("query")
        .arg(format!("{}/db.syldb", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylspr", dir))
        .assert()
        .failure();
}

/// `sketch --reference` accepts the same compression tunables as `ref-compress`, and they
/// change only how tightly the sample is packed: --no-error-kmer (or an unreachable
/// --min-dense-kmers-for-error) suppresses error-k-mer recoding (a bigger file), a near-100
/// --ref-screen-ani decodes fewer reference genomes (bigger still), and every setting still
/// round-trips losslessly.
#[serial]
#[test]
fn test_sketch_reference_compression_options() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    // --store-genomes: error-k-mer encoding (and so --min-dense-kmers-for-error) only has
    // anything to do when the reference carries the genome sequences.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db.syldb", dir))
        .arg("--store-genomes")
        .arg("-o")
        .arg(format!("{}/ref", dir))
        .assert()
        .success()
        .code(0);
    let refdb = format!("{}/ref.sylref", dir);

    // sketch the reads straight to *.sylspr under three settings of the new flags
    let sketch_with = |subdir: &str, flags: &[&str]| -> u64 {
        let out = format!("{}/{}", dir, subdir);
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("sketch")
            .arg("test_files/o157_reads.fastq.gz")
            .arg("--reference")
            .arg(&refdb)
            .arg("-d")
            .arg(&out)
            .args(flags)
            .assert()
            .success()
            .code(0);
        let sample = format!("{}/o157_reads.fastq.gz.sylspr", out);
        fs::metadata(&sample)
            .unwrap_or_else(|_| panic!("sketch --reference did not produce {}", sample))
            .len()
    };
    let default_len = sketch_with("default", &[]);
    let no_error_len = sketch_with("no_error", &["--min-dense-kmers-for-error", "100000000"]);
    let strict_screen_len = sketch_with("strict_screen", &["--ref-screen-ani", "99.9"]);
    let no_error_kmer_len = sketch_with("no_error_kmer", &["--no-error-kmer"]);
    // An unreachable coverage bar (no genome is sequenced 1000x deep here) and an unreachable
    // shrink bar (the scan can never take 99% off the file) each suppress the scan too.
    let no_coverage_len = sketch_with("no_coverage", &["--min-coverage-for-error", "1000"]);
    let no_yield_len = sketch_with("no_yield", &["--min-error-kmer-shrink", "0.99"]);

    // --no-error-kmer, an unreachable --min-dense-kmers-for-error, an unreachable
    // --min-coverage-for-error and an unreachable --min-error-kmer-shrink all suppress error-k-mer
    // recoding, by four different routes, so they must all land on the same bytes.
    for (name, len) in [
        ("--no-error-kmer", no_error_kmer_len),
        ("--min-coverage-for-error", no_coverage_len),
        ("--min-error-kmer-shrink", no_yield_len),
    ] {
        assert_eq!(
            len, no_error_len,
            "suppressing the scan with {} gave {} bytes, but suppressing it via the dense-k-mer threshold gave {}",
            name, len, no_error_len
        );
    }
    assert!(
        no_error_len > default_len,
        "--min-dense-kmers-for-error was ignored: suppressing error-k-mer recoding gave {} bytes, same or less than the default {}",
        no_error_len,
        default_len
    );
    assert!(
        strict_screen_len > default_len,
        "--ref-screen-ani was ignored: screening out reference genomes gave {} bytes, same or less than the default {}",
        strict_screen_len,
        default_len
    );

    // whatever the settings, the sketch still decodes to the same thing
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let orig = cmd
        .arg("query")
        .arg(format!("{}/db.syldb", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylsp", dir))
        .output()
        .expect("Output failed");
    let orig = str::from_utf8(&orig.stdout).expect("Output was not valid UTF-8");
    assert!(orig.contains("e.coli-o157.fasta.gz"));

    for subdir in [
        "default",
        "no_error",
        "strict_screen",
        "no_error_kmer",
        "no_coverage",
        "no_yield",
    ] {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let from_ref = cmd
            .arg("query")
            .arg(format!("{}/db.syldb", dir))
            .arg(format!("{}/{}/o157_reads.fastq.gz.sylspr", dir, subdir))
            .arg("--reference")
            .arg(&refdb)
            .output()
            .expect("Output failed");
        let from_ref = str::from_utf8(&from_ref.stdout).expect("Output was not valid UTF-8");
        // the sample path differs between the .sylsp and .sylspr runs; the rest must not
        let strip = |s: &str| {
            s.replace(&format!("{}/", subdir), "")
                .replace(".sylspr", "")
                .replace(".sylsp", "")
        };
        assert_eq!(
            strip(orig),
            strip(from_ref),
            "sketch --reference ({}) did not round-trip to the same query result",
            subdir
        );
    }
}

#[serial]
#[test]
fn test_two_stage_profile() {
    fresh();
    let dir = "./tests/results/two_stage";
    let _ = fs::remove_dir_all(dir);

    // Sparse (-c 200) database that retains the source fasta paths.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("200")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_c200", dir))
        .assert()
        .success()
        .code(0);

    // Dense (-c 50) read sample.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let db = format!("{}/db_c200.syldb", dir);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);
    let cache = format!("{}/cache", dir);

    // Two-stage profile: screen at c=200, densely profile the survivors at c=50
    // by re-sketching their source fastas, caching the dense sketches.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg("--two-stage")
        .arg("--dense-c")
        .arg("50")
        .arg("--dense-cache")
        .arg(&cache)
        .arg(&db)
        .arg(&sample)
        .output()
        .expect("Output failed");
    assert!(output.status.success());
    let two_stage = str::from_utf8(&output.stdout)
        .expect("not UTF-8")
        .to_string();
    // The reads are E. coli O157 -> that genome must be profiled.
    assert!(two_stage.contains("e.coli-o157.fasta.gz"));
    // The dense stage caches a per-genome sketch for each screened survivor.
    assert!(Path::new(&cache).exists());
    assert!(
        fs::read_dir(&cache).unwrap().count() >= 1,
        "dense cache was not populated"
    );

    // Genomes detected by two-stage must equal those of a plain single-stage
    // profile of the same dense reads against a dense (-c 50) database.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_c50", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg(format!("{}/db_c50.syldb", dir))
        .arg(&sample)
        .output()
        .expect("Output failed");
    let single = str::from_utf8(&output.stdout)
        .expect("not UTF-8")
        .to_string();

    let detected = |tsv: &str| -> Vec<String> {
        let mut v: Vec<String> = tsv
            .lines()
            .skip(1)
            .filter_map(|l| l.split('\t').nth(1).map(|s| s.to_string()))
            .collect();
        v.sort();
        v
    };
    assert_eq!(
        detected(&two_stage),
        detected(&single),
        "two-stage and single-stage detected different genome sets"
    );
}

#[serial]
#[test]
fn test_two_stage_db_convert_and_profile() {
    fresh();
    let dir = "./tests/results/two_stage_db";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    // Dense (-c 50) database carrying profiling k-mers.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_c50", dir))
        .assert()
        .success()
        .code(0);

    // Dense (-c 50) read sample.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let dense_db = format!("{}/db_c50.syldb", dir);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);

    // Convert the dense db into a two-stage seekable database: dense blocks at
    // c=50, sparse stage-1 screen index at c=200.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(&dense_db)
        .arg("--screen-c")
        .arg("200")
        .arg("-o")
        .arg(format!("{}/db2", dir))
        .assert()
        .success()
        .code(0);
    let two_stage_db = format!("{}/db2.syl2db", dir);
    assert!(
        Path::new(&two_stage_db).exists(),
        "db-convert did not produce a .syl2db"
    );
    // The two-stage db should be no larger than the dense .syldb it came from
    // (dense blocks are Golomb-Rice compressed; only the small sparse index adds).
    let dense_sz = fs::metadata(&dense_db).unwrap().len();
    let two_sz = fs::metadata(&two_stage_db).unwrap().len();
    assert!(
        two_sz < dense_sz,
        "compressed two-stage db ({} B) not smaller than dense db ({} B)",
        two_sz,
        dense_sz
    );

    // Profile --two-stage directly against the .syl2db: stage 1 screens via the
    // sparse index, stage 2 decodes only the screened genomes' dense blocks.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg("--two-stage")
        .arg(&two_stage_db)
        .arg(&sample)
        .output()
        .expect("Output failed");
    assert!(output.status.success());
    let from_db2 = str::from_utf8(&output.stdout)
        .expect("not UTF-8")
        .to_string();
    assert!(from_db2.contains("e.coli-o157.fasta.gz"));

    // The detected genome set must equal a plain single-stage dense profile.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg(&dense_db)
        .arg(&sample)
        .output()
        .expect("Output failed");
    let single = str::from_utf8(&output.stdout)
        .expect("not UTF-8")
        .to_string();

    let detected = |tsv: &str| -> Vec<String> {
        let mut v: Vec<String> = tsv
            .lines()
            .skip(1)
            .filter_map(|l| l.split('\t').nth(1).map(|s| s.to_string()))
            .collect();
        v.sort();
        v
    };
    assert_eq!(
        detected(&from_db2),
        detected(&single),
        "two-stage .syl2db and single-stage detected different genome sets"
    );

    // `query` must refuse a .syl2db (it is profile-only).
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("query")
        .arg(&two_stage_db)
        .arg(&sample)
        .assert()
        .failure();
}

/// `db-convert --sharded` splits a .syl2db into a directory of files none larger than
/// the limit, which `profile` and `inspect` read in place of the file, profiling
/// identically. A limit that some genome's block cannot fit under fails up front.
#[serial]
#[test]
fn test_db_convert_sharded() {
    let dir = "./tests/results/sharded_db";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .assert()
        .success();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(format!("{}/db.syl2db", dir))
        .assert()
        .success();
    let db = format!("{}/db.syl2db", dir);

    // 600 KiB: each genome's ~500 kB dense block needs a shard of its own.
    let sharded = format!("{}/db_sharded", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--sharded")
        .arg("600K")
        .arg(&db)
        .arg("-o")
        .arg(&sharded)
        .assert()
        .success();
    let mut names: Vec<String> = fs::read_dir(&sharded)
        .unwrap()
        .map(|e| {
            let e = e.unwrap();
            assert!(
                e.metadata().unwrap().len() <= 600 * 1024,
                "{:?} is over the limit",
                e.path()
            );
            e.file_name().into_string().unwrap()
        })
        .collect();
    names.sort();
    assert_eq!(
        names,
        [
            "CONTENTS.json",
            "dense.0000.bin",
            "dense.0001.bin",
            "dense.0002.bin",
            "main.bin"
        ]
    );
    let contents = fs::read_to_string(format!("{}/CONTENTS.json", sharded)).unwrap();
    assert!(contents.contains("\"database_format\": \".syl2db\""));
    assert!(contents.contains("\"max_file_size\": 614400"));

    let profile = |db: &str| -> String {
        let out = Command::cargo_bin("weebill")
            .unwrap()
            .arg("profile")
            .arg(db)
            .arg(&sample)
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap()
    };
    let from_file = profile(&db);
    assert!(from_file.contains("e.coli-o157.fasta.gz"));
    assert_eq!(profile(&sharded), from_file);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect")
        .arg(&sharded)
        .assert()
        .success()
        .stdout(predicate::str::contains("checksum: ok"))
        .stdout(predicate::str::contains("sharded: true"))
        .stdout(predicate::str::contains("num_genomes: 3"));

    // `db-add` cannot grow a sharded database in place, and leaves it untouched.
    let before: Vec<(String, Vec<u8>)> = {
        let mut v: Vec<_> = fs::read_dir(&sharded)
            .unwrap()
            .map(|e| {
                let p = e.unwrap().path();
                (p.display().to_string(), fs::read(&p).unwrap())
            })
            .collect();
        v.sort();
        v
    };
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&sharded)
        .arg("-g")
        .arg("./test_files/e.fergusonii-ATCC35469.fasta.gz")
        .assert()
        .failure()
        .stderr(predicate::str::contains("cannot grow in place"));
    let after: Vec<(String, Vec<u8>)> = {
        let mut v: Vec<_> = fs::read_dir(&sharded)
            .unwrap()
            .map(|e| {
                let p = e.unwrap().path();
                (p.display().to_string(), fs::read(&p).unwrap())
            })
            .collect();
        v.sort();
        v
    };
    assert!(
        before == after,
        "sharded database changed by a refused db-add"
    );

    // With -o it writes a single-file database, the same as adding to the source file.
    for (src, out) in [(&sharded, "from_sharded"), (&db, "from_file")] {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("db-add")
            .arg("-D")
            .arg(src)
            .arg("-g")
            .arg("./test_files/e.fergusonii-ATCC35469.fasta.gz")
            .arg("-o")
            .arg(format!("{}/{}", dir, out))
            .assert()
            .success();
    }
    let grown = format!("{}/from_sharded.syl2db", dir);
    assert_eq!(
        fs::read(&grown).unwrap(),
        fs::read(format!("{}/from_file.syl2db", dir)).unwrap()
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect")
        .arg(&grown)
        .assert()
        .success()
        .stdout(predicate::str::contains("checksum: ok"))
        .stdout(predicate::str::contains("num_genomes: 4"));

    // A corrupted shard is caught by `inspect`.
    let shard = format!("{}/dense.0001.bin", sharded);
    let len = fs::metadata(&shard).unwrap().len();
    flip_byte(&shard, len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect").arg(&sharded).assert().failure();

    // Too small for any genome's block: refused, and nothing written.
    let too_small = format!("{}/too_small", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--sharded")
        .arg("100K")
        .arg(&db)
        .arg("-o")
        .arg(&too_small)
        .assert()
        .failure()
        .stderr(predicate::str::contains(
            "larger than the 102400-byte limit",
        ));
    assert!(!Path::new(&too_small).exists());

    // Only an existing two-stage database can be sharded.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--sharded")
        .arg("5G")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(&too_small)
        .assert()
        .failure();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--sharded")
        .arg("5G")
        .arg("-g")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(&too_small)
        .assert()
        .failure();
    assert!(!Path::new(&too_small).exists());
}

/// `--small-genome-screen loosen` (floor stored in the index) and `none` (the default)
/// with the reader-side `--screen-small-genomes` are different storage for the same
/// stage-1 screen, so they must profile identically. A deliberately coarse
/// `--screen-c` with a high floor puts even these multi-Mbp genomes below the floor,
/// which is what makes them exercise the mixed-rate paths. With the reader off, the
/// `none` database must lose the genomes the floor exists to keep.
#[serial]
#[test]
fn test_two_stage_small_genome_screen_modes_agree() {
    fresh();
    let dir = "./tests/results/two_stage_screen_modes";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);

    let floor = "4000";
    let convert = |mode: Option<&str>| -> String {
        let out = format!("{}/db_{}", dir, mode.unwrap_or("default"));
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("db-convert")
            .arg(format!("{}/db.syldb", dir))
            .arg("--screen-c")
            .arg("20000")
            .arg("--min-sparse-kmers")
            .arg(floor)
            .arg("-o")
            .arg(&out);
        if let Some(m) = mode {
            cmd.arg("--small-genome-screen").arg(m);
        }
        cmd.assert().success().code(0);
        format!("{}.syl2db", out)
    };
    let loosen_db = convert(Some("loosen"));
    let none_db = convert(Some("none"));
    let profile_db = convert(Some("profile"));
    let default_db = convert(None);

    // No floor means no extra keys, and `profile` (like `none`) stores none.
    let size = |p: &str| fs::metadata(p).unwrap().len();
    assert!(
        size(&none_db) < size(&loosen_db),
        "the floor must add keys to the index"
    );
    assert_eq!(
        fs::read(&none_db).unwrap(),
        fs::read(&default_db).unwrap(),
        "--small-genome-screen should default to a build with no floor"
    );
    assert_eq!(
        fs::read(&profile_db).unwrap(),
        fs::read(&default_db).unwrap(),
        "--small-genome-screen should default to profile"
    );

    // Each profile also dumps its stage-1 survivors: the two storage schemes hold the
    // same screen k-mer set, so that dump must be identical, not merely lead to the
    // same profile.
    let profile = |db: &str, tag: &str, extra: &[&str]| -> (String, String) {
        let dump = format!("{}/screen_{}.tsv", dir, tag);
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let out = cmd
            .arg("profile")
            .arg(db)
            .arg(&sample)
            .args(extra)
            .arg("--screen-dump")
            .arg(&dump)
            .output()
            .expect("Output failed");
        assert!(out.status.success());
        (
            str::from_utf8(&out.stdout).expect("not UTF-8").to_string(),
            fs::read_to_string(&dump).unwrap(),
        )
    };
    let (loosen, loosen_screen) = profile(&loosen_db, "loosen", &["--screen-small-genomes", "0"]);
    assert!(loosen.contains("e.coli-o157.fasta.gz"));
    assert!(loosen_screen.lines().count() > 1);

    // The reader is on by default, at the same floor as a default `db-convert` build.
    // Here the floor is raised to match the build above.
    let (reader, reader_screen) = profile(&none_db, "reader", &["--screen-small-genomes", floor]);
    assert_eq!(
        reader, loosen,
        "reader-side small-genome screening profiled differently from loosen mode"
    );
    assert_eq!(
        reader_screen, loosen_screen,
        "reader-side small-genome screening passed different stage-1 survivors"
    );

    // Enabling the reader on an already-densified database must be a no-op.
    let (both, both_screen) = profile(
        &loosen_db,
        "loosen_reader",
        &["--screen-small-genomes", floor],
    );
    assert_eq!(
        both, loosen,
        "reader-side screening changed a database that was already densified at build time"
    );
    assert_eq!(both_screen, loosen_screen);

    // Without the reader the unfloored database screens at the coarse --screen-c, which
    // sees far fewer screen k-mers per genome.
    let (_, off_screen) = profile(&none_db, "off", &["--screen-small-genomes", "0"]);
    assert_ne!(
        off_screen, loosen_screen,
        "--screen-small-genomes 0 should leave the small genomes at the coarse screen rate"
    );
}

/// `profile --two-stage` against a .syl2db with RAW reads (no pre-sketched sample):
/// the reads are sketched in memory and must give exactly the profile that the
/// equivalent pre-sketched sample gives. This is the documented "reads straight to
/// a profile" route in the README, so it is covered for both single-end and
/// paired-end input, along with the -c guard it depends on.
#[serial]
#[test]
fn test_two_stage_profile_raw_reads() {
    fresh();
    let dir = "./tests/results/two_stage_raw_reads";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    // Dense (-c 50) database -> two-stage db.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_c50", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(format!("{}/db_c50.syldb", dir))
        .arg("-o")
        .arg(format!("{}/db2", dir))
        .assert()
        .success()
        .code(0);
    let two_stage_db = format!("{}/db2.syl2db", dir);

    // The same reads, pre-sketched at the database's -c.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);

    // Rows minus the Sample_file column, which names the sketch for a pre-sketched
    // input and the fastq for a raw one.
    let rows_without_sample = |tsv: &str| -> Vec<String> {
        let mut v: Vec<String> = tsv
            .lines()
            .skip(1)
            .map(|l| l.split_once('\t').map(|x| x.1).unwrap_or("").to_string())
            .collect();
        v.sort();
        v
    };

    let profile_of = |args: &[&str]| -> String {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let output = cmd
            .arg("profile")
            .arg("--two-stage")
            .arg(&two_stage_db)
            .args(args)
            .output()
            .expect("Output failed");
        assert!(output.status.success());
        str::from_utf8(&output.stdout)
            .expect("not UTF-8")
            .to_string()
    };

    // Raw single-end reads, sketched on the fly at the database's -c.
    let raw = profile_of(&["-r", "./test_files/o157_reads.fastq.gz", "-c", "50"]);
    assert!(raw.contains("e.coli-o157.fasta.gz"));
    let presketched = profile_of(&[&sample]);
    assert_eq!(
        rows_without_sample(&raw),
        rows_without_sample(&presketched),
        "raw-read two-stage profile differs from the pre-sketched one"
    );

    // The same reads given positionally rather than with -r. Only raw *fastq* is
    // taken as a sample this way: a positional fasta is a genome input, which
    // alongside a .syl2db leaves no read input at all, so raw fasta reads must be
    // given with -r (as the README says).
    assert_eq!(
        rows_without_sample(&profile_of(&[
            "./test_files/o157_reads.fastq.gz",
            "-c",
            "50"
        ])),
        rows_without_sample(&raw),
        "positional raw reads differ from -r"
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--two-stage")
        .arg(&two_stage_db)
        .arg("./test_files/e.coli-K12.fasta.gz")
        .assert()
        .failure();

    // Raw paired-end reads (-1/-2) are sketched and profiled too.
    let paired = profile_of(&[
        "-1",
        "./test_files/k12_R1.fq",
        "-2",
        "./test_files/k12_R2.fq",
        "-c",
        "50",
    ]);
    assert!(
        paired.contains("e.coli-K12.fasta.gz"),
        "paired raw reads did not detect K12: {}",
        paired
    );

    // A .syl2db implies --two-stage, so the flag is optional.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg(&two_stage_db)
        .arg("-r")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-c")
        .arg("50")
        .output()
        .expect("Output failed");
    assert!(output.status.success());
    assert_eq!(
        rows_without_sample(str::from_utf8(&output.stdout).expect("not UTF-8")),
        rows_without_sample(&raw),
        "omitting --two-stage for a .syl2db changed the profile"
    );

    // Raw reads with a -c sparser than the database's dense -c are sketched at the
    // database's -c instead. They used to be skipped, leaving a header-only profile.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let output = cmd
        .arg("profile")
        .arg("--two-stage")
        .arg(&two_stage_db)
        .arg("-r")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-c")
        .arg("200")
        .output()
        .expect("Output failed");
    assert!(output.status.success());
    assert_eq!(
        rows_without_sample(str::from_utf8(&output.stdout).expect("not UTF-8")),
        rows_without_sample(&raw),
        "-c larger than the database -c should sketch reads at the database -c"
    );
}

#[serial]
#[test]
fn test_two_stage_individual_records() {
    fresh();
    let dir = "./tests/results/two_stage_indiv";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    // Dense (-c 50) database built with --individual-records: e.coli-o157 has two
    // records, so multiple database entries share one file name -- the case that
    // must be preserved per record by db-convert (and rejected by the densify
    // fallback).
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("-i")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_c50", dir))
        .assert()
        .success()
        .code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let dense_db = format!("{}/db_c50.syldb", dir);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);

    // Convert to a two-stage db (per-record blocks are written individually).
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(&dense_db)
        .arg("--screen-c")
        .arg("200")
        .arg("-o")
        .arg(format!("{}/db2", dir))
        .assert()
        .success()
        .code(0);
    let two_stage_db = format!("{}/db2.syl2db", dir);

    // Per-record key = genome_file (col 2) + contig name (last col).
    let detected = |tsv: &str| -> Vec<String> {
        let mut v: Vec<String> = tsv
            .lines()
            .skip(1)
            .filter_map(|l| {
                let cols: Vec<&str> = l.split('\t').collect();
                if cols.len() < 2 {
                    return None;
                }
                Some(format!("{}\t{}", cols[1], cols[cols.len() - 1]))
            })
            .collect();
        v.sort();
        v
    };

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let two = cmd
        .arg("profile")
        .arg("--two-stage")
        .arg(&two_stage_db)
        .arg(&sample)
        .output()
        .expect("Output failed");
    assert!(two.status.success());
    let two = str::from_utf8(&two.stdout).expect("not UTF-8").to_string();
    assert!(two.contains("e.coli-o157.fasta.gz"));

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let single = cmd
        .arg("profile")
        .arg(&dense_db)
        .arg(&sample)
        .output()
        .expect("Output failed");
    let single = str::from_utf8(&single.stdout)
        .expect("not UTF-8")
        .to_string();

    // db-convert + two-stage must reproduce single-stage per-record detections
    // (no collapsing/merging of records sharing a file name).
    assert_eq!(
        detected(&two),
        detected(&single),
        "two-stage .syl2db lost or merged individual records vs single-stage"
    );

    // The densify fallback (raw .syldb --two-stage, no db-convert) cannot handle
    // individual records and must error rather than silently corrupt them.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--two-stage")
        .arg("--dense-c")
        .arg("50")
        .arg(&dense_db)
        .arg(&sample)
        .assert()
        .failure();
}

/// Number of genomes `inspect` reports for a seekable database.
fn num_genomes(inspect_stdout: &str) -> u64 {
    inspect_stdout
        .lines()
        .find_map(|l| l.trim().strip_prefix("num_genomes:"))
        .and_then(|v| v.trim().parse().ok())
        .expect("inspect output had no num_genomes")
}

/// Genome files a profile TSV detected, sorted.
fn detected_genomes(tsv: &str) -> Vec<String> {
    let mut v: Vec<String> = tsv
        .lines()
        .skip(1)
        .filter_map(|l| l.split('\t').nth(1).map(|s| s.to_string()))
        .collect();
    v.sort();
    v
}

/// `db-add` grows an existing `.syl2db` in place (and to a separate `-o`) without
/// rebuilding it: the existing dense blocks are copied verbatim and only the stage-1
/// index is rebuilt. The grown database must profile exactly like one built from all
/// the genomes in a single `db-convert`, and must stay checksum-valid.
#[serial]
#[test]
fn test_two_stage_db_add() {
    fresh();
    let dir = "./tests/results/two_stage_db_add";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    // Two genomes now, the third added later; plus an all-three reference database.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_two", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_third", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_all", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);

    let convert = |syldb: &str, out: &str| {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("db-convert")
            .arg(syldb)
            .arg("--screen-c")
            .arg("200")
            .arg("-o")
            .arg(out)
            .assert()
            .success()
            .code(0);
    };
    convert(&format!("{}/db_two.syldb", dir), &format!("{}/grown", dir));
    convert(
        &format!("{}/db_all.syldb", dir),
        &format!("{}/all_at_once", dir),
    );
    let grown = format!("{}/grown.syl2db", dir);
    let all_at_once = format!("{}/all_at_once.syl2db", dir);

    // The two-genome database must not yet see the o157 sample's genome.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let before = cmd
        .arg("profile")
        .arg("--two-stage")
        .arg(&grown)
        .arg(&sample)
        .output()
        .expect("Output failed");
    assert!(before.status.success());
    let before = str::from_utf8(&before.stdout)
        .expect("not UTF-8")
        .to_string();
    assert!(
        !before.contains("e.coli-o157.fasta.gz"),
        "o157 detected before it was added"
    );

    // Grow in place from a pre-sketched .syldb.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&grown)
        .arg(format!("{}/db_third.syldb", dir))
        .assert()
        .success()
        .code(0);

    // Still a valid database, now with three genomes.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspected = cmd.arg("inspect").arg(&grown).output().expect("failed");
    assert!(inspected.status.success());
    let inspected = str::from_utf8(&inspected.stdout).expect("not UTF-8");
    assert!(
        inspected.contains("checksum: ok"),
        "grown db failed its checksum"
    );
    assert_eq!(num_genomes(inspected), 3);

    // Profiling the grown database must match the all-at-once database exactly.
    let profile = |db: &str| -> String {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let out = cmd
            .arg("profile")
            .arg("--two-stage")
            .arg(db)
            .arg(&sample)
            .output()
            .expect("Output failed");
        assert!(out.status.success());
        str::from_utf8(&out.stdout).expect("not UTF-8").to_string()
    };
    let after = profile(&grown);
    let reference = profile(&all_at_once);
    assert!(after.contains("e.coli-o157.fasta.gz"));
    assert_eq!(
        after, reference,
        "db-add produced a different profile from a single db-convert of all genomes"
    );

    // Adding a raw fasta (sketched at the database's own -c/-k) to a separate -o
    // output leaves the input database untouched.
    convert(&format!("{}/db_two.syldb", dir), &format!("{}/base", dir));
    let base = format!("{}/base.syl2db", dir);
    let base_bytes = fs::read(&base).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&base)
        .arg("-g")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/from_fasta", dir))
        .assert()
        .success()
        .code(0);
    assert_eq!(
        fs::read(&base).unwrap(),
        base_bytes,
        "db-add with -o modified the input database"
    );
    let from_fasta = format!("{}/from_fasta.syl2db", dir);
    assert_eq!(
        detected_genomes(&profile(&from_fasta)),
        detected_genomes(&reference),
        "db-add -g detected a different genome set from a single db-convert"
    );

    // An existing -o may be a hard link to the input. It must be replaced through
    // a temporary file rather than opened directly, which would truncate the input
    // database through the shared inode before its blocks can be copied.
    let hardlink_out = format!("{}/hardlink-output.syl2db", dir);
    fs::hard_link(&base, &hardlink_out).unwrap();
    fs::set_permissions(&base, fs::Permissions::from_mode(0o640)).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&base)
        .arg(format!("{}/db_third.syldb", dir))
        .arg("-o")
        .arg(&hardlink_out)
        .assert()
        .success()
        .code(0);
    assert_eq!(
        fs::read(&base).unwrap(),
        base_bytes,
        "db-add through a hard-linked -o modified the input database"
    );
    assert_eq!(
        fs::metadata(&hardlink_out).unwrap().permissions().mode() & 0o777,
        0o640,
        "db-add did not preserve permissions when replacing an existing output"
    );
    assert_eq!(
        detected_genomes(&profile(&hardlink_out)),
        detected_genomes(&reference),
        "db-add through a hard-linked -o produced the wrong genomes"
    );

    // A genome already present is an error by default, and a no-op with
    // --skip-existing (which must leave the database byte-identical).
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&grown)
        .arg(format!("{}/db_third.syldb", dir))
        .assert()
        .failure();
    let grown_bytes = fs::read(&grown).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&grown)
        .arg(format!("{}/db_third.syldb", dir))
        .arg("--skip-existing")
        .assert()
        .success()
        .code(0);
    assert_eq!(
        fs::read(&grown).unwrap(),
        grown_bytes,
        "--skip-existing with nothing to add rewrote the database"
    );

    // A -c mismatch cannot be reconciled (FracMinHash only goes sparser) and must
    // be refused rather than silently mixing incomparable sketches.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("100")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db_c100", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&base)
        .arg(format!("{}/db_c100.syldb", dir))
        .arg("-o")
        .arg(format!("{}/mismatch", dir))
        .assert()
        .failure();
    assert!(
        !Path::new(&format!("{}/mismatch.syl2db", dir)).exists(),
        "a rejected db-add still created its output file"
    );

    // A corrupt database must be refused rather than propagated into the new one.
    let corrupt = format!("{}/corrupt.syl2db", dir);
    fs::write(&corrupt, &base_bytes).unwrap();
    flip_byte(&corrupt, base_bytes.len() as u64 / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&corrupt)
        .arg(format!("{}/db_third.syldb", dir))
        .arg("-o")
        .arg(format!("{}/from_corrupt", dir))
        .assert()
        .failure()
        .stderr(predicate::str::contains("corrupt"));

    // A compressed database sketch (*.syldbc) is accepted as an input too, detected
    // by content rather than extension.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("-g")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("--compressed-output")
        .arg(format!("{}/db_third_c", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&base)
        .arg(format!("{}/db_third_c.syldbc", dir))
        .arg("-o")
        .arg(format!("{}/from_syldbc", dir))
        .assert()
        .success()
        .code(0);
    assert_eq!(
        detected_genomes(&profile(&format!("{}/from_syldbc.syl2db", dir))),
        detected_genomes(&reference),
        "db-add from a .syldbc detected a different genome set"
    );
}

fn num_sketched_kmers(inspect_stdout: &str) -> u64 {
    inspect_stdout
        .lines()
        .find_map(|l| l.trim().strip_prefix("num_sketched_kmers:"))
        .and_then(|v| v.trim().parse().ok())
        .expect("inspect output had no num_sketched_kmers")
}

#[serial]
#[test]
fn test_sketch_merge_single_and_paired() {
    let dir = "./tests/results/test_merge_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();
    let out = format!("{}/combined", dir);

    // --merge collapses paired + single-end inputs into ONE compressed sketch, with
    // the --compressed-database value used as the single output file path.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(&out)
        .arg("-S")
        .arg("merged_sample")
        .assert()
        .success()
        .code(0);

    let merged_path = format!("{}.sylspc", out);
    assert!(
        Path::new(&merged_path).exists(),
        "merged single output file was not written"
    );

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspect = cmd
        .arg("inspect")
        .arg(&merged_path)
        .output()
        .expect("Output failed");
    let inspect = str::from_utf8(&inspect.stdout).expect("Output was not valid UTF-8");
    assert!(inspect.contains("merged_sample"));
    assert!(inspect.contains("paired: true"));
    let merged_kmers = num_sketched_kmers(inspect);

    // Sketching the same inputs individually and then combining them with the `merge`
    // subcommand must yield the identical distinct-k-mer count as the one-pass --merge.
    // Use compressed (*.sylspc) sketches: legacy uncompressed *.sylsp lack read metadata
    // and are rejected as merge inputs.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let via_sub = format!("{}/via_sub", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("merge")
        .arg(format!("{}/k12_R1.fq.paired.sylspc", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylspc", dir))
        .arg("-o")
        .arg(&via_sub)
        .assert()
        .success()
        .code(0);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspect = cmd
        .arg("inspect")
        .arg(format!("{}.sylspc", via_sub))
        .output()
        .expect("Output failed");
    let inspect = str::from_utf8(&inspect.stdout).expect("Output was not valid UTF-8");
    assert_eq!(
        merged_kmers,
        num_sketched_kmers(inspect),
        "one-pass --merge disagreed with sketch + merge subcommand"
    );

    // --merge with a default output directory (./) is rejected: it needs an explicit path.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .assert()
        .failure();

    // A directory-style value (trailing slash, or an existing directory) is likewise
    // rejected rather than writing a hidden file like `<dir>/.sylspc`.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(format!("{}/", dir))
        .assert()
        .failure();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(dir)
        .assert()
        .failure();

    // --merge must not write a partial sketch when one input fails to sketch. A valid read
    // combined with a missing file must fail the whole merge rather than silently sketching
    // only the good input.
    let partial_out = format!("{}/partial", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-r")
        .arg("test_files/does_not_exist.fq")
        .arg("--compressed-database")
        .arg(&partial_out)
        .assert()
        .failure();
    assert!(
        !Path::new(&format!("{}.sylspc", partial_out)).exists(),
        "a partial merged sketch was written despite a failed input"
    );
}

/// Sketching must croak when read inputs were requested but every stream turned out
/// empty -- otherwise a run where an upstream producer emitted nothing (e.g. through a
/// FIFO) would silently exit 0 having sketched nothing. A single non-empty stream among
/// empty ones is fine; only a zero total is an error.
#[serial]
#[test]
fn test_sketch_empty_reads_croaks() {
    let dir = "./tests/results/test_empty_reads_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();
    let empty = format!("{}/empty.fq", dir);
    fs::write(&empty, b"").unwrap();

    // A single empty read stream: nothing was sketched, so exit non-zero rather than
    // silently succeed.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg(&empty)
        .arg("-d")
        .arg(dir)
        .assert()
        .failure()
        .code(1);

    // --merge over only-empty read streams likewise fails (and writes no output file).
    let merged = format!("{}/merged", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg(&empty)
        .arg("--compressed-database")
        .arg(&merged)
        .assert()
        .failure();
    assert!(
        !Path::new(&format!("{}.sylspc", merged)).exists(),
        "an empty merged sketch was written when no reads were sketched"
    );

    // A non-empty stream alongside the empty one is not an error: some reads were sketched.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg(&empty)
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
}

/// `--tolerate-empty-inputs` lets a zero-read stream (e.g. a FIFO from an SRA that has no
/// unpaired reads) count as a valid empty sketch instead of aborting a `--merge`. Without
/// the flag such an input fails the merge; with it, the merge succeeds and equals the
/// non-empty input sketched alone.
#[serial]
#[test]
fn test_sketch_merge_tolerate_empty_inputs() {
    let dir = "./tests/results/test_merge_tolerate_empty_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();
    let empty = format!("{}/empty.fq", dir);
    fs::write(&empty, b"").unwrap();

    // Reference: the good input merged on its own gives the distinct-k-mer count that an
    // empty input, being zero reads, must not change.
    let good_only = format!("{}/good_only", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(&good_only)
        .arg("-S")
        .arg("s")
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspect = cmd
        .arg("inspect")
        .arg(format!("{}.sylspc", good_only))
        .output()
        .expect("Output failed");
    let good_kmers = num_sketched_kmers(str::from_utf8(&inspect.stdout).unwrap());

    // Bug repro: a good input alongside an empty one aborts the merge without the flag,
    // and writes no output.
    let no_flag = format!("{}/no_flag", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-r")
        .arg(&empty)
        .arg("--compressed-database")
        .arg(&no_flag)
        .assert()
        .failure();
    assert!(
        !Path::new(&format!("{}.sylspc", no_flag)).exists(),
        "a merged sketch was written despite an untolerated empty input"
    );

    // With --tolerate-empty-inputs the empty stream is a valid zero-read input: the merge
    // succeeds and matches the good-input-only k-mer count.
    let tolerated = format!("{}/tolerated", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("--tolerate-empty-inputs")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-r")
        .arg(&empty)
        .arg("--compressed-database")
        .arg(&tolerated)
        .arg("-S")
        .arg("s")
        .assert()
        .success()
        .code(0);
    assert!(Path::new(&format!("{}.sylspc", tolerated)).exists());
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspect = cmd
        .arg("inspect")
        .arg(format!("{}.sylspc", tolerated))
        .output()
        .expect("Output failed");
    assert_eq!(
        good_kmers,
        num_sketched_kmers(str::from_utf8(&inspect.stdout).unwrap()),
        "an empty tolerated input changed the merged k-mer count"
    );

    // The flag also covers empty paired-end mates and an empty interleaved stream mixed in
    // with a good single-end input -- all empties are zero reads, so the k-mer count is
    // still that of the good input alone.
    let empty2 = format!("{}/empty2.fq", dir);
    fs::write(&empty2, b"").unwrap();
    let multi = format!("{}/multi", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("--tolerate-empty-inputs")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-1")
        .arg(&empty)
        .arg("-2")
        .arg(&empty2)
        .arg("--interleaved")
        .arg(&empty)
        .arg("--compressed-database")
        .arg(&multi)
        .arg("-S")
        .arg("s")
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let inspect = cmd
        .arg("inspect")
        .arg(format!("{}.sylspc", multi))
        .output()
        .expect("Output failed");
    assert_eq!(
        good_kmers,
        num_sketched_kmers(str::from_utf8(&inspect.stdout).unwrap()),
        "empty paired/interleaved inputs changed the merged k-mer count"
    );

    // A genuine mismatch -- only one mate of a pair empty -- is a real error, not an empty
    // input, so it must still fail even with the flag.
    let mismatch = format!("{}/mismatch", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("--tolerate-empty-inputs")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg(&empty)
        .arg("--compressed-database")
        .arg(&mismatch)
        .assert()
        .failure();

    // Non-merge mode: a run where every input is empty still fails, even with the flag,
    // and must leave NO per-sample sketch files behind -- a tolerated empty input is a
    // zero-read sketch that is not written, so a failed run has no stray artifacts.
    let nm_dir = format!("{}/nonmerge_all_empty", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--tolerate-empty-inputs")
        .arg("-r")
        .arg(&empty)
        .arg("-r")
        .arg(&empty2)
        .arg("-d")
        .arg(&nm_dir)
        .assert()
        .failure();
    let stray: Vec<_> = fs::read_dir(&nm_dir)
        .map(|rd| {
            rd.filter_map(|e| e.ok())
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.ends_with(".sylsp") || n.ends_with(".sylspc"))
                .collect()
        })
        .unwrap_or_default();
    assert!(
        stray.is_empty(),
        "a failed all-empty non-merge run left stray sketch files: {:?}",
        stray
    );

    // The all-empty check spans input categories: a run whose single-end AND paired-end
    // inputs are all empty must still fail even with the flag -- the flag only tolerates
    // empties when some other input has reads, never a wholly empty run. Holds for --merge
    // (no output file) and non-merge alike.
    let mixed_merge = format!("{}/mixed_merge", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("--tolerate-empty-inputs")
        .arg("-r")
        .arg(&empty)
        .arg("-1")
        .arg(&empty)
        .arg("-2")
        .arg(&empty2)
        .arg("--compressed-database")
        .arg(&mixed_merge)
        .assert()
        .failure();
    assert!(
        !Path::new(&format!("{}.sylspc", mixed_merge)).exists(),
        "an all-empty single+paired --merge run wrote an output file"
    );

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--tolerate-empty-inputs")
        .arg("-r")
        .arg(&empty)
        .arg("-1")
        .arg(&empty)
        .arg("-2")
        .arg(&empty2)
        .arg("-d")
        .arg(format!("{}/mixed_nm", dir))
        .assert()
        .failure();
}

/// Interleave two equal-length FASTQ mate files (R1 then R2, per record) into `out`.
/// Used to synthesise a valid interleaved input from the existing paired test files.
fn write_interleaved(r1_path: &str, r2_path: &str, out: &str) {
    let r1 = fs::read_to_string(r1_path).unwrap();
    let r2 = fs::read_to_string(r2_path).unwrap();
    let recs = |s: &str| -> Vec<String> {
        s.lines()
            .collect::<Vec<_>>()
            .chunks(4)
            .filter(|c| c.len() == 4)
            .map(|c| c.join("\n"))
            .collect()
    };
    let (a, b) = (recs(&r1), recs(&r2));
    assert_eq!(a.len(), b.len(), "mate files differ in record count");
    let mut buf = String::new();
    for (x, y) in a.iter().zip(b.iter()) {
        buf.push_str(x);
        buf.push('\n');
        buf.push_str(y);
        buf.push('\n');
    }
    fs::write(out, buf).unwrap();
}

/// The reader-thread split (IO decoupled from k-mer processing) must coexist with
/// `--tolerate-empty-inputs`: an empty stream short-circuits before any reader thread is
/// spawned, while a *good* paired or interleaved input in the same `--merge` run is drained
/// through the threaded path. The prior tolerate-empty test only routed a good single-end
/// input through the threaded path; this covers the paired and interleaved consumers running
/// to completion alongside tolerated empties. The tolerated empties are zero reads, so the
/// merged k-mer count must equal the same good inputs merged without them.
#[serial]
#[test]
fn test_sketch_merge_tolerate_empty_with_good_paired_and_interleaved() {
    let dir = "./tests/results/test_merge_tolerate_empty_good_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();
    let empty = format!("{}/empty.fq", dir);
    let empty2 = format!("{}/empty2.fq", dir);
    fs::write(&empty, b"").unwrap();
    fs::write(&empty2, b"").unwrap();
    let interleaved = format!("{}/k12_interleaved.fq", dir);
    write_interleaved("test_files/k12_R1.fq", "test_files/k12_R2.fq", &interleaved);

    let kmers_of = |sketch: &str| -> u64 {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let out = cmd
            .arg("inspect")
            .arg(sketch)
            .output()
            .expect("inspect failed");
        num_sketched_kmers(str::from_utf8(&out.stdout).unwrap())
    };

    // Reference: the good paired and interleaved inputs merged with no empties present.
    let good = format!("{}/good", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("--interleaved")
        .arg(&interleaved)
        .arg("--compressed-database")
        .arg(&good)
        .arg("-S")
        .arg("s")
        .assert()
        .success()
        .code(0);
    let good_kmers = kmers_of(&format!("{}.sylspc", good));

    // Same good paired + interleaved inputs, now with empty paired, empty interleaved, and
    // empty single-end streams tolerated in the same merge. The good inputs flow through the
    // threaded paired/interleaved paths; the empties are zero reads and must not change the
    // result.
    let mixed = format!("{}/mixed", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("--tolerate-empty-inputs")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-1")
        .arg(&empty)
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-2")
        .arg(&empty2)
        .arg("--interleaved")
        .arg(&interleaved)
        .arg("--interleaved")
        .arg(&empty)
        .arg("-r")
        .arg(&empty)
        .arg("--compressed-database")
        .arg(&mixed)
        .arg("-S")
        .arg("s")
        .assert()
        .success()
        .code(0);
    assert_eq!(
        good_kmers,
        kmers_of(&format!("{}.sylspc", mixed)),
        "tolerated empty streams changed the merged k-mer count of the good threaded inputs"
    );
}

/// Extract the (single) data row's Sample_file (col 1) and Containment_ind (col 12)
/// from a `profile` TSV, skipping the header line.
fn profile_sample_and_containment(stdout: &str) -> (String, String) {
    let row = stdout
        .lines()
        .find(|l| !l.starts_with("Sample_file") && !l.trim().is_empty())
        .expect("no profile data row");
    let cols: Vec<&str> = row.split('\t').collect();
    (cols[0].to_string(), cols[11].to_string())
}

#[serial]
#[test]
fn test_profile_merge_single_and_paired() {
    let dir = "./tests/results/test_profile_merge_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();

    // genome database
    let db = format!("{}/db", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(&db)
        .assert()
        .success()
        .code(0);
    let db_file = format!("{}.syldb", db);

    // profile --merge over paired + single-end reads must emit exactly ONE sample
    // named by -S, not one row-set per input.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("profile")
        .arg(&db_file)
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--merge")
        .arg("-S")
        .arg("combined")
        .output()
        .expect("Output failed");
    let out = str::from_utf8(&out.stdout).expect("Output was not valid UTF-8");
    let data_rows = out
        .lines()
        .filter(|l| !l.starts_with("Sample_file") && !l.trim().is_empty())
        .count();
    assert_eq!(data_rows, 1, "--merge must produce a single merged sample");
    let (name, containment_merge) = profile_sample_and_containment(out);
    assert_eq!(name, "combined");

    // Cross-check: sketch the same inputs, combine them with the `merge` subcommand,
    // and profile the result -- the containment index must be identical. Use compressed
    // (*.sylspc) sketches: legacy *.sylsp lack read metadata and cannot be merged.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-1")
        .arg("test_files/k12_R1.fq")
        .arg("-2")
        .arg("test_files/k12_R2.fq")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let merged = format!("{}/m", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("merge")
        .arg(format!("{}/k12_R1.fq.paired.sylspc", dir))
        .arg(format!("{}/o157_reads.fastq.gz.sylspc", dir))
        .arg("-o")
        .arg(&merged)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("profile")
        .arg(&db_file)
        .arg(format!("{}.sylspc", merged))
        .output()
        .expect("Output failed");
    let out = str::from_utf8(&out.stdout).expect("Output was not valid UTF-8");
    let (_, containment_sub) = profile_sample_and_containment(out);
    assert_eq!(
        containment_merge, containment_sub,
        "profile --merge disagreed with merge subcommand + profile"
    );

    // --merge must reject inputs whose sampling rates disagree: summing sketches made
    // at different -c would silently corrupt containment. Here a c=100 pre-sketched
    // sample is mixed with c=200 raw reads against the c=200 database. Use a compressed
    // (*.sylspc) sketch so it carries read metadata and reaches the c-mismatch check.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-c")
        .arg("100")
        .arg("--compressed-database")
        .arg(format!("{}/c100", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(&db_file)
        .arg(format!("{}/c100/o157_reads.fastq.gz.sylspc", dir))
        .arg("-r")
        .arg("test_files/k12_R1.fq")
        .arg("--merge")
        .assert()
        .failure();

    // --merge must not silently drop an input that fails to load. A pre-sketched sample
    // whose c (300) exceeds the database's (200) is unusable; mixed with a valid raw read
    // the whole merge must fail rather than profile a merged sample that excludes it.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-c")
        .arg("300")
        .arg("--compressed-database")
        .arg(format!("{}/c300", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(&db_file)
        .arg(format!("{}/c300/o157_reads.fastq.gz.sylspc", dir))
        .arg("-r")
        .arg("test_files/k12_R1.fq")
        .arg("--merge")
        .assert()
        .failure();
}

/// Legacy uncompressed *.sylsp sketches carry no read count, so they cannot be merged
/// (read length is undeterminable). Both the `merge` subcommand and `profile --merge`
/// must reject them rather than silently corrupt the merged read length.
#[serial]
#[test]
fn test_merge_rejects_legacy_sylsp() {
    let dir = "./tests/results/test_merge_legacy_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();

    // Sketch two samples to legacy uncompressed *.sylsp (the default -d encoding).
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-r")
        .arg("test_files/k12_R1.fq")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let legacy_a = format!("{}/o157_reads.fastq.gz.sylsp", dir);
    let legacy_b = format!("{}/k12_R1.fq.sylsp", dir);

    // The `merge` subcommand rejects a legacy *.sylsp input.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("merge")
        .arg(&legacy_a)
        .arg(&legacy_b)
        .arg("-o")
        .arg(format!("{}/merged", dir))
        .assert()
        .failure();

    // profile --merge rejects a legacy *.sylsp input mixed with raw reads.
    let db = format!("{}/db", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(&db)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(format!("{}.syldb", db))
        .arg(&legacy_a)
        .arg("-r")
        .arg("test_files/k12_R1.fq")
        .arg("--merge")
        .assert()
        .failure();
}

/// `sketch --merge` selects the output encoding from the output flags; an explicit output
/// path whose suffix names a different encoding is unreadable later, so it is rejected.
#[serial]
#[test]
fn test_sketch_merge_rejects_conflicting_suffix() {
    let dir = "./tests/results/test_merge_suffix_dir";
    if Path::new(dir).exists() {
        let _ = fs::remove_dir_all(dir);
    }
    fs::create_dir_all(dir).unwrap();

    // --compressed-database selects the *.sylspc encoding, but the path ends in *.sylsp.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--merge")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(format!("{}/out.sylsp", dir))
        .assert()
        .failure();

    // The `merge` subcommand no longer produces legacy *.sylsp, so a *.sylsp output path
    // is rejected rather than silently downgraded.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let sample = format!("{}/o157_reads.fastq.gz.sylspc", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("merge")
        .arg(&sample)
        .arg(&sample)
        .arg("-o")
        .arg(format!("{}/merged.sylsp", dir))
        .assert()
        .failure();
}

/// Chop `path` down to `keep` bytes, as a partial write or a bad copy would.
fn truncate_file(path: &str, keep: u64) {
    let f = fs::OpenOptions::new()
        .write(true)
        .open(path)
        .unwrap_or_else(|_| panic!("could not open {} for truncation", path));
    f.set_len(keep).unwrap();
}

fn file_len(path: &str) -> u64 {
    fs::metadata(path).unwrap().len()
}

/// A truncated *.sylspc must be rejected, not silently read as a short sketch.
/// Both a chopped-in-half file and one missing only the zstd frame's trailing
/// checksum are corrupt; the latter still holds every payload byte the reader
/// wants, so it is only caught because the reader drains the frame to its end.
#[serial]
#[test]
fn test_truncated_sylspc_is_rejected() {
    let dir = "./tests/results/truncated_sylspc";
    let _ = fs::remove_dir_all(dir);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("--compressed-database")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let db = format!("{}/db.syldb", dir);
    let sample = format!("{}/o157_reads.fastq.gz.sylspc", dir);
    let intact_len = file_len(&sample);

    // the intact sketch profiles fine
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(&db)
        .arg(&sample)
        .assert()
        .success()
        .code(0);

    // losing only the trailing checksum is still corruption
    let intact = fs::read(&sample).unwrap();
    truncate_file(&sample, intact_len - 4);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile").arg(&db).arg(&sample).assert().failure();

    // ... as is losing half the file
    fs::write(&sample, &intact).unwrap();
    truncate_file(&sample, intact_len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile").arg(&db).arg(&sample).assert().failure();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect").arg(&sample).assert().failure();
}

/// A truncated *.sylspr must be rejected by every reader of the format: `query`
/// against its reference, and `ref-compress --inspect`.
#[serial]
#[test]
fn test_truncated_sylspr_is_rejected() {
    let dir = "./tests/results/truncated_sylspr";
    let _ = fs::remove_dir_all(dir);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(format!("{}/ref", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-compress")
        .arg(format!("{}/o157_reads.fastq.gz.sylsp", dir))
        .arg("-r")
        .arg(format!("{}/ref.sylref", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let db = format!("{}/db.syldb", dir);
    let refdb = format!("{}/ref.sylref", dir);
    let sample = format!("{}/o157_reads.fastq.gz.sylspr", dir);
    let intact_len = file_len(&sample);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("query")
        .arg(&db)
        .arg(&sample)
        .arg("--reference")
        .arg(&refdb)
        .assert()
        .success()
        .code(0);

    // losing only the trailing checksum is still corruption
    let intact = fs::read(&sample).unwrap();
    truncate_file(&sample, intact_len - 4);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("query")
        .arg(&db)
        .arg(&sample)
        .arg("--reference")
        .arg(&refdb)
        .assert()
        .failure();

    // ... as is losing half the file
    fs::write(&sample, &intact).unwrap();
    truncate_file(&sample, intact_len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("query")
        .arg(&db)
        .arg(&sample)
        .arg("--reference")
        .arg(&refdb)
        .assert()
        .failure();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-compress")
        .arg("--inspect")
        .arg(&sample)
        .assert()
        .failure();
}

/// Flip a bit in the byte at `offset`, as bit rot or a bad disk would.
fn flip_byte(path: &str, offset: u64) {
    let mut bytes = fs::read(path).unwrap();
    bytes[offset as usize] ^= 0x01;
    fs::write(path, &bytes).unwrap();
}

/// A corrupt *.sylref must be caught by `inspect`. The seekable databases are read
/// a block at a time, so nothing validates them end to end in normal use; the
/// whole-file checksum in the header is what `inspect` checks.
#[serial]
#[test]
fn test_corrupt_sylref_is_rejected() {
    let dir = "./tests/results/corrupt_sylref";
    let _ = fs::remove_dir_all(dir);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(format!("{}/ref", dir))
        .assert()
        .success()
        .code(0);

    let refdb = format!("{}/ref.sylref", dir);
    let intact = fs::read(&refdb).unwrap();
    let intact_len = intact.len() as u64;

    // the intact reference inspects cleanly, and says so
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect")
        .arg(&refdb)
        .assert()
        .success()
        .code(0)
        .stdout(predicate::str::contains("checksum: ok"));

    // a single flipped bit in the body is caught, even though every offset in the
    // header still points somewhere valid
    flip_byte(&refdb, intact_len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect")
        .arg(&refdb)
        .assert()
        .failure()
        .stderr(predicate::str::contains("corrupt"));

    // ... as is a truncated file
    fs::write(&refdb, &intact).unwrap();
    truncate_file(&refdb, intact_len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect").arg(&refdb).assert().failure();
}

/// As above for the two-stage genome database: a corrupt *.syl2db must be caught by
/// `inspect`.
#[serial]
#[test]
fn test_corrupt_syl2db_is_rejected() {
    let dir = "./tests/results/corrupt_syl2db";
    let _ = fs::remove_dir_all(dir);

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("test_files/e.coli-o157.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(format!("{}/db.syldb", dir))
        .arg("--screen-c")
        .arg("200")
        .arg("-o")
        .arg(format!("{}/db2", dir))
        .assert()
        .success()
        .code(0);

    let two = format!("{}/db2.syl2db", dir);
    let intact = fs::read(&two).unwrap();
    let intact_len = intact.len() as u64;

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect")
        .arg(&two)
        .assert()
        .success()
        .code(0)
        .stdout(predicate::str::contains("checksum: ok"));

    flip_byte(&two, intact_len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect")
        .arg(&two)
        .assert()
        .failure()
        .stderr(predicate::str::contains("corrupt"));

    fs::write(&two, &intact).unwrap();
    truncate_file(&two, intact_len / 2);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("inspect").arg(&two).assert().failure();
}

/// `profile --apply-unknown` rewrites a non-`-u` profile TSV into the profile that
/// `-u` would have produced, using only the sample sketch and the database. The
/// result must match a real `-u` run: `Taxonomic_abundance`, `Adjusted_ANI` and
/// the other columns unchanged, `Eff_cov` relabelled `True_cov` and rescaled, and
/// `Sequence_abundance` rescaled by the covered-bases fraction. Agreement is to the
/// precision of the printed columns, so `True_cov` is compared with a tolerance.
#[serial]
#[test]
fn test_profile_apply_unknown() {
    fresh();
    let dir = "./tests/results/apply_unknown";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();

    // Dense (-c 50) database and read sample.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success()
        .code(0);

    let db = format!("{}/db.syldb", dir);
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);
    let plain = format!("{}/plain.tsv", dir);

    // Baseline profile (no -u) and a real -u profile.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(&db)
        .arg(&sample)
        .arg("-o")
        .arg(&plain)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let real_u = str::from_utf8(
        &cmd.arg("profile")
            .arg("-u")
            .arg(&db)
            .arg(&sample)
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap()
    .to_string();

    // Convert the plain profile into the -u profile without re-profiling.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let applied = str::from_utf8(
        &cmd.arg("profile")
            .arg("--apply-unknown")
            .arg(&plain)
            .arg(&db)
            .arg(&sample)
            .output()
            .unwrap()
            .stdout,
    )
    .unwrap()
    .to_string();

    // Header must carry the True_cov relabelling.
    assert!(applied.lines().next().unwrap().contains("True_cov"));
    assert!(!applied.lines().next().unwrap().contains("\tEff_cov\t"));

    // Compare the two data rows column by column: everything but True_cov must be
    // byte-identical; True_cov must agree within printed-precision rounding.
    let parse = |tsv: &str| -> Vec<Vec<String>> {
        tsv.lines()
            .skip(1)
            .filter(|l| !l.is_empty())
            .map(|l| l.split('\t').map(|s| s.to_string()).collect())
            .collect()
    };
    let real_rows = parse(&real_u);
    let app_rows = parse(&applied);
    assert_eq!(real_rows.len(), app_rows.len());
    assert!(!real_rows.is_empty());
    const COV: usize = 5; // Eff_cov / True_cov column index
    for (r, a) in real_rows.iter().zip(app_rows.iter()) {
        assert_eq!(r.len(), a.len());
        for i in 0..r.len() {
            if i == COV {
                let rv: f64 = r[i].parse().unwrap();
                let av: f64 = a[i].parse().unwrap();
                assert!(
                    (rv - av).abs() <= 0.01,
                    "True_cov mismatch: real {} vs applied {}",
                    rv,
                    av
                );
            } else {
                assert_eq!(r[i], a[i], "column {} differs: {:?} vs {:?}", i, r[i], a[i]);
            }
        }
    }

    // Applying to an already-`-u` profile must be rejected.
    let u_tsv = format!("{}/real_u.tsv", dir);
    fs::write(&u_tsv, &real_u).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--apply-unknown")
        .arg(&u_tsv)
        .arg(&db)
        .arg(&sample)
        .assert()
        .failure()
        .stderr(predicate::str::contains("already produced with -u"));

    // The database is required: without any genome input the command must fail.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--apply-unknown")
        .arg(&plain)
        .arg(&sample)
        .assert()
        .failure();

    // An --individual-records database has several genomes sharing one Genome_file
    // (e.coli-o157 has two records), which the TSV cannot disambiguate; the size
    // lookup would collide, so --apply-unknown must reject it rather than mis-scale.
    let indiv_db = format!("{}/db_indiv", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-c")
        .arg("50")
        .arg("-i")
        .arg("./test_files/e.coli-EC590.fasta.gz")
        .arg("./test_files/e.coli-o157.fasta.gz")
        .arg("./test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(&indiv_db)
        .assert()
        .success()
        .code(0);
    let indiv_db = format!("{}.syldb", indiv_db);
    // Profile against the individual-records db so the TSV matches it, then convert.
    let indiv_plain = format!("{}/indiv_plain.tsv", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(&indiv_db)
        .arg(&sample)
        .arg("-o")
        .arg(&indiv_plain)
        .assert()
        .success()
        .code(0);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--apply-unknown")
        .arg(&indiv_plain)
        .arg(&indiv_db)
        .arg(&sample)
        .assert()
        .failure()
        .stderr(predicate::str::contains("individual-records"));

    // -o must not point at the input TSV: the output is truncated before the input
    // is read, so this would destroy the profile. It must be rejected up front, and
    // the input left intact.
    let before = fs::read(&plain).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--apply-unknown")
        .arg(&plain)
        .arg(&db)
        .arg(&sample)
        .arg("-o")
        .arg(&plain)
        .assert()
        .failure()
        .stderr(predicate::str::contains("same as the input"));
    assert_eq!(fs::read(&plain).unwrap(), before, "input TSV was modified");

    // Two inputs printing the same Sample_file (here, the same sample sketch given
    // twice) map to indistinguishable TSV rows; their scalars would collide, so
    // this must be rejected rather than silently rescaled with one input's stats.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--apply-unknown")
        .arg(&plain)
        .arg(&db)
        .arg(&sample)
        .arg(&sample)
        .assert()
        .failure()
        .stderr(predicate::str::contains("same Sample_file"));

    // An --apply-unknown invocation that is invalid for a reason OTHER than the
    // paths (here `query`, which does not support it) must still be rejected before
    // the -o file is created -- otherwise `File::create` truncates an existing
    // output first. The pre-existing output must survive untouched.
    let existing = format!("{}/existing_output.tsv", dir);
    fs::write(&existing, b"PRECIOUS EXISTING OUTPUT\n").unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("query")
        .arg("--apply-unknown")
        .arg(&plain)
        .arg(&db)
        .arg(&sample)
        .arg("-o")
        .arg(&existing)
        .assert()
        .failure()
        .stderr(predicate::str::contains("only supported for `profile`"));
    assert_eq!(
        fs::read(&existing).unwrap(),
        b"PRECIOUS EXISTING OUTPUT\n",
        "output file was truncated before the invocation was rejected"
    );

    // The same must hold when the rejection comes from validating the INPUT TSV
    // (here an already-`-u` profile), which happens inside apply_unknown_from_tsv:
    // the -o file is created only after the input is accepted, so a bad input must
    // not truncate a pre-existing output.
    let existing2 = format!("{}/existing_output2.tsv", dir);
    fs::write(&existing2, b"PRECIOUS EXISTING OUTPUT 2\n").unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg("--apply-unknown")
        .arg(&u_tsv)
        .arg(&db)
        .arg(&sample)
        .arg("-o")
        .arg(&existing2)
        .assert()
        .failure()
        .stderr(predicate::str::contains("already produced with -u"));
    assert_eq!(
        fs::read(&existing2).unwrap(),
        b"PRECIOUS EXISTING OUTPUT 2\n",
        "output file was truncated before the input TSV was rejected"
    );
}

/// `ref-build --genome-order` must fully determine the contested-k-mer
/// ownership: the same order file gives the same reference whatever order the
/// genome sketches sit in, which is what makes a build reproducible.
#[serial]
#[test]
fn test_ref_build_genome_order_is_reproducible() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";
    let a = "test_files/e.coli-EC590.fasta.gz";
    let b = "test_files/e.coli-K12.fasta.gz";
    let c = "test_files/e.coli-o157.fasta.gz";

    // Two databases holding the same genomes in different orders.
    for (name, order) in [("db1", [a, b, c]), ("db2", [c, b, a])] {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("sketch")
            .args(order)
            .arg("-o")
            .arg(format!("{}/{}", dir, name))
            .arg("-d")
            .arg(dir)
            .assert()
            .success();
    }

    let order_path = format!("{}/order.txt", dir);
    fs::write(&order_path, format!("{}\n{}\n{}\n", a, c, b)).unwrap();

    let mut refs = Vec::new();
    for name in ["db1", "db2"] {
        let out = format!("{}/ref_{}", dir, name);
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("ref-build")
            .arg(format!("{}/{}.syldb", dir, name))
            .arg("--genome-order")
            .arg(&order_path)
            .arg("-o")
            .arg(&out)
            .assert()
            .success();
        refs.push(fs::read(format!("{}.sylref", out)).unwrap());
    }
    assert!(
        refs[0] == refs[1],
        "--genome-order must pin the reference regardless of the .syldb order"
    );

    // A different order file must give a different reference, or the flag is
    // not reaching the tie-break at all.
    let other = format!("{}/order2.txt", dir);
    fs::write(&other, format!("{}\n{}\n{}\n", a, b, c)).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db1.syldb", dir))
        .arg("--genome-order")
        .arg(&other)
        .arg("-o")
        .arg(format!("{}/ref_other", dir))
        .assert()
        .success();
    let other_ref = fs::read(format!("{}/ref_other.sylref", dir)).unwrap();
    assert!(refs[0] != other_ref);
}

/// An order file that does not cover the input is a silent corruption risk -- it
/// would leave holes in the file-id space and shift every later tie-break -- so
/// it must fail loudly instead.
#[serial]
#[test]
fn test_ref_build_genome_order_rejects_incomplete_list() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-EC590.fasta.gz")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();

    let order_path = format!("{}/short.txt", dir);
    fs::write(&order_path, "test_files/e.coli-EC590.fasta.gz\n").unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db.syldb", dir))
        .arg("--genome-order")
        .arg(&order_path)
        .arg("-o")
        .arg(format!("{}/ref", dir))
        .assert()
        .failure();
}

/// Genomes finish sketching in a scheduling-dependent order, so a multi-threaded
/// `sketch` must sort them back into input order before writing, or the same
/// inputs give a different `.syldb` from run to run.
#[serial]
#[test]
fn test_sketch_genome_db_is_reproducible_across_threads() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";
    fs::create_dir_all(dir).unwrap();
    let mut genomes = Vec::new();
    for i in 0..8 {
        for name in ["EC590", "K12", "o157"] {
            let dst = format!("{}/{}_{}.fasta.gz", dir, name, i);
            fs::copy(format!("test_files/e.coli-{}.fasta.gz", name), &dst).unwrap();
            genomes.push(dst);
        }
    }
    let mut dbs = Vec::new();
    for run in 0..4 {
        let out = format!("{}/db_run{}", dir, run);
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("sketch")
            .args(&genomes)
            .arg("-o")
            .arg(&out)
            .arg("-t")
            .arg("4")
            .assert()
            .success();
        dbs.push(fs::read(format!("{}.syldb", out)).unwrap());
    }
    for db in &dbs[1..] {
        assert!(
            *db == dbs[0],
            "the same genomes sketched twice gave different databases"
        );
    }
}

/// splitmix64: a tiny seeded RNG so the simulated reads below are reproducible
/// without a dev-dependency.
struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn read_gz_fasta(path: &str) -> Vec<Vec<u8>> {
    use std::io::Read;
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let mut seqs: Vec<Vec<u8>> = vec![];
    for line in text.lines() {
        if line.starts_with('>') {
            seqs.push(vec![]);
        } else {
            seqs.last_mut()
                .unwrap()
                .extend(line.trim().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    seqs
}

/// Write single-end 150 bp reads (random strand, 0.2% substitution errors) drawn
/// uniformly from each `(genome, coverage)` to `out`.
fn simulate_reads(out: &str, genomes: &[(&str, f64)], seed: u64) {
    use std::io::Write;
    const L: usize = 150;
    let mut rng = SplitMix(seed);
    let mut w = std::io::BufWriter::new(fs::File::create(out).unwrap());
    let mut n = 0;
    for (path, cov) in genomes {
        let seqs = read_gz_fasta(path);
        let total: usize = seqs.iter().map(|s| s.len()).sum();
        let n_reads = (cov * total as f64 / L as f64) as usize;
        for _ in 0..n_reads {
            // Pick a position uniformly over the genome, then its contig.
            let mut pos = rng.below(total);
            let seq = seqs
                .iter()
                .find(|s| {
                    if pos < s.len() {
                        true
                    } else {
                        pos -= s.len();
                        false
                    }
                })
                .unwrap();
            if seq.len() < L {
                continue;
            }
            let start = pos.min(seq.len() - L);
            let mut read: Vec<u8> = seq[start..start + L].to_vec();
            if rng.below(2) == 1 {
                read = read
                    .iter()
                    .rev()
                    .map(|b| match b {
                        b'A' => b'T',
                        b'C' => b'G',
                        b'G' => b'C',
                        b'T' => b'A',
                        x => *x,
                    })
                    .collect();
            }
            for b in read.iter_mut() {
                if rng.unit() < 0.002 {
                    let alts: Vec<u8> = b"ACGT".iter().copied().filter(|x| x != b).collect();
                    *b = alts[rng.below(3)];
                }
            }
            writeln!(
                w,
                "@r{}\n{}\n+\n{}",
                n,
                str::from_utf8(&read).unwrap(),
                "I".repeat(L)
            )
            .unwrap();
            n += 1;
        }
    }
}

/// One parsed `profile` row: (genome, abundance, ANI, eff_cov, kmers_reassigned).
fn profile_rows(tsv: &str) -> Vec<(String, f64, f64, f64, usize)> {
    tsv.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[1].to_string(),
                f[2].parse().unwrap(),
                f[4].parse().unwrap(),
                f[5].parse().unwrap(),
                f[13].parse().unwrap(),
            )
        })
        .collect()
}

/// Build a repeat-tracking `.syl3db` from genome FASTAs, as `profile --reassign em`
/// requires; returns its path.
fn em_db(dir: &str, name: &str, genomes: &[&str]) -> String {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("-g")
        .args(genomes)
        .arg("-o")
        .arg(format!("{}/{}.syl3db", dir, name))
        .assert()
        .success();
    let out = format!("{}/{}.syl3db", dir, name);
    assert!(
        Path::new(&out).exists(),
        "db-convert -g did not write {}",
        out
    );
    out
}

fn run_profile(db: &str, sample: &str, extra: &[&str]) -> Vec<(String, f64, f64, f64, usize)> {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("profile")
        .arg(db)
        .arg(sample)
        .args(extra)
        .output()
        .unwrap();
    assert!(out.status.success());
    profile_rows(str::from_utf8(&out.stdout).unwrap())
}

/// `profile --reassign em` on real genomes: E. coli K-12 and E. fergusonii ATCC
/// 35469 (GTDB r226 species representative, RS_GCF_000026225.1) share ~16% of their
/// sketched k-mers. Winner-take-all hands every shared k-mer to E. coli, so in a
/// mixed sample E. fergusonii loses ~3300 contained k-mers and its ANI drops to ~99.4
/// even though its reads come from that exact genome. The EM gives those k-mers back,
/// and still reports nothing but E. coli in a pure E. coli sample.
#[serial]
#[test]
fn test_profile_em_reassignment_ecoli_efergusonii() {
    let dir = "./tests/results/em_reassign";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let coli = "./test_files/e.coli-K12.fasta.gz";
    let ferg = "./test_files/e.fergusonii-ATCC35469.fasta.gz";

    simulate_reads(&format!("{}/coli2x.fq", dir), &[(coli, 2.)], 11);
    simulate_reads(
        &format!("{}/coli2x_ferg3x.fq", dir),
        &[(coli, 2.), (ferg, 3.)],
        12,
    );
    // Rare E. coli next to abundant E. fergusonii.
    simulate_reads(
        &format!("{}/coli0.05x_ferg3x.fq", dir),
        &[(coli, 0.05), (ferg, 3.)],
        13,
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg(coli)
        .arg(ferg)
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-r")
        .arg(format!("{}/coli2x.fq", dir))
        .arg(format!("{}/coli2x_ferg3x.fq", dir))
        .arg(format!("{}/coli0.05x_ferg3x.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    // The simulated reads are ~70 MB; only their sketches are needed from here on.
    let _ = fs::remove_file(format!("{}/coli2x.fq", dir));
    let _ = fs::remove_file(format!("{}/coli2x_ferg3x.fq", dir));
    let _ = fs::remove_file(format!("{}/coli0.05x_ferg3x.fq", dir));
    let db = em_db(dir, "db", &[coli, ferg]);
    let pure = format!("{}/coli2x.fq.sylsp", dir);
    let mixed = format!("{}/coli2x_ferg3x.fq.sylsp", dir);
    let is_coli = |g: &str| g.contains("K12");

    // Pure E. coli: only E. coli, under both rules -- also when -m 90 lets
    // E. fergusonii (~94% ANI to this sample) through pass 1 as an EM candidate.
    for extra in [
        vec!["--reassign", "winner-take-all"],
        vec!["--reassign", "em"],
        vec!["--reassign", "em", "-m", "90"],
    ] {
        let rows = run_profile(&db, &pure, &extra);
        assert_eq!(rows.len(), 1, "{:?}: {:?}", extra, rows);
        assert!(is_coli(&rows[0].0));
        assert!(rows[0].2 > 99.8, "{:?}", rows);
        // 2x read coverage = 2 * (150-31+1)/150 * 0.998^31 ~ 1.50 k-mer coverage.
        assert!((rows[0].3 - 1.5).abs() < 0.12, "{:?}", rows);
    }

    // Mixed 2x E. coli + 3x E. fergusonii.
    let wta = run_profile(&db, &mixed, &["--reassign", "winner-take-all"]);
    let em = run_profile(&db, &mixed, &["--reassign", "em"]);
    assert_eq!(wta.len(), 2, "{:?}", wta);
    assert_eq!(em.len(), 2, "{:?}", em);
    let pick = |rows: &Vec<(String, f64, f64, f64, usize)>, coli_row: bool| {
        rows.iter()
            .find(|r| is_coli(&r.0) == coli_row)
            .unwrap()
            .clone()
    };
    let (wta_ferg, em_ferg) = (pick(&wta, false), pick(&em, false));
    let em_coli = pick(&em, true);

    // Winner-take-all starves E. fergusonii of the k-mers it shares with E. coli ...
    assert!(wta_ferg.4 > 2500, "{:?}", wta_ferg);
    assert!(wta_ferg.2 < 99.6, "{:?}", wta_ferg);
    // ... the EM hands them back: ANI ~100, and only the k-mers whose sampled copies
    // genuinely came from E. coli (thinning) are lost.
    assert!(em_ferg.4 < 1000, "{:?}", em_ferg);
    assert!(em_ferg.2 > 99.8, "{:?}", em_ferg);
    assert!(em_coli.2 > 99.8, "{:?}", em_coli);
    // Coverages ~1.5 and ~2.25 (3x); abundances ~40/60 (genomes of equal size).
    assert!((em_coli.3 - 1.5).abs() < 0.12, "{:?}", em_coli);
    assert!((em_ferg.3 - 2.25).abs() < 0.15, "{:?}", em_ferg);
    assert!((em_coli.1 - 40.).abs() < 3., "{:?}", em);
    assert!((em_ferg.1 - 60.).abs() < 3., "{:?}", em);

    // Rare (0.05x) E. coli beside 3x E. fergusonii: still detected, and its
    // coverage (~0.05 * 0.8 * 0.94 ~ 0.038) not inflated by E. fergusonii's counts.
    // With only ~600 contained k-mers the estimate is noisy (+-50%) under either
    // rule, so the bound only excludes the failure of an earlier mean-based M-step
    // (consistently ~0.09, ANI ~97), and asks EM to be no worse than winner-take-all.
    let rare_sample = format!("{}/coli0.05x_ferg3x.fq.sylsp", dir);
    let rare = run_profile(&db, &rare_sample, &["--reassign", "em"]);
    let rare_wta = run_profile(&db, &rare_sample, &["--reassign", "winner-take-all"]);
    assert_eq!(rare.len(), 2, "{:?}", rare);
    let (rare_coli, rare_coli_wta) = (pick(&rare, true), pick(&rare_wta, true));
    assert!(rare_coli.3 > 0.02 && rare_coli.3 < 0.075, "{:?}", rare_coli);
    assert!(
        (rare_coli.3 - 0.038).abs() <= (rare_coli_wta.3 - 0.038).abs() + 0.01,
        "{:?} vs {:?}",
        rare_coli,
        rare_coli_wta
    );
    assert!(rare_coli.2 >= rare_coli_wta.2 - 0.1, "{:?}", rare_coli);

    // K-12 reads against two other E. coli strains: O157 takes EM shares of the
    // k-mers it shares with EC590 but is then filtered out, and its shares must go
    // back to EC590 (EM is re-run over the survivors). Before that fix EC590 lost
    // ~220 k-mers and ~2% of its coverage relative to winner-take-all.
    let strains = em_db(
        dir,
        "strains",
        &[
            "./test_files/e.coli-EC590.fasta.gz",
            "./test_files/e.coli-o157.fasta.gz",
        ],
    );
    let s_wta = run_profile(&strains, &pure, &["--reassign", "winner-take-all"]);
    let s_em = run_profile(&strains, &pure, &["--reassign", "em"]);
    assert_eq!(s_em.len(), 1, "{:?}", s_em);
    assert!(s_em[0].0.contains("EC590"), "{:?}", s_em);
    assert_eq!(s_em[0].4, 0, "{:?}", s_em);
    assert_eq!(s_em, s_wta);
}

/// `--debug` logs the sample's estimated read identity, which only exists under
/// -u; it used to unwrap it and panic on every run without -u.
#[serial]
#[test]
fn test_debug_logging_without_estimate_unknown() {
    for sub in ["profile", "query"] {
        for extra in [vec![], vec!["-u"]] {
            let mut cmd = Command::cargo_bin("weebill").unwrap();
            cmd.arg(sub)
                .arg("./test_files/e.coli-K12.fasta.gz")
                .arg("./test_files/o157_reads.fastq.gz")
                .args(&extra)
                .arg("--debug")
                .assert()
                .success();
        }
    }
}

/// The EM's per-genome λ for every `--reassign em` genome, parsed from
/// `--log-reassignments` (last EM round wins).
fn em_lambdas(db: &str, sample: &str) -> std::collections::HashMap<String, f64> {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("profile")
        .arg(db)
        .arg(sample)
        .args(["--reassign", "em", "--log-reassignments"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let mut lambdas = std::collections::HashMap::new();
    for l in str::from_utf8(&out.stderr).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() > 5 && f[0].ends_with("EM") && f[4].starts_with("lambda=") {
            lambdas.insert(f[2].to_string(), f[4]["lambda=".len()..].parse().unwrap());
        }
    }
    lambdas
}

/// sylph's high-coverage (median 3-14) coverage estimate implied by an EM λ: the
/// zero-truncated Poisson mean, i.e. the mean of the non-zero counts.
fn ztp_mean(lam: f64) -> f64 {
    lam / (1. - (-lam).exp())
}

/// At high coverage (median k-mer count > 2) sylph does not fit a Poisson: it
/// reports the mean of the contained k-mers' counts (or their median from 15 up).
/// The EM must estimate each genome's λ from the same statistic (as the Poisson
/// rate with that zero-truncated mean), or it splits shared k-mers by coverages
/// that disagree with the ones reported. Its modal-ratio estimate used to be biased
/// low there (K-12 alone at 8x: 5.87 vs sylph's 5.96; 8x K-12 + 8x E. fergusonii:
/// 5.68 vs 5.96 for E. fergusonii).
#[serial]
#[test]
fn test_profile_em_high_coverage_matches_sylph() {
    let dir = "./tests/results/em_reassign_high_cov";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let coli = "./test_files/e.coli-K12.fasta.gz";
    let ferg = "./test_files/e.fergusonii-ATCC35469.fasta.gz";
    simulate_reads(&format!("{}/coli8x.fq", dir), &[(coli, 8.)], 21);
    simulate_reads(
        &format!("{}/coli8x_ferg8x.fq", dir),
        &[(coli, 8.), (ferg, 8.)],
        24,
    );
    simulate_reads(
        &format!("{}/coli1x_ferg8x.fq", dir),
        &[(coli, 1.), (ferg, 8.)],
        25,
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg(coli)
        .arg(ferg)
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-r")
        .arg(format!("{}/coli8x.fq", dir))
        .arg(format!("{}/coli8x_ferg8x.fq", dir))
        .arg(format!("{}/coli1x_ferg8x.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let _ = fs::remove_file(format!("{}/coli8x.fq", dir));
    let _ = fs::remove_file(format!("{}/coli8x_ferg8x.fq", dir));
    let _ = fs::remove_file(format!("{}/coli1x_ferg8x.fq", dir));
    let db = em_db(dir, "db", &[coli, ferg]);
    let pure = format!("{}/coli8x.fq.sylsp", dir);
    let mixed = format!("{}/coli8x_ferg8x.fq.sylsp", dir);

    // Pure K-12: a single candidate whose k-mers are all unique, so the EM's λ
    // gives exactly sylph's coverage estimate (8x reads ~ 6.0 k-mer coverage).
    let rows = run_profile(&db, &pure, &["--reassign", "em"]);
    assert_eq!(rows.len(), 1, "{:?}", rows);
    let lambdas = em_lambdas(&db, &pure);
    let lam = ztp_mean(lambdas[&rows[0].0]);
    assert!((lam - rows[0].3).abs() < 2e-3, "{} vs {:?}", lam, rows);
    assert!((rows[0].3 - 6.).abs() < 0.15, "{:?}", rows);

    // 8x + 8x: each genome's EM λ agrees with its reported coverage, both are
    // ~6.0, and the abundances are ~50/50 (genomes of about equal size).
    let rows = run_profile(&db, &mixed, &["--reassign", "em"]);
    assert_eq!(rows.len(), 2, "{:?}", rows);
    let lambdas = em_lambdas(&db, &mixed);
    for r in rows.iter() {
        let lam = ztp_mean(lambdas[&r.0]);
        assert!(
            (lam - r.3).abs() < 0.005 * r.3,
            "EM lambda {} vs Eff_cov {:?}",
            lam,
            r
        );
        assert!((r.3 - 6.).abs() < 0.15, "{:?}", rows);
        assert!((r.1 - 50.).abs() < 1., "{:?}", rows);
        assert!(r.2 > 99.8, "{:?}", rows);
    }

    // 1x K-12 beside 8x E. fergusonii: the low-coverage genome goes through the
    // modal-ratio branch, the high-coverage one through sylph's mean, within one
    // EM. Expected k-mer coverages ~0.75 and ~6.0, abundances ~11/89.
    let mixed = format!("{}/coli1x_ferg8x.fq.sylsp", dir);
    let wta = run_profile(&db, &mixed, &["--reassign", "winner-take-all"]);
    let rows = run_profile(&db, &mixed, &["--reassign", "em"]);
    assert_eq!(rows.len(), 2, "{:?}", rows);
    let lambdas = em_lambdas(&db, &mixed);
    let is_coli = |g: &str| g.contains("K12");
    let coli_row = rows.iter().find(|r| is_coli(&r.0)).unwrap();
    let ferg_row = rows.iter().find(|r| !is_coli(&r.0)).unwrap();
    let wta_ferg = wta.iter().find(|r| !is_coli(&r.0)).unwrap();
    // E. fergusonii (median 6): EM λ gives sylph's estimate; with the modal ratio
    // it gave 5.99 vs a reported 6.01.
    let lam = ztp_mean(lambdas[&ferg_row.0]);
    assert!(
        (lam - ferg_row.3).abs() < 0.002 * ferg_row.3,
        "EM lambda {} vs Eff_cov {:?}",
        lam,
        ferg_row
    );
    assert!((ferg_row.3 - 6.).abs() < 0.15, "{:?}", rows);
    assert!((ferg_row.1 - 88.9).abs() < 1., "{:?}", rows);
    // Winner-take-all strips E. fergusonii of the k-mers it shares with E. coli;
    // the EM gives them back.
    assert!(wta_ferg.4 > 2500 && wta_ferg.2 < 99.6, "{:?}", wta_ferg);
    assert!(ferg_row.4 < 100 && ferg_row.2 > 99.8, "{:?}", ferg_row);
    // E. coli (median 1): modal ratio, close to its reported coverage.
    let lam = lambdas[&coli_row.0];
    assert!(
        (lam - coli_row.3).abs() < 0.03 * coli_row.3,
        "EM lambda {} vs Eff_cov {:?}",
        lam,
        coli_row
    );
    assert!((coli_row.3 - 0.75).abs() < 0.05, "{:?}", rows);
    assert!((coli_row.1 - 11.1).abs() < 1., "{:?}", rows);
    assert!(coli_row.2 > 99.8, "{:?}", rows);
}

fn profile_stdout(db: &str, sample: &str) -> String {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("profile")
        .arg(db)
        .arg(sample)
        .args(["--reassign", "em", "-t", "4"])
        .output()
        .unwrap();
    assert!(out.status.success());
    String::from_utf8(out.stdout).unwrap()
}

/// Two very close E. coli strains (K-12 and EC590), both at high coverage, share
/// most of their k-mers, so how the EM splits those decides the abundances. With
/// the old modal-ratio M-step their λs were biased low by different amounts
/// (6.17 vs 5.69 at 8x each), and the profile came out 51.7/48.3 with coverages
/// 6.19/5.79 instead of 50/50 at ~6.0.
#[serial]
#[test]
fn test_profile_em_high_coverage_close_strains() {
    let dir = "./tests/results/em_reassign_strains";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let k12 = "./test_files/e.coli-K12.fasta.gz";
    let ec590 = "./test_files/e.coli-EC590.fasta.gz";
    let o157 = "./test_files/e.coli-o157.fasta.gz";
    simulate_reads(
        &format!("{}/k12_8x_ec590_8x.fq", dir),
        &[(k12, 8.), (ec590, 8.)],
        32,
    );
    simulate_reads(
        &format!("{}/k12_20x_ec590_5x.fq", dir),
        &[(k12, 20.), (ec590, 5.)],
        33,
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg(k12)
        .arg(o157)
        .arg(ec590)
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-r")
        .arg(format!("{}/k12_8x_ec590_8x.fq", dir))
        .arg(format!("{}/k12_20x_ec590_5x.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let _ = fs::remove_file(format!("{}/k12_8x_ec590_8x.fq", dir));
    let _ = fs::remove_file(format!("{}/k12_20x_ec590_5x.fq", dir));
    let db = em_db(dir, "db", &[k12, o157, ec590]);
    let pick = |rows: &Vec<(String, f64, f64, f64, usize)>, name: &str| {
        rows.iter()
            .find(|r| r.0.contains(name))
            .unwrap_or_else(|| panic!("{} missing: {:?}", name, rows))
            .clone()
    };

    // 8x + 8x: ~6.0 k-mer coverage each (6.02 expected, 5.96 for K-12 alone),
    // genomes of about equal size, so 50/50.
    let rows = run_profile(
        &db,
        &format!("{}/k12_8x_ec590_8x.fq.sylsp", dir),
        &["--reassign", "em"],
    );
    assert_eq!(rows.len(), 2, "{:?}", rows);
    for name in ["K12", "EC590"] {
        let r = pick(&rows, name);
        assert!((r.1 - 50.).abs() < 0.6, "{:?}", rows);
        assert!((r.3 - 6.).abs() < 0.1, "{:?}", rows);
        assert!(r.2 > 99.9, "{:?}", rows);
    }

    // 20x K-12 + 5x EC590 (alone they give 15.0 and 3.80, so ~79.8/20.2).
    // Winner-take-all loses EC590 altogether here. Three ways the EM overshot it:
    // - taking π as the plain contained fraction at high coverage shrank it each
    //   iteration (to 0.90): ~2000 EC590 k-mers lost, ANI 99.64, coverage 4.19;
    // - outlier caps from EC590's pass-1 median (18, as its k-mers also carry
    //   K-12's counts) let ~25 K-12 repeat k-mers that K-12's sketch dropped as
    //   duplicates into EC590's fit: 4.04 -> 3.96 when refitted;
    // - using sylph's non-zero mean itself as the Poisson rate: -> 3.78.
    let rows = run_profile(
        &db,
        &format!("{}/k12_20x_ec590_5x.fq.sylsp", dir),
        &["--reassign", "em"],
    );
    assert_eq!(rows.len(), 2, "{:?}", rows);
    let (k, e) = (pick(&rows, "K12"), pick(&rows, "EC590"));
    assert!((k.3 - 15.).abs() < 0.5, "{:?}", rows);
    assert!(e.2 > 99.8, "{:?}", rows);
    assert!(e.4 < 1000, "{:?}", rows);
    assert!((e.3 - 3.8).abs() < 0.1, "{:?}", rows);
    assert!((e.1 - 20.2).abs() < 0.5, "{:?}", rows);

    // The output does not depend on the order pass 1 happens to collect the
    // candidates in (thread completion order): it used to vary between runs, e.g.
    // 51.69 or 51.80 for K-12 in the 8x + 8x sample.
    let sample = format!("{}/k12_8x_ec590_8x.fq.sylsp", dir);
    let first = profile_stdout(&db, &sample);
    for _ in 0..7 {
        assert_eq!(profile_stdout(&db, &sample), first);
    }
}

fn profile_tsv(db: &str, sample: &str, extra: &[&str]) -> Vec<Vec<String>> {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("profile")
        .arg(db)
        .arg(sample)
        .args(extra)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    str::from_utf8(&out.stdout)
        .unwrap()
        .lines()
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

fn inspect_yaml(file: &str) -> String {
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd.arg("inspect").arg(file).output().unwrap();
    assert!(out.status.success());
    String::from_utf8(out.stdout).unwrap()
}

/// `--reassign em` (and `--detect-missing-relatives`) only run on a `.syl3db`, which
/// records each genome's repeated k-mers and so is a separate format from sylph's
/// `.syl2db`. `db-convert` writes a `.syl2db` by default, from FASTA or a `.syldb`, and
/// a `.syl3db` only when the output is named for one (and every genome is FASTA). `db-add` keeps a database's format, refusing a
/// `.syldb` genome (whose repeats are unknown) for a `.syl3db` and an output named for
/// the other format.
#[serial]
#[test]
fn test_em_requires_repeat_tracking_database() {
    let dir = "./tests/results/em_repeat_db";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let k12 = "./test_files/e.coli-K12.fasta.gz";
    let o157 = "./test_files/e.coli-o157.fasta.gz";
    let ec590 = "./test_files/e.coli-EC590.fasta.gz";
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg(k12)
        .arg(o157)
        .arg("-o")
        .arg(format!("{}/plain", dir))
        .arg("-r")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let sample = format!("{}/o157_reads.fastq.gz.sylsp", dir);
    let plain = format!("{}/plain.syldb", dir);
    let magic = |p: &str| fs::read(p).unwrap()[0..5].to_vec();

    // A .syl2db by default, from a .syldb or FASTA; a .syl3db from FASTA when asked for.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(&plain)
        .arg("-o")
        .arg(format!("{}/from_syldb", dir))
        .assert()
        .success()
        .stderr(predicate::str::contains("`profile --reassign em` needs"));
    let syl2 = format!("{}/from_syldb.syl2db", dir);
    let syl3 = em_db(dir, "rep", &[k12, o157]);
    assert_eq!(magic(&syl2), b"SY2D\x03");
    assert_eq!(magic(&syl3), b"SY3D\x01");
    let y2 = inspect_yaml(&syl2);
    assert!(
        y2.contains("format: .syl2db")
            && y2.contains("version: 3")
            && y2.contains("tracks_repeats: false"),
        "{}",
        y2
    );
    let y3 = inspect_yaml(&syl3);
    assert!(
        y3.contains("format: .syl3db")
            && y3.contains("version: 1")
            && y3.contains("tracks_repeats: true")
            && y3.contains("checksum: ok"),
        "{}",
        y3
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("-g")
        .arg(k12)
        .arg(o157)
        .arg("-o")
        .arg(format!("{}/fasta", dir))
        .assert()
        .success();
    let fasta_syl2 = format!("{}/fasta.syl2db", dir);
    assert_eq!(magic(&fasta_syl2), b"SY2D\x03");
    assert!(!Path::new(&format!("{}/fasta.syl3db", dir)).exists());
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("-g")
        .arg(k12)
        .arg(o157)
        .arg("-o")
        .arg(format!("{}/named.syl2db", dir))
        .assert()
        .success();
    assert_eq!(magic(&format!("{}/named.syl2db", dir)), b"SY2D\x03");
    assert!(!Path::new(&format!("{}/named.syl2db.syl2db", dir)).exists());
    // A .syl3db cannot be made from a .syldb.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(&plain)
        .arg("-o")
        .arg(format!("{}/bad.syl3db", dir))
        .assert()
        .failure()
        .stderr(predicate::str::contains("give them as FASTA"));
    assert!(!Path::new(&format!("{}/bad.syl3db", dir)).exists());

    // EM refuses anything but a .syl3db.
    for db in [&plain, &syl2, &fasta_syl2] {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("profile")
            .arg(db)
            .arg(&sample)
            .args(["--reassign", "em"])
            .assert()
            .failure()
            .stderr(predicate::str::contains(
                "requires a repeat-tracking two-stage database (.syl3db)",
            ));
    }
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("profile")
        .arg(&syl3)
        .arg(&sample)
        .arg("--detect-missing-relatives")
        .assert()
        .failure()
        .stderr(predicate::str::contains("requires --reassign em"));

    // Both modes report Shared_only_with, the mixture columns appear under EM only,
    // and winner-take-all gives the same profile from either format.
    let wta2 = profile_tsv(&syl2, &sample, &[]);
    let wta3 = profile_tsv(&syl3, &sample, &[]);
    assert_eq!(wta2, wta3);
    assert_eq!(profile_tsv(&fasta_syl2, &sample, &[]), wta3);
    assert_eq!(wta3[0][15], "Shared_only_with");
    assert_eq!(wta3[0].len(), 16);
    let em = profile_tsv(&syl3, &sample, &["--reassign", "em"]);
    assert_eq!(em[0][15], "Shared_only_with");
    assert_eq!(em[0].len(), 16);
    let em_mix = profile_tsv(
        &syl3,
        &sample,
        &["--reassign", "em", "--detect-missing-relatives"],
    );
    assert_eq!(
        em_mix[0][15..],
        [
            "Shared_only_with",
            "Mixture_LLR",
            "Mixture_rates",
            "Mixture_high_fraction",
            "Missing_relative"
        ]
    );
    assert!(em_mix.len() > 1);
    for row in &em_mix[1..] {
        assert_eq!(row.len(), 20, "{:?}", row);
    }

    // db-add keeps the format: -g genomes go into either, a .syldb only into a .syl2db,
    // and an output named for the other format is refused.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg(ec590)
        .arg("-o")
        .arg(format!("{}/ec590", dir))
        .assert()
        .success();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&syl3)
        .arg(format!("{}/ec590.syldb", dir))
        .arg("-o")
        .arg(format!("{}/rep_bad", dir))
        .assert()
        .failure()
        .stderr(predicate::str::contains("add it from its FASTA with -g"));
    for (db, out) in [(&syl3, "x.syl2db"), (&syl2, "x.syl3db")] {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        cmd.arg("db-add")
            .arg("-D")
            .arg(db)
            .arg("-g")
            .arg(ec590)
            .arg("-o")
            .arg(format!("{}/{}", dir, out))
            .assert()
            .failure()
            .stderr(predicate::str::contains("db-add keeps a database's format"));
        assert!(!Path::new(&format!("{}/{}", dir, out)).exists());
    }
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&syl3)
        .arg("-g")
        .arg(ec590)
        .arg("-o")
        .arg(format!("{}/rep_added", dir))
        .assert()
        .success();
    let rep_added = format!("{}/rep_added.syl3db", dir);
    let y = inspect_yaml(&rep_added);
    assert!(
        y.contains("format: .syl3db") && y.contains("num_genomes: 3"),
        "{}",
        y
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&syl2)
        .arg("-g")
        .arg(ec590)
        .arg("-o")
        .arg(format!("{}/syl2_added", dir))
        .assert()
        .success();
    let y = inspect_yaml(&format!("{}/syl2_added.syl2db", dir));
    assert!(
        y.contains("format: .syl2db") && y.contains("num_genomes: 3"),
        "{}",
        y
    );
    // The grown .syl3db profiles the same as one built in one go.
    let rep_all = em_db(dir, "rep_all", &[k12, o157, ec590]);
    let a = profile_tsv(&rep_all, &sample, &["--reassign", "em"]);
    let b = profile_tsv(&rep_added, &sample, &["--reassign", "em"]);
    let strip = |t: &Vec<Vec<String>>| -> Vec<Vec<String>> {
        let mut v: Vec<Vec<String>> = t[1..].to_vec();
        v.sort();
        v
    };
    assert_eq!(strip(&a), strip(&b));
}

/// Write a FASTA of one sequence, gzipped (as `simulate_reads` reads).
fn write_gz_fasta(path: &str, name: &str, seq: &[u8]) {
    use std::io::Write;
    let mut w =
        flate2::write::GzEncoder::new(fs::File::create(path).unwrap(), flate2::Compression::fast());
    writeln!(w, ">{}", name).unwrap();
    for line in seq.chunks(80) {
        w.write_all(line).unwrap();
        w.write_all(b"\n").unwrap();
    }
    w.finish().unwrap();
}

fn random_seq(n: usize, seed: u64) -> Vec<u8> {
    let mut rng = SplitMix(seed);
    (0..n).map(|_| b"ACGT"[rng.below(4)]).collect()
}

/// When every k-mer of a genome found in the sample is also in another candidate,
/// and none of its own k-mers is, the counts cannot tell the two apart. Two
/// genomes here share 3 Mbp of K-12 and each has 0.5 Mbp of its own; the reads come
/// from the shared part only. Whichever genome the EM or winner-take-all keeps,
/// `Shared_only_with` names the other. Ordinary profiles report NA.
#[serial]
#[test]
fn test_em_reports_shared_only_genomes() {
    let dir = "./tests/results/em_shared_only";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let k12 = read_gz_fasta("./test_files/e.coli-K12.fasta.gz");
    let core = &k12[0][..3_000_000];
    let (a, b, c) = (
        format!("{}/a.fasta.gz", dir),
        format!("{}/b.fasta.gz", dir),
        format!("{}/core.fasta.gz", dir),
    );
    write_gz_fasta(&a, "a", &[core, &random_seq(500_000, 71)[..]].concat());
    write_gz_fasta(&b, "b", &[core, &random_seq(500_000, 72)[..]].concat());
    write_gz_fasta(&c, "core", core);
    simulate_reads(&format!("{}/core5x.fq", dir), &[(c.as_str(), 5.)], 73);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg(format!("{}/core5x.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let _ = fs::remove_file(format!("{}/core5x.fq", dir));
    let db = em_db(dir, "ab", &[&a, &b]);
    for mode in ["em", "winner-take-all"] {
        let rows = profile_tsv(
            &db,
            &format!("{}/core5x.fq.sylsp", dir),
            &["--reassign", mode],
        );
        assert_eq!(rows.len(), 2, "{}: {:?}", mode, rows);
        let other = if rows[1][1] == a { &b } else { &a };
        assert_eq!(&rows[1][15], other, "{}: {:?}", mode, rows);
    }

    // A genome with k-mers of its own in the sample is not ambiguous.
    let db = em_db(dir, "a_k12", &[&a, "./test_files/e.coli-K12.fasta.gz"]);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg("./test_files/o157_reads.fastq.gz")
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    for mode in ["em", "winner-take-all"] {
        let rows = profile_tsv(
            &db,
            &format!("{}/o157_reads.fastq.gz.sylsp", dir),
            &["--reassign", mode],
        );
        assert!(rows.len() > 1);
        for row in &rows[1..] {
            assert_eq!(row[15], "NA", "{}: {:?}", mode, rows);
        }
    }
}

/// `--detect-missing-relatives`: 8x K-12 + 8x E. fergusonii profiled against a
/// database without E. fergusonii. The ~17% of K-12's k-mers that E. fergusonii
/// shares get both genomes' coverage, so K-12's counts show two rates: its own
/// (~6.0) and K-12 + E. fergusonii (~12). With E. fergusonii in the database, or
/// with K-12 alone in the sample, nothing is flagged.
#[serial]
#[test]
fn test_em_detect_missing_relatives() {
    let dir = "./tests/results/em_missing_relatives";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let k12 = "./test_files/e.coli-K12.fasta.gz";
    let ec590 = "./test_files/e.coli-EC590.fasta.gz";
    let ferg = "./test_files/e.fergusonii-ATCC35469.fasta.gz";
    simulate_reads(
        &format!("{}/k12_8x_ferg_8x.fq", dir),
        &[(k12, 8.), (ferg, 8.)],
        51,
    );
    simulate_reads(&format!("{}/k12_8x.fq", dir), &[(k12, 8.)], 52);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg(format!("{}/k12_8x_ferg_8x.fq", dir))
        .arg(format!("{}/k12_8x.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let _ = fs::remove_file(format!("{}/k12_8x_ferg_8x.fq", dir));
    let _ = fs::remove_file(format!("{}/k12_8x.fq", dir));
    let mixed = format!("{}/k12_8x_ferg_8x.fq.sylsp", dir);
    let pure = format!("{}/k12_8x.fq.sylsp", dir);
    let no_ferg = em_db(dir, "no_ferg", &[k12, ec590]);
    let full = em_db(dir, "full", &[k12, ec590, ferg]);
    let flags = ["--reassign", "em", "--detect-missing-relatives"];
    let f = |x: &str| -> f64 { x.parse().unwrap() };

    let rows = profile_tsv(&no_ferg, &mixed, &flags);
    assert_eq!(rows.len(), 2, "{:?}", rows);
    let r = &rows[1];
    assert!(r[1].contains("K12"), "{:?}", r);
    // E. fergusonii's shared coverage inflates K-12's own estimate (~7.5).
    assert!(f(&r[5]) > 6.8, "{:?}", r);
    assert_eq!(r[19], "yes", "{:?}", r);
    assert!(f(&r[16]) > 500., "{:?}", r);
    let (lo, hi) = r[17].split_once(',').unwrap();
    assert!((f(lo) - 6.0).abs() < 0.3, "{:?}", r);
    assert!((f(hi) - f(lo) - 6.0).abs() < 0.6, "{:?}", r);
    assert!(f(&r[18]) > 0.1 && f(&r[18]) < 0.4, "{:?}", r);

    for (db, sample) in [(&full, &mixed), (&no_ferg, &pure), (&full, &pure)] {
        let rows = profile_tsv(db, sample, &flags);
        assert!(rows.len() > 1);
        for r in &rows[1..] {
            assert_eq!(r[19], "no", "{} {}: {:?}", db, sample, r);
            assert!(f(&r[16]) < 30., "{:?}", r);
        }
    }
}

/// Parse `inspect` YAML of a `.syldb` into (genome_kmers_num, genome_size) per entry.
fn syldb_kmers_and_sizes(file: &str) -> Vec<(usize, usize)> {
    let y = inspect_yaml(file);
    let field = |key: &str| -> Vec<usize> {
        y.lines()
            .filter_map(|l| l.trim().strip_prefix(key))
            .map(|v| v.trim().parse().unwrap())
            .collect()
    };
    field("genome_kmers_num:")
        .into_iter()
        .zip(field("genome_size:"))
        .collect()
}

/// `--transcriptomes`: an assembled transcriptome whose splice variants share exons.
/// Sketched as a genome, a k-mer in several isoforms is a repeat and dropped, so
/// almost nothing is left; as a transcriptome every distinct k-mer is kept once, the
/// size is the non-redundant length, and reads from the genes profile at the right
/// coverage and ANI, through `sketch`, `db-convert` (a .syl2db by default and a .syl3db
/// for `--reassign em`) and `db-add`.
#[serial]
#[test]
fn test_transcriptome_database() {
    use std::io::Write;
    let dir = "./tests/results/transcriptome";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    // 40 genes of 4 exons x 3 kbp; three isoforms each: all exons, skip exon 2, skip
    // exon 3. Exons 1 and 4 are in all three isoforms, 2 and 3 in two.
    let (n_genes, exon_len) = (40, 3000);
    let tx = format!("{}/tx.fasta", dir);
    let genes = format!("{}/genes.fasta.gz", dir);
    let mut w = std::io::BufWriter::new(fs::File::create(&tx).unwrap());
    let mut all_genes = vec![];
    for g in 0..n_genes {
        let ex: Vec<Vec<u8>> = (0..4)
            .map(|e| random_seq(exon_len, 1000 + 4 * g as u64 + e))
            .collect();
        for (i, iso) in [[0, 1, 2, 3].as_slice(), &[0, 2, 3], &[0, 1, 3]]
            .iter()
            .enumerate()
        {
            writeln!(w, ">gene{}_iso{}", g, i).unwrap();
            let s: Vec<u8> = iso.iter().flat_map(|&e| ex[e].clone()).collect();
            w.write_all(&s).unwrap();
            w.write_all(b"\n").unwrap();
        }
        all_genes.extend(ex.concat());
    }
    drop(w);
    let distinct_len = n_genes * 4 * exon_len;
    write_gz_fasta(&genes, "genes", &all_genes);

    // `sketch`: genome vs transcriptome treatment of the same FASTA.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-g")
        .arg(&tx)
        .arg("-o")
        .arg(format!("{}/as_genome", dir))
        .assert()
        .success();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--transcriptomes")
        .arg(&tx)
        .arg("-o")
        .arg(format!("{}/as_tx", dir))
        .assert()
        .success();
    let (g_kmers, g_size) = syldb_kmers_and_sizes(&format!("{}/as_genome.syldb", dir))[0];
    let (t_kmers, t_size) = syldb_kmers_and_sizes(&format!("{}/as_tx.syldb", dir))[0];
    let expected_kmers = distinct_len / 200;
    assert!(
        t_kmers as f64 > 0.8 * expected_kmers as f64 && t_kmers < 2 * expected_kmers,
        "transcriptome kept {} k-mers, expected ~{}",
        t_kmers,
        expected_kmers
    );
    assert!(
        g_kmers * 10 < t_kmers,
        "genome {} vs tx {}",
        g_kmers,
        t_kmers
    );
    assert_eq!(g_size, 3 * distinct_len - 2 * n_genes * exon_len);
    let rel = t_size as f64 / distinct_len as f64;
    assert!((0.9..1.1).contains(&rel), "transcriptome size {}", t_size);

    // `db-convert --transcriptomes` gives a .syl3db; profile 10x reads from the genes.
    simulate_reads(
        &format!("{}/genes10x.fq", dir),
        &[(genes.as_str(), 10.)],
        91,
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg(format!("{}/genes10x.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let _ = fs::remove_file(format!("{}/genes10x.fq", dir));
    let sample = format!("{}/genes10x.fq.sylsp", dir);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--transcriptomes")
        .arg(&tx)
        .arg("-o")
        .arg(format!("{}/tx.syl3db", dir))
        .assert()
        .success();
    let db = format!("{}/tx.syl3db", dir);
    assert!(Path::new(&db).exists());
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--transcriptomes")
        .arg(&tx)
        .arg("-o")
        .arg(format!("{}/tx", dir))
        .assert()
        .success();
    let db2 = format!("{}/tx.syl2db", dir);
    // `--tl` (a list file) gives the same database as `--transcriptomes`, and the same
    // sketch.
    let list = format!("{}/tx_list.txt", dir);
    fs::write(&list, format!("{}\n", tx)).unwrap();
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--tl")
        .arg(&list)
        .arg("-o")
        .arg(format!("{}/tx_from_list", dir))
        .assert()
        .success();
    assert_eq!(
        fs::read(format!("{}/tx_from_list.syl2db", dir)).unwrap(),
        fs::read(&db2).unwrap()
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("--tl")
        .arg(&list)
        .arg("-o")
        .arg(format!("{}/as_tx_from_list", dir))
        .assert()
        .success();
    assert_eq!(
        syldb_kmers_and_sizes(&format!("{}/as_tx_from_list.syldb", dir)),
        syldb_kmers_and_sizes(&format!("{}/as_tx.syldb", dir))
    );
    for (db, mode) in [
        (&db, "em"),
        (&db, "winner-take-all"),
        (&db2, "winner-take-all"),
    ] {
        let rows = profile_tsv(db, &sample, &["--reassign", mode]);
        assert_eq!(rows.len(), 2, "{}: {:?}", mode, rows);
        let ani: f64 = rows[1][4].parse().unwrap();
        let cov: f64 = rows[1][5].parse().unwrap();
        assert!(ani > 99.5, "{}: {:?}", mode, rows);
        // 10x read coverage is ~8x k-mer coverage for 150 bp reads, k = 31.
        assert!((6.5..9.5).contains(&cov), "{}: {:?}", mode, rows);
    }

    // `db-add --transcriptomes` to a genome database.
    let base = em_db(dir, "k12", &["./test_files/e.coli-K12.fasta.gz"]);
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-add")
        .arg("-D")
        .arg(&base)
        .arg("--transcriptomes")
        .arg(&tx)
        .arg("-o")
        .arg(format!("{}/k12_tx", dir))
        .assert()
        .success();
    let rows = profile_tsv(
        &format!("{}/k12_tx.syl3db", dir),
        &sample,
        &["--reassign", "em"],
    );
    assert_eq!(rows.len(), 2, "{:?}", rows);
    assert_eq!(rows[1][1], tx);
    let cov: f64 = rows[1][5].parse().unwrap();
    assert!((6.5..9.5).contains(&cov), "{:?}", rows);
}

/// `--estimate-read-counts` counts the reads of each genome, however much of the
/// sample is missing from the database: half of these reads come from a genome that
/// is not in it.
#[serial]
#[test]
fn test_estimate_read_counts_with_unknown_reads() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";
    fs::create_dir_all(dir).unwrap();
    let known = format!("{}/known.fa.gz", dir);
    let unknown = format!("{}/unknown.fa.gz", dir);
    write_gz_fasta(&known, "known", &random_seq(500_000, 1));
    write_gz_fasta(&unknown, "unknown", &random_seq(500_000, 2));
    let reads = format!("{}/reads.fq", dir);
    simulate_reads(&reads, &[(&known, 10.), (&unknown, 10.)], 3);

    let rows = profile_tsv(&known, &reads, &["--estimate-read-counts"]);
    assert_eq!(rows.len(), 2, "{:?}", rows);
    let count: f64 = rows[1][3].parse().unwrap();
    let expected = 10. * 500_000. / 150.;
    assert!(
        (count / expected - 1.).abs() < 0.2,
        "estimated {} reads, expected {}",
        count,
        expected
    );
    fresh();
}

/// A genome loaded from two databases is reported once, exactly as if it had been
/// loaded once, not twice at half the abundance.
#[serial]
#[test]
fn test_profile_genome_loaded_twice() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";
    fs::create_dir_all(dir).unwrap();
    let genomes = [format!("{}/a.fa.gz", dir), format!("{}/b.fa.gz", dir)];
    write_gz_fasta(&genomes[0], "a", &random_seq(500_000, 1));
    write_gz_fasta(&genomes[1], "b", &random_seq(500_000, 2));
    let reads = format!("{}/reads.fq", dir);
    simulate_reads(&reads, &[(&genomes[0], 6.), (&genomes[1], 3.)], 3);
    Command::cargo_bin("weebill")
        .unwrap()
        .arg("sketch")
        .arg("-g")
        .args(&genomes)
        .arg("-o")
        .arg(format!("{}/db", dir))
        .assert()
        .success();
    let db = format!("{}/db.syldb", dir);
    let copy = format!("{}/copy.syldb", dir);
    fs::copy(&db, &copy).unwrap();

    let once = profile_tsv(&db, &reads, &[]);
    assert_eq!(once.len(), 3, "{:?}", once);
    assert_eq!(profile_tsv(&db, &reads, &[&copy]), once);
    fresh();
}

/// `inspect --genomes` lists the per-genome metadata a `.sylref` records: every
/// genome's name, its species assignment and its k-mer counts. Without the flag
/// the summary stays short (a production reference holds ~10^5 genomes).
#[serial]
#[test]
fn test_inspect_genomes_sylref() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-EC590.fasta.gz")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("ref-build")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(format!("{}/ref", dir))
        .assert()
        .success();

    // Without --genomes: the summary only, no per-genome block.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("inspect")
        .arg(format!("{}/ref.sylref", dir))
        .output()
        .expect("failed");
    assert!(out.status.success());
    let summary = str::from_utf8(&out.stdout).expect("not UTF-8");
    assert!(summary.contains("num_genomes: 2"));
    assert!(summary.contains("fingerprint:"));
    assert!(!summary.contains("genome_id:"));
    assert!(!summary.contains("e.coli-K12.fasta.gz"));

    // With --genomes: one entry per genome, named and in genome-id order.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    let out = cmd
        .arg("inspect")
        .arg("--genomes")
        .arg(format!("{}/ref.sylref", dir))
        .output()
        .expect("failed");
    assert!(out.status.success());
    let listed = str::from_utf8(&out.stdout).expect("not UTF-8");
    assert!(listed.contains("genome_id: 0"));
    assert!(listed.contains("genome_id: 1"));
    assert!(listed.contains("e.coli-EC590.fasta.gz"));
    assert!(listed.contains("e.coli-K12.fasta.gz"));
    assert!(listed.contains("is_rep: true"));
    assert!(listed.contains("distinctive_kmers:"));
    assert!(listed.contains("stage1_kmers:"));
    // ref-build without --store-genomes keeps no nucleotide sequence.
    assert!(listed.contains("stores_sequence: false"));

    // The names are ordered by genome id, which is the id a .sylspr refers to.
    let ec590 = listed.find("e.coli-EC590.fasta.gz").unwrap();
    let k12 = listed.find("e.coli-K12.fasta.gz").unwrap();
    assert!(ec590 < k12);
}

/// The same flag on a `.syl2db`, which records a different per-genome set:
/// contig name and genome size rather than the reference's species assignment.
#[serial]
#[test]
fn test_inspect_genomes_syl2db() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("test_files/e.coli-EC590.fasta.gz")
        .arg("test_files/e.coli-K12.fasta.gz")
        .arg("-o")
        .arg(format!("{}/db", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();

    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg(format!("{}/db.syldb", dir))
        .arg("-o")
        .arg(format!("{}/two", dir))
        .assert()
        .success();

    // A sharded copy and a .syl3db list the same per-genome metadata.
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("db-convert")
        .arg("--sharded")
        .arg("1G")
        .arg(format!("{}/two.syl2db", dir))
        .arg("-o")
        .arg(format!("{}/sharded", dir))
        .assert()
        .success();
    let syl3db = em_db(
        dir,
        "three",
        &[
            "test_files/e.coli-EC590.fasta.gz",
            "test_files/e.coli-K12.fasta.gz",
        ],
    );

    for db in [
        format!("{}/two.syl2db", dir),
        format!("{}/sharded", dir),
        syl3db,
    ] {
        let mut cmd = Command::cargo_bin("weebill").unwrap();
        let out = cmd
            .arg("inspect")
            .arg("--genomes")
            .arg(&db)
            .output()
            .expect("failed");
        assert!(out.status.success());
        let listed = str::from_utf8(&out.stdout).expect("not UTF-8");
        assert!(listed.contains("e.coli-EC590.fasta.gz"));
        assert!(listed.contains("e.coli-K12.fasta.gz"));
        assert!(listed.contains("first_contig_name:"));
        assert!(listed.contains("genome_size:"));
        // Reference-only fields are omitted for this format rather than reported empty.
        assert!(!listed.contains("species:"));
        assert!(!listed.contains("distinctive_kmers:"));
    }
}

/// Raw reads given to `profile`/`query` with the default `-c 200` against a c=100
/// database are sketched at the database's -c. They used to be skipped with a logged
/// error, giving a header-only profile and exit status 0. A pre-sketched sample that
/// is sparser than the database cannot be re-sketched, so it is a hard error.
#[serial]
#[test]
fn test_raw_reads_default_c_against_denser_database() {
    fresh();
    let dir = "./tests/results/test_sketch_dir";
    fs::create_dir_all(dir).unwrap();
    let genome = format!("{}/g.fa.gz", dir);
    write_gz_fasta(&genome, "g", &random_seq(500_000, 1));
    let reads = format!("{}/reads.fq", dir);
    simulate_reads(&reads, &[(&genome, 10.)], 3);
    Command::cargo_bin("weebill")
        .unwrap()
        .args(["sketch", "-c", "100", "-g", &genome, "-o"])
        .arg(format!("{}/db", dir))
        .assert()
        .success();
    let db = format!("{}/db.syldb", dir);
    Command::cargo_bin("weebill")
        .unwrap()
        .args(["db-convert", &db, "-o"])
        .arg(format!("{}/db.syl2db", dir))
        .assert()
        .success();
    let db2 = format!("{}/db.syl2db", dir);

    for (database, extra) in [(&db, vec![]), (&db2, vec!["--two-stage"])] {
        let rows = profile_tsv(database, &reads, &extra);
        assert_eq!(rows.len(), 2, "{} {:?}: {:?}", database, extra, rows);
        let ani: f64 = rows[1][4].parse().unwrap();
        assert!(ani > 99.5, "{:?}", rows);
    }

    let out = Command::cargo_bin("weebill")
        .unwrap()
        .args(["query", &db, &reads])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(str::from_utf8(&out.stdout).unwrap().lines().count(), 2);

    // A sample pre-sketched at c=200 cannot be compared against the c=100 database.
    Command::cargo_bin("weebill")
        .unwrap()
        .args(["sketch", "-c", "200", "-r", &reads, "-d", dir])
        .assert()
        .success();
    let sample = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path().to_str().unwrap().to_string())
        .find(|p| p.ends_with(".sylsp") || p.ends_with(".sylspc"))
        .expect("no sample sketch written");
    Command::cargo_bin("weebill")
        .unwrap()
        .args(["profile", &db, &sample])
        .assert()
        .failure();
    fresh();
}

/// Winner-take-all must not depend on thread timing. Near-identical genomes often
/// tie on ANI (the adjusted ANI is capped at 100), and the shared k-mers used to go
/// to whichever tied genome pass 1 happened to finish first. Here `small` is the
/// first 1 Mbp of `big`, and `twin_a`/`twin_b` are the same sequence under two
/// names; the reads cover all of `big` and the twins, so every pair ties at 100%
/// ANI. The tie goes to the genome with more k-mers found (`big`), then to the
/// first name (`twin_a`), whatever the database order or thread count.
#[serial]
#[test]
fn test_winner_take_all_ties_are_deterministic() {
    let dir = "./tests/results/wta_ties";
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    let core = random_seq(1_000_000, 81);
    let extra = random_seq(300_000, 82);
    let twin = random_seq(1_000_000, 83);
    let small = format!("{}/small.fasta.gz", dir);
    let big = format!("{}/big.fasta.gz", dir);
    let twin_a = format!("{}/twin_a.fasta.gz", dir);
    let twin_b = format!("{}/twin_b.fasta.gz", dir);
    write_gz_fasta(&small, "small", &core);
    write_gz_fasta(&big, "big", &[&core[..], &extra[..]].concat());
    write_gz_fasta(&twin_a, "twin_a", &twin);
    write_gz_fasta(&twin_b, "twin_b", &twin);
    simulate_reads(
        &format!("{}/reads.fq", dir),
        &[(big.as_str(), 10.), (twin_a.as_str(), 10.)],
        84,
    );
    let mut cmd = Command::cargo_bin("weebill").unwrap();
    cmd.arg("sketch")
        .arg("-r")
        .arg(format!("{}/reads.fq", dir))
        .arg("-d")
        .arg(dir)
        .assert()
        .success();
    let _ = fs::remove_file(format!("{}/reads.fq", dir));
    let sample = format!("{}/reads.fq.sylsp", dir);

    let mut expected: Option<Vec<Vec<String>>> = None;
    for (name, order) in [
        ("forward", [&small, &big, &twin_a, &twin_b]),
        ("reverse", [&twin_b, &twin_a, &big, &small]),
    ] {
        let genomes: Vec<&str> = order.iter().map(|s| s.as_str()).collect();
        let db = em_db(dir, name, &genomes);
        for threads in ["1", "8", "8"] {
            let rows = profile_tsv(
                &db,
                &sample,
                &["--reassign", "winner-take-all", "-t", threads],
            );
            let genomes: Vec<&str> = rows[1..].iter().map(|r| r[1].as_str()).collect();
            assert_eq!(
                genomes,
                vec![big.as_str(), twin_a.as_str()],
                "{} -t {}: {:?}",
                name,
                threads,
                rows
            );
            // Everything except the sample name column is identical between runs.
            let body: Vec<Vec<String>> = rows.iter().map(|r| r[1..].to_vec()).collect();
            match &expected {
                None => expected = Some(body),
                Some(e) => assert_eq!(e, &body, "{} -t {}", name, threads),
            }
        }
    }
}
