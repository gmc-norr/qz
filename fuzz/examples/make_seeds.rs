//! Build the committed fuzz seed corpus.
//!
//! `cargo run --manifest-path fuzz/Cargo.toml --example make_seeds --release`
//!
//! An unseeded target spends its whole budget failing the two-byte magic check, so
//! every target starts from real archives. These are built by calling the PUBLIC
//! `compress` APIs on tiny inline fixtures — no archive bytes are hand-assembled
//! here, so a seed can never drift out of sync with the current on-disk format:
//! re-run this and the seeds are whatever today's encoder writes.
//!
//! The output goes to `fuzz/seeds/<target>/`, which is committed. `fuzz/corpus/` is
//! git-ignored (cargo-fuzz's own `.gitignore`) and is populated from `seeds/` before
//! a run — see `fuzz/README.md`.

use std::io::Write;
use std::path::{Path, PathBuf};

fn main() -> anyhow::Result<()> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let seeds = root.join("seeds");
    let work = tempfile::tempdir()?;
    let w = work.path();

    // FASTQ fixtures.
    let r1 = w.join("r1.fastq");
    let r2 = w.join("r2.fastq");
    write_fastq(&r1, 400, 1)?;
    write_fastq(&r2, 400, 2)?;

    // BAM fixture: coordinate-sorted, heavily overlapping, one SNP column.
    let bam = w.join("in.bam");
    write_bam(&bam, 400)?;

    // (file name, the mode it exercises, the built archive). One expression, so a
    // failure in any encoder aborts before anything is copied into `seeds/`.
    let built: Vec<(&str, &str, PathBuf)> = vec![
        // Single-end, lossless: archive_type 0.
        (
            "qz_single_end.qz",
            "qz single-end, lossless quality (archive_type 0)",
            qz(
                w,
                "qz_single_end.qz",
                qz_lib::cli::CompressConfig {
                    input: vec![r1.clone()],
                    ..Default::default()
                },
            )?,
        ),
        // Paired, lossless: archive_type 1 — a different decode pipeline entirely.
        (
            "qz_paired.qz",
            "qz paired-end, lossless quality (archive_type 1)",
            qz(
                w,
                "qz_paired.qz",
                qz_lib::cli::CompressConfig {
                    input: vec![r1.clone(), r2.clone()],
                    ..Default::default()
                },
            )?,
        ),
        // Cluster, single-end: archive_type 3, the order-drop mode. Deliberately NOT
        // paired — a paired-cluster archive needs two exact `-o` paths and the
        // `qz_decompress` target passes one, so it would be rejected before decoding.
        (
            "qz_cluster_single.qz",
            "qz cluster single-end, order-drop (archive_type 3)",
            qz(
                w,
                "qz_cluster_single.qz",
                qz_lib::cli::CompressConfig {
                    input: vec![r1.clone()],
                    cluster: Some(qz_lib::cli::ClusterOptions::default()),
                    ..Default::default()
                },
            )?,
        ),
        // Lossy quality (8-level Illumina binning). Same container, different quality
        // codec path on decode.
        (
            "qz_lossy_quality.qz",
            "qz single-end, IlluminaBin lossy quality (archive_type 0)",
            qz(
                w,
                "qz_lossy_quality.qz",
                qz_lib::cli::CompressConfig {
                    input: vec![r1.clone()],
                    quality_mode: qz_lib::cli::QualityMode::IlluminaBin,
                    ..Default::default()
                },
            )?,
        ),
        (
            "bz_lossless.bz",
            "bz lossless BAM",
            bz(w, "bz_lossless.bz", &bam, bz_lib::AdvancedOptions::default())?,
        ),
        // `--reduce-quality`: sets FLAG_QUALITY_LOSSY, so decode takes the
        // reduced-quality reconstruction path.
        (
            "bz_reduce_quality.bz",
            "bz lossy, variant-aware quality reduction (FLAG_QUALITY_LOSSY)",
            bz(
                w,
                "bz_reduce_quality.bz",
                &bam,
                bz_lib::AdvancedOptions {
                    quality_reduction: Some(bz_lib::QualityReduction::level(
                        2,
                        bz_lib::FlattenScheme::Coarse8,
                    )),
                    ..Default::default()
                },
            )?,
        ),
    ];

    // Each entry point gets the seeds for its own format. `decompress` and `verify`
    // read the same container, so they get the same seeds.
    for (target, prefix) in [
        ("qz_decompress", "qz_"),
        ("qz_verify", "qz_"),
        ("bz_decompress", "bz_"),
        ("bz_verify", "bz_"),
    ] {
        let dir = seeds.join(target);
        std::fs::create_dir_all(&dir)?;
        for (name, _, path) in &built {
            if name.starts_with(prefix) {
                std::fs::copy(path, dir.join(name))?;
            }
        }
    }

    println!("{:<24} {:>8}  mode", "seed", "bytes");
    for (name, mode, path) in &built {
        println!(
            "{:<24} {:>8}  {}",
            name,
            std::fs::metadata(path)?.len(),
            mode
        );
    }
    println!("\nwrote {}", seeds.display());
    Ok(())
}

/// Compress a FASTQ fixture and return the archive path.
///
/// The caller supplies only what makes this seed different (inputs, cluster mode,
/// quality mode); everything else is pinned here so the seeds are reproducible.
fn qz(work: &Path, name: &str, mut config: qz_lib::cli::CompressConfig) -> anyhow::Result<PathBuf> {
    let output = work.join(name);
    config.output = output.clone();
    config.working_dir = work.to_path_buf();
    config.threads = 1;
    config.force = true;
    // Small chunks so a few-hundred-read fixture still produces a MULTI-chunk
    // archive: the chunk directory and the per-chunk framing are decode surface a
    // single-chunk seed would never exercise.
    config.advanced.chunk_records = 100;
    qz_lib::compression::compress(&config)?;
    Ok(output)
}

/// Compress a BAM fixture and return the archive path.
fn bz(
    work: &Path,
    name: &str,
    input: &Path,
    mut advanced: bz_lib::AdvancedOptions,
) -> anyhow::Result<PathBuf> {
    let output = work.join(name);
    // Same reasoning as `qz`: several chunks out of a few hundred records.
    advanced.chunk_size = 100;
    advanced.fqz_block_size = 100;
    bz_lib::compress(&bz_lib::CompressConfig {
        input: input.to_path_buf(),
        output: output.clone(),
        working_dir: work.to_path_buf(),
        advanced,
    })?;
    Ok(output)
}

/// A deterministic FASTQ: fixed-length reads, varied bases, varied quality.
fn write_fastq(path: &Path, records: usize, mate: u8) -> std::io::Result<()> {
    const LEN: usize = 60;
    let bases = b"ACGT";
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    for i in 0..records {
        writeln!(f, "@SEED:1:FC:1:1:{i}:{i} {mate}:N:0:ACGTAC")?;
        let seq: Vec<u8> = (0..LEN)
            .map(|j| bases[(i * 7 + j * 3 + mate as usize) % 4])
            .collect();
        f.write_all(&seq)?;
        writeln!(f)?;
        writeln!(f, "+")?;
        let qual: Vec<u8> = (0..LEN).map(|j| b'!' + ((i + j * 5) % 40) as u8).collect();
        f.write_all(&qual)?;
        writeln!(f)?;
    }
    f.flush()
}

/// A minimal coordinate-sorted BAM whose reads overlap on one reference, so bz's
/// consensus/variant machinery (which the lossy seed needs) has something to chew on.
///
/// Written field by field rather than through `noodles::bam`'s record builder because
/// the shape is fixed and this keeps the fixture readable; `noodles::bgzf` still does
/// the container.
fn write_bam(path: &Path, records: usize) -> std::io::Result<()> {
    let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(path)?);

    w.write_all(b"BAM\x01")?;
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    w.write_all(&(header.len() as i32).to_le_bytes())?;
    w.write_all(header)?;
    w.write_all(&1i32.to_le_bytes())?;
    let ref_name = b"chr1\0";
    w.write_all(&(ref_name.len() as i32).to_le_bytes())?;
    w.write_all(ref_name)?;
    w.write_all(&248956422i32.to_le_bytes())?;

    // A repeating 20-base "reference": ACGT x 5. BAM nibbles A=1 C=2 G=4 T=8.
    let reference = [1u8, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8];
    for i in 0..records {
        let read_name = format!("r{i:06}\0");
        let l_read_name = read_name.len() as u8;
        let l_seq: i32 = 20;
        let n_cigar_op: u16 = 1;
        let cigar_op: u32 = 20 << 4; // 20M
        let pos = (i as i32) * 5; // heavy overlap -> real per-column depth

        let nibbles: Vec<u8> = (0..20usize)
            .map(|j| {
                let b = reference[j];
                // A SNP at column 10 in every third read: enough alt support for the
                // variant-aware quality reduction to have both classes to decide over.
                if j == 10 && i % 3 == 0 {
                    if b == 1 { 2 } else { 1 }
                } else {
                    b
                }
            })
            .collect();
        let seq: Vec<u8> = nibbles.chunks(2).map(|c| (c[0] << 4) | c[1]).collect();
        let qual: Vec<u8> = (0..20).map(|j| (10 + (i + j) % 30) as u8).collect();

        let block_size: i32 =
            32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq.len() as i32 + l_seq;
        w.write_all(&block_size.to_le_bytes())?;
        w.write_all(&0i32.to_le_bytes())?; // ref_id
        w.write_all(&pos.to_le_bytes())?;
        w.write_all(&[l_read_name])?;
        w.write_all(&[60u8])?; // mapq
        w.write_all(&0u16.to_le_bytes())?; // bin
        w.write_all(&n_cigar_op.to_le_bytes())?;
        w.write_all(&0u16.to_le_bytes())?; // flag
        w.write_all(&l_seq.to_le_bytes())?;
        w.write_all(&(-1i32).to_le_bytes())?; // next_ref_id
        w.write_all(&(-1i32).to_le_bytes())?; // next_pos
        w.write_all(&0i32.to_le_bytes())?; // tlen
        w.write_all(read_name.as_bytes())?;
        w.write_all(&cigar_op.to_le_bytes())?;
        w.write_all(&seq)?;
        w.write_all(&qual)?;
    }
    w.finish()?;
    Ok(())
}
