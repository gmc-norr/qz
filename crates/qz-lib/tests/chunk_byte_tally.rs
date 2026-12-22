//! The deep-verify writer must be able to say how many bytes each CHUNK emitted, not
//! just how many the archive emitted in total. Everything downstream rests on that
//! attribution being exact.
//!
//! `chunk_records = 10_000` over 30_000 reads is not an arbitrary fixture.
//! `FORMAT_BATCH_SIZE` is 25_000, so the boundaries at 10_000 / 20_000 / 30_000 all
//! fall MID-BATCH: an uncapped first batch of 25_000 records would straddle chunks 0,
//! 1 and 2 at once. A chunk size that happened to divide 25_000 evenly would land on
//! batch ends anyway and the test would pass with the cap deleted.

use qz_lib::cli::CompressConfig;

fn synth_fastq(path: &std::path::Path, n: usize) {
    use std::io::Write;
    let mut w = std::io::BufWriter::new(std::fs::File::create(path).unwrap());
    for i in 0..n {
        writeln!(w, "@r{i}\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII").unwrap();
    }
}

fn compress(fq: &std::path::Path, arc: &std::path::Path, chunk_records: usize) {
    let mut cfg = CompressConfig {
        input: vec![fq.to_path_buf()],
        output: arc.to_path_buf(),
        ..CompressConfig::default()
    };
    cfg.advanced.chunk_records = chunk_records;
    qz_lib::compression::compress(&cfg).unwrap();
}

#[test]
fn the_tally_attributes_every_byte_to_the_chunk_that_emitted_it() {
    let tmp = tempfile::tempdir().unwrap();
    let fq = tmp.path().join("in.fastq");
    synth_fastq(&fq, 30_000);
    let arc = tmp.path().join("a.qz");
    compress(&fq, &arc, 10_000);

    let layout = qz_lib::compression::read_chunk_layout(&arc).unwrap();
    assert_eq!(layout.num_chunks, 3, "fixture must produce three chunks");
    assert_eq!(layout.per_chunk_reads, vec![10_000, 10_000, 10_000]);

    let tally = qz_lib::compression::tally_for_test(&arc).unwrap();

    // The archive's own table is the independent oracle: it was built at encode time
    // by a completely different code path (per-record `fastq_output_len` accumulation),
    // so agreement is real evidence rather than a tautology.
    assert_eq!(
        tally, layout.per_chunk_decoded_bytes,
        "the writer's per-chunk byte counts must equal the archive's own size table"
    );

    // And the total must still be the file length, so a tally that redistributed
    // bytes between chunks while keeping the sum cannot pass.
    let total: u64 = tally.iter().sum();
    assert_eq!(total, std::fs::metadata(&fq).unwrap().len());

    // A correct tally beside a broken comparison would still pass everything above:
    // `tally_for_test` is a different entry point from the one `verify` uses to
    // compare. So assert the real thing SUCCEEDS on this same correct, non-aligned,
    // multi-chunk archive. Every other multi-chunk archive in the suite is
    // deliberately corrupt, so without this line nothing exercises the comparison's
    // success path — and a row check that rejects correct archives is worse than the
    // bug it was written to catch.
    qz_lib::compression::verify(&qz_lib::cli::VerifyConfig {
        input: arc.clone(),
        working_dir: tmp.path().to_path_buf(),
        num_threads: 4,
        fast: false,
    })
    .expect("deep verify must SUCCEED on a correct multi-chunk archive");
}

#[test]
fn threading_the_tally_does_not_change_decompress_output() {
    let tmp = tempfile::tempdir().unwrap();
    let fq = tmp.path().join("in.fastq");
    synth_fastq(&fq, 30_000);
    let arc = tmp.path().join("a.qz");
    compress(&fq, &arc, 10_000);

    // Decompress passes `None` for the tally, so this only proves decompress still
    // works — it routes through `run_single_writer`, which never sets `tally`, so
    // the batch cap can never fire here. It was never in doubt.
    // `DecompressConfig` derives only `Clone` — there is no `Default`, so every field
    // is spelled out. Do not reach for `..Default::default()`; it will not compile.
    let out = tmp.path().join("rt.fastq");
    qz_lib::compression::decompress(&qz_lib::cli::DecompressConfig {
        input: arc.clone(),
        output: vec![out.clone()],
        working_dir: tmp.path().to_path_buf(),
        num_threads: 4,
        gzipped: false,
        gzip_level: 6,
        force: true,
    })
    .unwrap();
    let decompressed = std::fs::read(&out).unwrap();
    assert_eq!(decompressed, std::fs::read(&fq).unwrap());

    // Close the loop that decompress above cannot: deep `verify` is the ONLY caller
    // that passes `Some` for the tally, so it is the only path where the batch cap
    // ever fires. Its CRC32 is compared against nothing downstream — the CLI just
    // prints it — so the capped reconstruction is otherwise unchecked anywhere in
    // the suite. A cap that changed batch CONTENT while preserving every length
    // would pass every count-based assertion above and still land here. Compute the
    // decompressed file's CRC32 with `flate2::Crc` — the same primitive
    // `HashWriter` uses internally — so the two figures are genuinely comparable.
    let mut crc = flate2::Crc::new();
    crc.update(&decompressed);
    let verified = qz_lib::compression::verify(&qz_lib::cli::VerifyConfig {
        input: arc,
        working_dir: tmp.path().to_path_buf(),
        num_threads: 4,
        fast: false,
    })
    .unwrap();
    assert_eq!(
        verified.crc32,
        crc.sum(),
        "deep verify's CAPPED reconstruction must CRC to the same value as the \
         UNCAPPED decompress output above"
    );
    assert_eq!(
        verified.total_bytes,
        decompressed.len() as u64,
        "deep verify's CAPPED reconstruction must total the same byte count as the \
         UNCAPPED decompress output above"
    );
}
