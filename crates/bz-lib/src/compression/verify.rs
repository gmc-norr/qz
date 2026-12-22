use crate::cli::{VerifyConfig, VerifyResult};
use crate::compression::archive::ChunkHeader;
use crate::compression::decompress::read_chunk_streams;
use anyhow::{Context, Result};
use flate2::Crc;
use std::io::BufReader;
use std::time::Instant;
use tracing::info;

/// One chunk's contribution to the verify fold, produced off the critical path.
struct VerifiedChunk {
    /// CRC32 over this chunk's own bytes (decompressed streams in order, then the
    /// fqz blob). Computed ON THE WORKER: `crc32_combine` lets the drain splice
    /// per-chunk CRCs into the whole-archive CRC afterwards, so the fold no longer
    /// has to run a serial CRC over every decompressed byte.
    crc: u32,
    /// Bytes covered by `crc` -- `crc32_combine` needs the tail's LENGTH.
    bytes: u64,
    num_records: usize,
}

/// Verify one chunk by ACTUALLY DECODING IT. Runs on a worker thread; does NOT touch
/// the running CRC, which must stay in archive order (see the drain).
///
/// This calls the same `decode_chunk_to_bytes` that `bz decompress` calls, and throws the
/// bytes away. That is the whole point. verify used to walk the streams with its own copy
/// of the record loop -- framing stream 13 by the stored varint where decode derives
/// `l_seq`, skipping streams 8 and 15-24 entirely, never touching md_exceptions, bitmaps
/// or index cursors, and never checking the chunk's `content_crc32`. Five separate inputs
/// were found that compressed with exit 0, PASSED that walk, and could not be decoded.
/// A checker that reimplements the thing it checks only tests itself.
///
/// `decode_chunk_to_bytes` recomputes `content_crc32` over the reconstructed records, so
/// a clean return here means the chunk genuinely round-trips.
fn verify_one_chunk_deep(
    compressed_streams: Vec<Vec<u8>>,
    chunk_flags: u8,
    num_records: usize,
    content_crc32: u32,
    n_ref: i32,
    raw_stream_sizes: [u64; crate::compression::streams::NUM_STREAMS],
) -> Result<VerifiedChunk> {
    let bam_bytes = crate::compression::decompress::decode_chunk_to_bytes(
        &compressed_streams,
        chunk_flags,
        num_records,
        content_crc32,
        n_ref,
        &raw_stream_sizes,
    )?;
    // CRC over the RECONSTRUCTED BAM bytes -- a fidelity fingerprint, not a fingerprint
    // of the intermediate streams. Two archives of the same BAM now agree here even if
    // their stream layouts differ.
    let mut crc = Crc::new();
    crc.update(&bam_bytes);
    Ok(VerifiedChunk {
        crc: crc.sum(),
        bytes: bam_bytes.len() as u64,
        num_records,
    })
}

/// Verify one chunk WITHOUT decoding: recompute the chunk header's CRC32 over the
/// compressed payloads. O(I/O), no BSC, no reconstruction.
///
/// This catches bit-rot on disk, which is the honest limit of a check this cheap. It
/// deliberately does NOT re-derive anything from the streams: the previous "fast" verify
/// tried to, and its private record walk drifted from decode until it passed archives
/// decode refused. Cheap and clearly-scoped beats fast and quietly wrong.
fn verify_one_chunk_fast(
    compressed_streams: &[Vec<u8>],
    expected_crc32: u32,
    num_records: usize,
    chunk_idx: u32,
) -> Result<VerifiedChunk> {
    let mut crc = Crc::new();
    let mut bytes = 0u64;
    for stream in compressed_streams {
        crc.update(stream);
        bytes += stream.len() as u64;
    }
    let got = crc.sum();
    if got != expected_crc32 {
        anyhow::bail!(
            "chunk {chunk_idx}: compressed payload CRC32 {got:08x} != {expected_crc32:08x} \
             recorded in the chunk header — the archive is corrupt on disk"
        );
    }
    Ok(VerifiedChunk { crc: got, bytes, num_records })
}

/// Verify a BZ archive.
///
/// **Deep (default)**: decodes every chunk with the SAME code path `bz decompress` uses
/// and discards the bytes, so a clean result means the archive genuinely round-trips.
/// Each chunk's `content_crc32` -- computed at compress time over the ORIGINAL records --
/// is recomputed over the reconstructed ones and compared. The reported CRC32 is over the
/// reconstructed BAM bytes.
///
/// **Fast** (`config.fast`): recomputes each chunk header's CRC32 over the compressed
/// payloads. O(I/O) instead of O(BWT); catches on-disk bit-rot and nothing more.
///
/// verify used to sit between these: it decompressed the streams and walked them with its
/// own copy of the record loop. That copy drifted from decode, and five inputs were found
/// that compressed with exit 0, passed verify, and would not decompress. There is now no
/// second implementation of record decoding to drift.
pub fn verify(config: &VerifyConfig) -> Result<VerifyResult> {
    // 0 = resolve the window from the archive's size and the box's RAM/cores.
    verify_with_window(config, 0)
}

/// [`verify`] with an explicit pipeline window; `0` resolves it automatically.
///
/// The window only caps concurrency and can never change the result — the tests
/// assert exactly that, since an out-of-order fold would be silently wrong rather
/// than an error.
fn verify_with_window(config: &VerifyConfig, window: usize) -> Result<VerifyResult> {
    let start_time = Instant::now();
    let fast = config.fast;

    let file = std::fs::File::open(&config.input)?;
    let mut reader = BufReader::with_capacity(4 * 1024 * 1024, file);

    // The SAME header parse decode uses -- it also yields `n_ref`, which the deep path
    // needs to bounds-check reconstructed ref ids. Reusing it removes verify's second
    // copy of the header handling along with its second copy of the record walk.
    let (header, header_raw, _ref_dict, n_ref) =
        crate::compression::decompress::read_header_block(&mut reader)?;
    // Reuse the decompress window policy: verify holds strictly LESS per in-flight
    // chunk than decompress does (no reconstructed BAM records, no fqz decode), so
    // this guarantees verify never costs more memory than a decompress of the same
    // archive — it stays the cheaper check.
    let window = if window == 0 {
        crate::compression::decompress::resolve_decompress_window(
            header.num_records,
            header.num_chunks,
        )
    } else {
        window.max(1)
    };
    info!(
        "Verifying archive: {} records in {} chunks (window {window})",
        header.num_records, header.num_chunks,
    );

    // The whole-archive CRC is built by SPLICING per-chunk CRCs with `crc32_combine`,
    // so it starts as the SAM header's CRC and each chunk is appended by length.
    let mut running_crc = {
        let mut c = Crc::new();
        c.update(&header_raw);
        c.sum()
    };
    let mut total_bytes: u64 = header_raw.len() as u64;
    let mut total_verified: u64 = 0;

    // Chunks are decompressed and structurally validated on worker threads (up to
    // `window` concurrent) and drained in ARCHIVE ORDER. The order matters: the CRC32
    // is a running fold over the decompressed streams, so folding in completion order
    // would still report "OK" while producing a different CRC than every archive
    // verified before. Only the expensive part (decompress + validate) is parallel;
    // the fold itself stays serial and is cheap (a few seconds over gigabytes).
    type VerifyHandle = std::thread::JoinHandle<Result<VerifiedChunk>>;
    let mut pending: std::collections::VecDeque<VerifyHandle> =
        std::collections::VecDeque::new();
    let mut dispatch_idx: u32 = 0;

    let mut read_and_dispatch = |reader: &mut BufReader<std::fs::File>,
                                 pending: &mut std::collections::VecDeque<VerifyHandle>|
     -> Result<bool> {
        if dispatch_idx >= header.num_chunks {
            return Ok(false);
        }
        let ch = ChunkHeader::read_from(reader)?;
        let compressed_streams = read_chunk_streams(reader, &ch)?;
        let num_records = ch.num_records as usize;
        let idx = dispatch_idx;
        let raw_sizes = ch.raw_stream_sizes;
        let flags = ch.chunk_flags;
        let content_crc = ch.content_crc32;
        let payload_crc = ch.crc32;
        dispatch_idx += 1;
        pending.push_back(std::thread::spawn(move || {
            if fast {
                verify_one_chunk_fast(&compressed_streams, payload_crc, num_records, idx)
            } else {
                verify_one_chunk_deep(
                    compressed_streams,
                    flags,
                    num_records,
                    content_crc,
                    n_ref,
                    raw_sizes,
                )
                .with_context(|| format!("chunk {idx}"))
            }
        }));
        Ok(true)
    };

    let drained: Result<()> = (|| {
        for _ in 0..window {
            if !read_and_dispatch(&mut reader, &mut pending)? {
                break;
            }
        }
        let mut done = 0u32;
        while let Some(handle) = pending.pop_front() {
            let chunk = handle
                .join()
                .unwrap_or_else(|_| Err(anyhow::anyhow!("chunk verify thread panicked")))?;
            done += 1;
            info!(
                "Verifying chunk {}/{}: {} records",
                done, header.num_chunks, chunk.num_records
            );
            // Splice this chunk's CRC onto the running one. Identical to having
            // CRC'd every byte serially in archive order, but the per-byte work
            // already happened in parallel on the worker.
            running_crc = qz_lib::compression::crc_combine::crc32_combine(
                running_crc,
                chunk.crc,
                chunk.bytes,
            );
            total_bytes += chunk.bytes;
            total_verified += chunk.num_records as u64;
            read_and_dispatch(&mut reader, &mut pending)?;
        }
        Ok(())
    })();

    // Always join in-flight threads before propagating an error, so a failure never
    // leaves detached verify threads running.
    for h in pending.drain(..) {
        let _ = h.join();
    }
    drained?;

    // The per-chunk record counts must add up to the header's declared total.
    if total_verified != header.num_records {
        anyhow::bail!(
            "record count mismatch: archive header declares {} records but chunks total {} — archive is corrupted",
            header.num_records,
            total_verified
        );
    }

    let elapsed = start_time.elapsed().as_secs_f64();
    info!(
        "Verified {} records ({} bytes) in {:.2}s — CRC32: {:08x}",
        total_verified,
        total_bytes,
        elapsed,
        running_crc
    );

    Ok(VerifyResult {
        num_records: total_verified,
        num_chunks: header.num_chunks,
        crc32: running_crc,
        total_bytes,
        elapsed_secs: elapsed,
    })
}

#[cfg(test)]
mod verify_pipeline_tests {
    use super::*;


    /// Minimal valid BAM with `n` synthetic mapped records (1 reference, 10bp).
    fn write_test_bam(path: &std::path::Path, n: usize) {
        use std::io::Write;
        let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
        w.write_all(b"BAM\x01").unwrap();
        let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
        w.write_all(&(header.len() as i32).to_le_bytes()).unwrap();
        w.write_all(header).unwrap();
        w.write_all(&1i32.to_le_bytes()).unwrap();
        let ref_name = b"chr1\0";
        w.write_all(&(ref_name.len() as i32).to_le_bytes()).unwrap();
        w.write_all(ref_name).unwrap();
        w.write_all(&248956422i32.to_le_bytes()).unwrap();
        for i in 0..n {
            let read_name = format!("read{i:06}\0");
            let l_read_name = read_name.len() as u8;
            let n_cigar_op: u16 = 1;
            let l_seq: i32 = 10;
            let cigar_op: u32 = 10 << 4;
            let seq_bytes: [u8; 5] = [0x12, 0x48, 0x12, 0x48, 0x12];
            let qual_bytes = [30u8; 10];
            let block_size: i32 =
                32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;
            w.write_all(&block_size.to_le_bytes()).unwrap();
            w.write_all(&0i32.to_le_bytes()).unwrap();
            w.write_all(&(i as i32 * 100).to_le_bytes()).unwrap();
            w.write_all(&[l_read_name]).unwrap();
            w.write_all(&[60u8]).unwrap();
            w.write_all(&0u16.to_le_bytes()).unwrap();
            w.write_all(&n_cigar_op.to_le_bytes()).unwrap();
            w.write_all(&0u16.to_le_bytes()).unwrap();
            w.write_all(&l_seq.to_le_bytes()).unwrap();
            w.write_all(&(-1i32).to_le_bytes()).unwrap();
            w.write_all(&(-1i32).to_le_bytes()).unwrap();
            w.write_all(&0i32.to_le_bytes()).unwrap();
            w.write_all(read_name.as_bytes()).unwrap();
            w.write_all(&cigar_op.to_le_bytes()).unwrap();
            w.write_all(&seq_bytes).unwrap();
            w.write_all(&qual_bytes).unwrap();
        }
        w.finish().unwrap();
    }

    /// The running CRC32 is folded over the decompressed streams in ARCHIVE
    /// ORDER, so pipelining chunks across threads must not change it. This is the
    /// property the whole pipeline rests on: a drain that folded results in
    /// completion order instead of chunk order would still "verify OK" while
    /// reporting a different CRC than every previously written archive.
    ///
    /// Window 1 is the old serial behaviour, so it is the oracle.
    #[test]
    fn verify_crc_is_independent_of_the_pipeline_window() {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path();
        let bam = p.join("in.bam");
        // Must be MULTI-chunk or the ordering property is untestable. `apply_level`
        // pins chunk_size at every level ("no level defers to the config"), so a
        // small chunk_size cannot be requested -- level 1 is the smallest at 500K
        // records/chunk. Hence a fixture just over 2x that.
        write_test_bam(&bam, 1_000_001);

        let archive = p.join("a.bz");
        crate::compress(&crate::CompressConfig {
            input: bam,
            output: archive.clone(),
            working_dir: p.to_path_buf(),
            advanced: crate::AdvancedOptions {
                level: 1,
                ..Default::default()
            },
        })
        .unwrap();

        let cfg = VerifyConfig {
            input: archive,
            fast: false,
        };

        let serial = verify_with_window(&cfg, 1).unwrap();
        assert!(
            serial.num_chunks > 1,
            "fixture must be multi-chunk or the ordering property is untestable (got {})",
            serial.num_chunks
        );

        for window in [2usize, 3] {
            let piped = verify_with_window(&cfg, window).unwrap();
            assert_eq!(
                piped.crc32, serial.crc32,
                "window {window} changed the CRC32 -- chunks were folded out of order"
            );
            assert_eq!(piped.total_bytes, serial.total_bytes, "window {window} byte total");
            assert_eq!(piped.num_records, serial.num_records, "window {window} record count");
            assert_eq!(piped.num_chunks, serial.num_chunks, "window {window} chunk count");
        }
    }

    /// Build a small archive and hand back its bytes plus the byte offset of chunk 0's
    /// header, so a test can corrupt a stream and re-stamp the header CRC over it.
    fn archive_with_chunk0_offset(p: &std::path::Path) -> (std::path::PathBuf, Vec<u8>, usize) {
        let bam = p.join("small.bam");
        write_test_bam(&bam, 2_000);
        let archive = p.join("small.bz");
        crate::compress(&crate::CompressConfig {
            input: bam,
            output: archive.clone(),
            working_dir: p.to_path_buf(),
            advanced: crate::AdvancedOptions { level: 1, ..Default::default() },
        })
        .unwrap();
        let bytes = std::fs::read(&archive).unwrap();
        let mut cur = std::io::Cursor::new(bytes.clone());
        crate::compression::decompress::read_header_block(&mut cur).unwrap();
        (archive, bytes, cur.position() as usize)
    }

    /// THE point of a decode oracle. Corrupt a compressed stream and then re-stamp the
    /// chunk header's payload CRC32 over the corrupted bytes: the cheap check now agrees
    /// with what is on disk, so `--fast` reports OK. Deep verify must still refuse,
    /// because it actually decodes the chunk and recomputes `content_crc32` over the
    /// reconstructed records.
    ///
    /// This is exactly the class the old verify could not see: it walked the streams with
    /// its own record loop and never reconstructed anything, so five separate inputs
    /// compressed with exit 0, passed verify, and would not decompress.
    #[test]
    fn deep_verify_rejects_corruption_that_fast_verify_accepts() {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path();
        let (_a, bytes, chunk0) = archive_with_chunk0_offset(p);

        let mut cur = std::io::Cursor::new(bytes.clone());
        cur.set_position(chunk0 as u64);
        let ch = crate::compression::archive::ChunkHeader::read_from(&mut cur).unwrap();
        let payload_start = cur.position() as usize;
        let payload_len: usize = ch.stream_sizes.iter().map(|&x| x as usize).sum();

        // Flip a byte inside the first non-empty stream payload.
        let mut corrupt = bytes.clone();
        let mut off = payload_start;
        for &sz in &ch.stream_sizes {
            if sz > 0 {
                break;
            }
            off += sz as usize;
        }
        assert!(off < payload_start + payload_len, "archive must have a non-empty stream");
        corrupt[off] ^= 0xFF;

        // Re-stamp the chunk header's payload CRC so the cheap check is satisfied.
        let mut c = Crc::new();
        c.update(&corrupt[payload_start..payload_start + payload_len]);
        let patched = c.sum();
        corrupt[chunk0 + 5..chunk0 + 9].copy_from_slice(&patched.to_le_bytes());

        let bad = p.join("corrupt.bz");
        std::fs::write(&bad, &corrupt).unwrap();

        let fast = crate::verify(&VerifyConfig { input: bad.clone(), fast: true });
        assert!(
            fast.is_ok(),
            "the fixture is only meaningful if --fast is FOOLED by the re-stamped CRC; \
             it failed instead: {:?}",
            fast.err()
        );

        let deep = crate::verify(&VerifyConfig { input: bad, fast: false });
        assert!(
            deep.is_err(),
            "deep verify must refuse a chunk that does not decode -- that is the whole \
             reason it decodes instead of walking the streams"
        );
    }

    /// The cheap check still has to earn its place: plain on-disk bit-rot, with no
    /// re-stamped CRC, must fail `--fast` too.
    #[test]
    fn fast_verify_catches_plain_bitrot() {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path();
        let (_a, bytes, chunk0) = archive_with_chunk0_offset(p);

        let mut cur = std::io::Cursor::new(bytes.clone());
        cur.set_position(chunk0 as u64);
        let _ = crate::compression::archive::ChunkHeader::read_from(&mut cur).unwrap();
        let payload_start = cur.position() as usize;

        let mut corrupt = bytes.clone();
        corrupt[payload_start] ^= 0xFF;
        let bad = p.join("bitrot.bz");
        std::fs::write(&bad, &corrupt).unwrap();

        assert!(
            crate::verify(&VerifyConfig { input: bad, fast: true }).is_err(),
            "--fast must still catch an unpatched byte flip"
        );
    }

    /// A healthy archive passes both modes, and they report DIFFERENT fingerprints:
    /// deep CRCs the reconstructed BAM bytes, fast CRCs the compressed payloads. Without
    /// this, a deep mode that silently fell back to the cheap path would look correct.
    #[test]
    fn both_modes_pass_a_healthy_archive_and_report_different_fingerprints() {
        let temp = tempfile::TempDir::new().unwrap();
        let p = temp.path();
        let (archive, _b, _c) = archive_with_chunk0_offset(p);

        let deep = crate::verify(&VerifyConfig { input: archive.clone(), fast: false }).unwrap();
        let fast = crate::verify(&VerifyConfig { input: archive, fast: true }).unwrap();
        assert_eq!(deep.num_records, fast.num_records);
        assert_ne!(
            deep.crc32, fast.crc32,
            "deep must fingerprint the reconstructed BAM, not the compressed payloads"
        );
    }
}
