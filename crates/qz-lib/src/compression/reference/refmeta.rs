//! Full-contig ReferenceMeta (spec §4.3.5). Stores the complete contig list in
//! ref_id order (incl. uncovered) so `ref_id < num_refs` and `ref_pos+read_len`
//! bounds are exact. Digest is informational (reference-free decode).

use crate::compression::dna_utils::{read_varint, write_varint};
use anyhow::Result;
use rayon::prelude::*;
use strobealign::io::fasta::RefSequence;

const META_VERSION: u8 = 1;
/// ReferenceMeta block-stream version that marks the per-(chunk,mate) FallbackPool
/// archive layout. Bumped from the legacy global-pool layout (version 1) so a
/// decoder can reject old archives that would silently mis-decode their pool.
pub const REFMETA_VERSION_PERCHUNK_POOL: u8 = 2;
const MAX_NUM_REFS: u64 = 1 << 24;
const MAX_NAME_LEN: u64 = 1024;

/// Reject a refmeta record count above the structural cap (`MAX_NUM_REFS`).
/// Split out of `read_refmeta_blockstream` so the boundary stays unit-testable
/// without materialising 2^24 records.
fn ensure_num_refs_within_cap(n: usize) -> Result<()> {
    if n as u64 > MAX_NUM_REFS {
        anyhow::bail!("refmeta blockstream: num_refs {n} > cap {MAX_NUM_REFS}");
    }
    Ok(())
}

/// Reject a contig name longer than the structural cap (`MAX_NAME_LEN`).
/// Enforced on BOTH sides: the reader refuses such a record, so the writer must
/// refuse to emit one rather than produce an archive it cannot read back.
fn ensure_name_len_within_cap(name: &str) -> Result<()> {
    if name.len() as u64 > MAX_NAME_LEN {
        anyhow::bail!(
            "refmeta blockstream: contig name_len {} > cap {MAX_NAME_LEN} (contig {:.64}…)",
            name.len(),
            name
        );
    }
    Ok(())
}

fn fnv1a64(seed: u64, bytes: &[u8]) -> u64 {
    let mut h = seed;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(1099511628211);
    }
    h
}

const FNV_OFFSET_BASIS: u64 = 1469598103934665603;

/// Bytes per parallel digest chunk.
///
/// The digest folds PER-CHUNK hashes in a fixed order, so its value is
/// independent of thread scheduling but DOES depend on this constant: changing
/// it changes every digest, exactly as changing the hash function would.
const DIGEST_CHUNK_BYTES: usize = 4 * 1024 * 1024;

/// FNV-1a over the whole reference, parallelised by chunking.
///
/// A single `fnv1a64` pass is a byte-at-a-time, serially-dependent multiply
/// chain: measured at **0.97 GB/s** regardless of how many cores are idle, so a
/// 3.1 Gbase reference costs ~3.1 s. That was ~96% of the refmeta stage and the
/// single largest cost in `stream_globals` at WGS scale — and it is paid by
/// every NUMA shard AND again by the merge.
///
/// So hash fixed-size chunks in parallel and fold the per-chunk hashes
/// sequentially in reference order. The fold order is fixed by the plan, not by
/// completion order, so the result is deterministic; `digest_with_chunk` is
/// exposed to tests so the parallel result can be checked against an explicit
/// serial fold at a small chunk size.
///
/// Each contig's length is folded in before its chunks, which is what keeps the
/// digest boundary-safe (`[("a","AC"),("b","GT")]` must differ from
/// `[("a","ACGT")]`).
pub fn reference_digest(refs: &[RefSequence]) -> u64 {
    digest_with_chunk(refs, DIGEST_CHUNK_BYTES)
}

fn digest_with_chunk(refs: &[RefSequence], chunk: usize) -> u64 {
    debug_assert!(chunk > 0);
    // (ref index, start, end) in reference order.
    let mut plan: Vec<(usize, usize, usize)> = Vec::new();
    for (i, r) in refs.iter().enumerate() {
        let n = r.sequence.len();
        let mut start = 0usize;
        while start < n {
            let end = (start + chunk).min(n);
            plan.push((i, start, end));
            start = end;
        }
    }

    let parts: Vec<u64> = plan
        .par_iter()
        .map(|&(i, start, end)| fnv1a64(FNV_OFFSET_BASIS, &refs[i].sequence[start..end]))
        .collect();

    let mut h = FNV_OFFSET_BASIS;
    let mut k = 0usize;
    for r in refs {
        h = fnv1a64(h, &(r.sequence.len() as u64).to_le_bytes());
        for _ in 0..r.sequence.len().div_ceil(chunk) {
            h = fnv1a64(h, &parts[k].to_le_bytes());
            k += 1;
        }
    }
    debug_assert_eq!(k, parts.len());
    h
}

pub struct ReferenceMeta {
    pub num_refs: u64,
    lens: Vec<u64>,
}

impl ReferenceMeta {
    pub fn contig_len(&self, ref_id: u32) -> u64 {
        self.lens[ref_id as usize]
    }
}

/// Write a `ReferenceMeta` as a record-boundary block-stream.
///
/// Wire layout: `[meta_version: 1B = 2][digest: 8B LE]` prefix followed by a
/// record-block-stream whose records are per-contig `[name_len:varint][name][contig_len:varint]`.
/// `num_refs` is the total record count (not stored separately).
/// Bounds (the SAME the reader enforces, so every archive this writes is readable):
/// total records ≤ `2^24`, per-contig `name_len` ≤ 1024. Returns num_refs (= refs.len()).
///
/// The version byte is [`REFMETA_VERSION_PERCHUNK_POOL`] (2): it doubles as the
/// archive format-revision discriminator for the per-(chunk,mate) FallbackPool
/// layout, so `read_refmeta_blockstream` can reject the legacy global-pool
/// version (1) rather than mis-decode it.
pub fn write_refmeta_blockstream(
    out: &mut Vec<u8>,
    refs: &[RefSequence],
    target_bytes: usize,
) -> Result<u64> {
    // Prefix: meta_version (1 byte) + digest (8 bytes LE).
    out.push(REFMETA_VERSION_PERCHUNK_POOL);
    out.extend_from_slice(&reference_digest(refs).to_le_bytes());

    // Build per-contig records. The writer enforces the SAME caps the reader does:
    // a reference whose contig name is longer than `MAX_NAME_LEN` would otherwise
    // compress happily into an archive `read_refmeta_blockstream` refuses, and the
    // user would only find out at decompress time, once the FASTQ is gone.
    ensure_num_refs_within_cap(refs.len())?;
    let records: Vec<Vec<u8>> = refs
        .iter()
        .map(|r| {
            ensure_name_len_within_cap(&r.name)?;
            let mut rec = Vec::new();
            write_varint(&mut rec, r.name.len() as u64);
            rec.extend_from_slice(r.name.as_bytes());
            write_varint(&mut rec, r.sequence.len() as u64);
            Ok(rec)
        })
        .collect::<Result<_>>()?;

    let n = super::backing::write_record_block_stream(
        out,
        records.iter().map(|v| v.as_slice()),
        target_bytes,
    )?;
    Ok(n)
}

/// Read a `ReferenceMeta` block-stream written by `write_refmeta_blockstream`.
///
/// Reads `meta_version` + 8-byte digest prefix, then `read_record_block_stream`
/// on the remainder. The version byte doubles as the archive format-revision
/// discriminator: it MUST be [`REFMETA_VERSION_PERCHUNK_POOL`] (2). The legacy
/// global-fallback-pool layout (version 1) is rejected with a recompress hint
/// (decoding it under the per-(chunk,mate) reader would mis-attribute literals);
/// any other value is corrupt. Enforces:
/// - total records ≤ `2^24`
/// - `name_len ≤ 1024` per record
/// - no trailing bytes in each record
pub fn read_refmeta_blockstream(data: &[u8]) -> Result<ReferenceMeta> {
    // Parse the fixed prefix: meta_version (1 byte) + digest (8 bytes LE).
    if data.is_empty() {
        anyhow::bail!("refmeta blockstream: truncated version byte");
    }
    let ver = data[0];
    if ver == META_VERSION {
        anyhow::bail!(
            "reference archive uses the legacy global fallback-pool format (meta_version 1); recompress with the current qz"
        );
    }
    if ver != REFMETA_VERSION_PERCHUNK_POOL {
        anyhow::bail!("refmeta blockstream: unsupported version {ver}");
    }
    if data.len() < 9 {
        anyhow::bail!("refmeta blockstream: truncated digest");
    }
    // digest is informational — we skip bytes 1..9.
    let rest = &data[9..];

    // Caps are enforced DURING accumulation, not after: a record cap applied to an
    // already-materialised Vec cannot stop the allocation it was meant to bound.
    // Each record is `[name_len varint][name][fixed fields]`, so `MAX_NAME_LEN` plus
    // a generous 32 bytes of varint/field slack is a hard per-record ceiling.
    let raw_records = super::backing::read_record_block_stream(
        rest,
        MAX_NUM_REFS as usize,
        MAX_NUM_REFS as usize * (MAX_NAME_LEN as usize + 32),
    )?;
    ensure_num_refs_within_cap(raw_records.len())?;

    let mut lens = Vec::with_capacity(raw_records.len());

    for (i, rec) in raw_records.iter().enumerate() {
        let mut off = 0usize;
        let nl = read_varint(rec, &mut off)
            .ok_or_else(|| anyhow::anyhow!("refmeta blockstream record {i}: truncated name_len"))?;
        if nl > MAX_NAME_LEN {
            anyhow::bail!("refmeta blockstream record {i}: name_len {nl} > cap {MAX_NAME_LEN}");
        }
        let nl = nl as usize;
        if off + nl > rec.len() {
            anyhow::bail!(
                "refmeta blockstream record {i}: name OOB (need {nl} bytes, have {})",
                rec.len() - off
            );
        }
        // Validate the name bytes are present, but the reference-free FASTQ decode never
        // needs the contig names, so skip over them rather than allocate a String.
        off += nl;
        let cl = read_varint(rec, &mut off).ok_or_else(|| {
            anyhow::anyhow!("refmeta blockstream record {i}: truncated contig_len")
        })?;
        if off != rec.len() {
            anyhow::bail!(
                "refmeta blockstream record {i}: {} trailing bytes",
                rec.len() - off
            );
        }
        lens.push(cl);
    }

    Ok(ReferenceMeta {
        num_refs: raw_records.len() as u64,
        lens,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn refs(v: &[(&str, &[u8])]) -> Vec<strobealign::io::fasta::RefSequence> {
        v.iter()
            .map(|(n, s)| strobealign::io::fasta::RefSequence {
                name: n.to_string(),
                sequence: s.to_vec(),
            })
            .collect()
    }

    #[test]
    fn reference_digest_is_deterministic_and_boundary_safe() {
        // `reference_digest` length-prefixes each contig's sequence, so a split
        // can't collide with its concatenation: [("a","AC"),("b","GT")] must
        // differ from [("a","ACGT")].
        let a = reference_digest(&refs(&[("a", b"AC"), ("b", b"GT")]));
        let c = reference_digest(&refs(&[("a", b"ACGT")]));
        assert_ne!(a, c);
        // Deterministic: same input → same digest.
        let a2 = reference_digest(&refs(&[("a", b"AC"), ("b", b"GT")]));
        assert_eq!(a, a2);
    }

    #[test]
    fn ensure_num_refs_within_cap_enforces_boundary() {
        // The structural cap (2^24) is too large to materialise, so cover the
        // boundary via the extracted helper the live reader calls.
        assert!(ensure_num_refs_within_cap(0).is_ok());
        assert!(ensure_num_refs_within_cap(MAX_NUM_REFS as usize).is_ok());
        assert!(ensure_num_refs_within_cap(MAX_NUM_REFS as usize + 1).is_err());
    }

    /// Build a refmeta blob whose single contig record carries `name_len` bytes of
    /// name, bypassing `write_refmeta_blockstream`'s own cap. The decode-side test
    /// needs a blob the writer now refuses to produce.
    fn forge_refmeta_with_name_len(name_len: usize) -> Vec<u8> {
        let mut rec = Vec::new();
        write_varint(&mut rec, name_len as u64);
        rec.extend(std::iter::repeat_n(b'x', name_len));
        write_varint(&mut rec, 4);
        let mut out = vec![REFMETA_VERSION_PERCHUNK_POOL];
        out.extend_from_slice(&0u64.to_le_bytes());
        super::super::backing::write_record_block_stream(
            &mut out,
            std::iter::once(rec.as_slice()),
            1 << 20,
        )
        .unwrap();
        out
    }

    #[test]
    fn refmeta_blockstream_rejects_oversized_name() {
        // The live reader caps per-contig name_len at MAX_NAME_LEN (1024). Hand-forge
        // a structurally valid block-stream whose single contig has a 2000-char name,
        // then confirm the reader rejects it rather than reading it.
        assert!(read_refmeta_blockstream(&forge_refmeta_with_name_len(2000)).is_err());
        // The cap itself is accepted, so the boundary is exact and not off by one.
        assert!(read_refmeta_blockstream(&forge_refmeta_with_name_len(MAX_NAME_LEN as usize)).is_ok());
    }

    #[test]
    fn write_refuses_a_name_the_reader_would_reject() {
        // The writer must not be able to emit an archive its own reader refuses:
        // that turns a compressible input into a silent write-only archive, and the
        // failure only surfaces later at decompress time when the data is gone.
        let long_name = "x".repeat(MAX_NAME_LEN as usize + 1);
        let mut out = Vec::new();
        let err = write_refmeta_blockstream(&mut out, &refs(&[(long_name.as_str(), b"ACGT")]), 1 << 20)
            .expect_err("a name past the reader's cap must fail at compress time");
        assert!(
            err.to_string().contains("name_len"),
            "error should name the offending field, got: {err}"
        );
        // Exactly at the cap is fine, and round-trips.
        let at_cap = "x".repeat(MAX_NAME_LEN as usize);
        let mut ok = Vec::new();
        write_refmeta_blockstream(&mut ok, &refs(&[(at_cap.as_str(), b"ACGT")]), 1 << 20).unwrap();
        assert_eq!(read_refmeta_blockstream(&ok).unwrap().num_refs, 1);
    }

    #[test]
    fn refmeta_blockstream_roundtrip() {
        let r = refs(&[("chr1", b"ACGT"), ("chr2", b"NNNN"), ("chr3", b"ACGTACGT")]);
        let mut out = Vec::new();
        let n = write_refmeta_blockstream(&mut out, &r, 8).unwrap();
        assert_eq!(n, 3);
        let meta = read_refmeta_blockstream(&out).unwrap();
        assert_eq!(meta.num_refs, 3);
        assert_eq!(meta.contig_len(2), 8);
    }
}

#[cfg(test)]
mod refmeta_digest_parallel_tests {
    use super::*;

    fn mk(specs: &[(&str, usize)]) -> Vec<RefSequence> {
        specs
            .iter()
            .map(|(name, n)| {
                let seq: Vec<u8> = (0..*n).map(|i| b"ACGT"[i % 4]).collect();
                RefSequence { name: (*name).to_string(), sequence: seq }
            })
            .collect()
    }

    /// The parallel fold must equal an explicit SERIAL fold over the same
    /// chunking. This is what catches a threading bug that returns chunk hashes
    /// in completion order rather than reference order -- the digest gates
    /// mixed-reference merges, so a scheduling-dependent value would make merge
    /// reject valid shards at random.
    #[test]
    fn digest_matches_an_explicit_serial_fold_of_the_same_chunking() {
        // Sizes deliberately straddle chunk boundaries: exact multiples, one
        // over, one under, empty, and several chunks deep.
        let refs = mk(&[("a", 0), ("b", 1), ("c", 8), ("d", 9), ("e", 7), ("f", 33)]);
        for chunk in [1usize, 2, 8, 64] {
            let mut want = FNV_OFFSET_BASIS;
            for r in &refs {
                want = fnv1a64(want, &(r.sequence.len() as u64).to_le_bytes());
                let mut s = 0usize;
                while s < r.sequence.len() {
                    let e = (s + chunk).min(r.sequence.len());
                    want = fnv1a64(
                        want,
                        &fnv1a64(FNV_OFFSET_BASIS, &r.sequence[s..e]).to_le_bytes(),
                    );
                    s = e;
                }
            }
            assert_eq!(
                digest_with_chunk(&refs, chunk),
                want,
                "parallel digest disagrees with the serial fold at chunk={chunk}"
            );
        }
    }

    /// Same bytes, same answer, every time -- across repeated calls and across
    /// a rayon pool that may schedule differently run to run.
    #[test]
    fn digest_is_stable_across_repeated_parallel_runs() {
        let refs = mk(&[("chr1", 5000), ("chr2", 4096), ("chr3", 1)]);
        let first = digest_with_chunk(&refs, 64);
        for _ in 0..64 {
            assert_eq!(digest_with_chunk(&refs, 64), first, "digest is not deterministic");
        }
    }

    /// The digest is what `merge` uses to refuse a mixed-reference merge
    /// (merge.rs:162) — a merge against the wrong FASTA is silently corrupt AND
    /// passes verify, so this is the only thing standing between that and data
    /// loss. Chunking must not weaken its discrimination: same total length,
    /// same chunk CONTENTS, different ORDER must still differ. An XOR or sum
    /// fold over chunk hashes would pass everything else in this module and
    /// fail here.
    #[test]
    fn digest_discriminates_reordered_content_so_the_merge_guard_still_bites() {
        let a: Vec<u8> = std::iter::repeat_n(b'A', 100).chain(std::iter::repeat_n(b'C', 100)).collect();
        let b: Vec<u8> = std::iter::repeat_n(b'C', 100).chain(std::iter::repeat_n(b'A', 100)).collect();
        for chunk in [1usize, 50, 100, 4096] {
            let x = vec![RefSequence { name: "chr1".into(), sequence: a.clone() }];
            let y = vec![RefSequence { name: "chr1".into(), sequence: b.clone() }];
            assert_ne!(
                digest_with_chunk(&x, chunk),
                digest_with_chunk(&y, chunk),
                "reordered bases must change the digest at chunk={chunk}"
            );
        }

        // Same contig set, contigs swapped: also must differ.
        let two = |first: &[u8], second: &[u8]| {
            vec![
                RefSequence { name: "c1".into(), sequence: first.to_vec() },
                RefSequence { name: "c2".into(), sequence: second.to_vec() },
            ]
        };
        for chunk in [1usize, 7, 4096] {
            assert_ne!(
                digest_with_chunk(&two(&a, &b), chunk),
                digest_with_chunk(&two(&b, &a), chunk),
                "swapped contigs must change the digest at chunk={chunk}"
            );
        }

        // A single flipped base anywhere must change it.
        let mut m = a.clone();
        m[137] = b'G';
        assert_ne!(
            digest_with_chunk(&[RefSequence { name: "chr1".into(), sequence: a }], 64),
            digest_with_chunk(&[RefSequence { name: "chr1".into(), sequence: m }], 64),
            "a single-base edit must change the digest"
        );
    }

    /// Contig boundaries must still matter after chunking: the length prefix is
    /// what separates one split of the same bases from another.
    #[test]
    fn digest_still_distinguishes_contig_boundaries_when_chunked() {
        let split = vec![
            RefSequence { name: "a".into(), sequence: b"ACGTACGT".to_vec() },
            RefSequence { name: "b".into(), sequence: b"TTTTGGGG".to_vec() },
        ];
        let joined = vec![RefSequence {
            name: "a".into(),
            sequence: b"ACGTACGTTTTTGGGG".to_vec(),
        }];
        for chunk in [1usize, 4, 16] {
            assert_ne!(
                digest_with_chunk(&split, chunk),
                digest_with_chunk(&joined, chunk),
                "contig split must change the digest at chunk={chunk}"
            );
        }
    }
}

#[cfg(test)]
mod refmeta_digest_bench {
    use super::*;

    /// Is `reference_digest` really the 3.2 s in `stream_globals`' refmeta stage?
    /// Hypothesis: `fnv1a64` is a byte-at-a-time, serially-dependent multiply
    /// chain, so it runs at ~1 byte/ns regardless of core count, and a 3.1 Gbase
    /// reference therefore costs ~3.1 s. Measures raw hash throughput on a
    /// GRCh38-sized buffer.
    #[test]
    #[ignore = "digest bench; run with --exact --ignored --nocapture"]
    fn digest_throughput() {
        // GRCh38-shaped: 195 contigs, very unbalanced (chr1 ~248 Mbase down to
        // small contigs), ~3.1 Gbase total. Contig imbalance matters: a
        // per-contig-only parallelisation would be capped by the largest contig,
        // which is why the chunking is INSIDE contigs.
        let mut refs: Vec<RefSequence> = Vec::new();
        let big = [248u64, 242, 198, 190, 181, 170, 159, 145, 138, 133, 135, 133,
                   114, 107, 101, 90, 83, 80, 58, 64, 46, 50, 156, 57];
        let mut total = 0usize;
        for (i, mb) in big.iter().enumerate() {
            let n = (*mb as usize) * 1_000_000;
            total += n;
            refs.push(RefSequence {
                name: format!("chr{}", i + 1),
                sequence: (0..n).map(|j| b"ACGT"[(j ^ i) % 4]).collect(),
            });
        }
        for i in 0..171 {
            let n = 200_000;
            total += n;
            refs.push(RefSequence {
                name: format!("alt{i}"),
                sequence: (0..n).map(|j| b"ACGT"[j % 4]).collect(),
            });
        }
        println!("DIGEST refs={} total_bases={total}", refs.len());

        let t = std::time::Instant::now();
        let mut serial = FNV_OFFSET_BASIS;
        for r in &refs {
            serial = fnv1a64(serial, &(r.sequence.len() as u64).to_le_bytes());
            serial = fnv1a64(serial, &r.sequence);
        }
        let s_secs = t.elapsed().as_secs_f64();
        println!(
            "DIGEST serial   secs={s_secs:.3} throughput={:.2} GB/s (h={serial:x})",
            total as f64 / s_secs / 1e9
        );

        for chunk_mib in [1usize, 4, 16] {
            let t = std::time::Instant::now();
            let h = digest_with_chunk(&refs, chunk_mib * 1024 * 1024);
            let p_secs = t.elapsed().as_secs_f64();
            println!(
                "DIGEST parallel chunk={chunk_mib:>2} MiB secs={p_secs:.3} throughput={:.2} GB/s speedup={:.1}x (h={h:x})",
                total as f64 / p_secs / 1e9,
                s_secs / p_secs
            );
        }
    }
}
