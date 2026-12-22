//! Synthetic-input generators shared by the integration tests.
//!
//! One copy, on purpose: `verify_result_snapshot.rs` pins byte counts that are a
//! function of these generators' exact output, and `archive_kind.rs` /
//! `cluster_archive_type_5.rs` build their archives from the same inputs. Three
//! pasted copies let one drift while every test stayed green.
//!
//! Each test binary compiles this module on its own, so a generator a given
//! binary does not call is dead code THERE; hence the allow.
#![allow(dead_code)]

use std::fs;
use std::path::Path;

/// `n` single-end records of `len` bp with a deterministic sequence and quality.
pub fn write_fastq(p: &Path, n: usize, len: usize) {
    let alphabet = b"ACGT";
    let mut buf = String::new();
    for i in 0..n {
        let seq: String = (0..len)
            .map(|j| alphabet[(i.wrapping_mul(37).wrapping_add(j.wrapping_mul(13))) % 4] as char)
            .collect();
        let qual: String = (0..len as u8)
            .map(|j| (b'!' + ((i as u8).wrapping_add(j) % 40)) as char)
            .collect();
        buf.push_str(&format!("@read{i}\n{seq}\n+\n{qual}\n"));
    }
    fs::write(p, buf.as_bytes()).unwrap();
}

/// `n` paired records of `len` bp; R2 differs from R1 in sequence and quality.
pub fn write_pair_fastq(r1: &Path, r2: &Path, n: usize, len: usize) {
    let alphabet = b"ACGT";
    let (mut b1, mut b2) = (String::new(), String::new());
    for i in 0..n {
        let s1: String = (0..len)
            .map(|j| alphabet[(i.wrapping_mul(37).wrapping_add(j.wrapping_mul(13))) % 4] as char)
            .collect();
        let s2: String = (0..len)
            .map(|j| alphabet[(i.wrapping_mul(31).wrapping_add(j.wrapping_mul(17)).wrapping_add(2)) % 4] as char)
            .collect();
        let q: String = (0..len as u8)
            .map(|j| (b'!' + ((i as u8).wrapping_add(j) % 40)) as char)
            .collect();
        b1.push_str(&format!("@pair{i}/1\n{s1}\n+\n{q}\n"));
        b2.push_str(&format!("@pair{i}/2\n{s2}\n+\n{q}\n"));
    }
    fs::write(r1, b1.as_bytes()).unwrap();
    fs::write(r2, b2.as_bytes()).unwrap();
}

/// A 20 kb reference with `n` 150 bp reads that all match it exactly.
pub fn write_reference_and_reads(fa: &Path, fq: &Path, n: usize) {
    let mut rng: u64 = 0x9E3779B97F4A7C15;
    let mut next = || { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; rng };
    let refseq: String = (0..20_000).map(|_| b"ACGT"[(next() % 4) as usize] as char).collect();
    let mut fa_buf = String::from(">chr1\n");
    for c in refseq.as_bytes().chunks(60) {
        fa_buf.push_str(std::str::from_utf8(c).unwrap());
        fa_buf.push('\n');
    }
    fs::write(fa, fa_buf).unwrap();
    let mut fq_buf = String::new();
    for i in 0..n {
        let p = (next() % (20_000 - 150)) as usize;
        fq_buf.push_str(&format!("@r{i}\n{}\n+\n{}\n", &refseq[p..p + 150], "I".repeat(150)));
    }
    fs::write(fq, fq_buf).unwrap();
}
