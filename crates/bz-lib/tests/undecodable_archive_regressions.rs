//! Inputs where `bz compress` exits 0 but the archive cannot be decoded — silent data
//! loss. Every case here is a valid BAM that samtools accepts.
//!
//! The oracle is deliberately NOT `bz verify`. verify walks the streams with its own
//! copy of the record loop and never reconstructs a record, so it passes on most of
//! these; a regression test built on it would pass for the wrong reason. These assert
//! the only thing that matters: decode reproduces the input BAM byte for byte.

use bz_lib::{CompressConfig, DecompressConfig};
use std::io::{Read, Write};
use tempfile::TempDir;

pub struct Rec {
    pub name: String,
    pub pos: i32,
    pub flag: u16,
    pub cigar: Vec<u32>,
    pub l_seq: usize,
    pub aux: Vec<u8>,
}

/// A minimal coordinate-sorted BAM with one reference.
fn write_bam(path: &std::path::Path, recs: &[Rec]) {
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
    for r in recs {
        let mut name = r.name.clone().into_bytes();
        name.push(0);
        let l_read_name = name.len() as u8;
        let n_cigar_op = r.cigar.len() as u16;
        let mut seq_bytes: Vec<u8> = vec![0x11; r.l_seq.div_ceil(2)]; // all 'A'
        if r.l_seq % 2 == 1 {
            // An odd-length SEQ leaves the low nibble of the last byte as padding, and BAM
            // requires it to be 0. Writing a base there produces a BAM that bz normalises on
            // decode, so the fixture — not the codec — is what fails the byte comparison.
            *seq_bytes.last_mut().unwrap() = 0x10;
        }
        let qual: Vec<u8> = vec![30u8; r.l_seq];
        let block_size: i32 = 32
            + l_read_name as i32
            + 4 * n_cigar_op as i32
            + seq_bytes.len() as i32
            + r.l_seq as i32
            + r.aux.len() as i32;
        w.write_all(&block_size.to_le_bytes()).unwrap();
        w.write_all(&0i32.to_le_bytes()).unwrap(); // refID
        w.write_all(&r.pos.to_le_bytes()).unwrap();
        w.write_all(&[l_read_name]).unwrap();
        w.write_all(&[60u8]).unwrap(); // mapq
        w.write_all(&0u16.to_le_bytes()).unwrap(); // bin
        w.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        w.write_all(&r.flag.to_le_bytes()).unwrap();
        w.write_all(&(r.l_seq as i32).to_le_bytes()).unwrap();
        w.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_refID
        w.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_pos
        w.write_all(&0i32.to_le_bytes()).unwrap(); // tlen
        w.write_all(&name).unwrap();
        for c in &r.cigar {
            w.write_all(&c.to_le_bytes()).unwrap();
        }
        w.write_all(&seq_bytes).unwrap();
        w.write_all(&qual).unwrap();
        w.write_all(&r.aux).unwrap();
    }
    w.finish().unwrap();
}

/// The decompressed BGZF payload — comparing this, not the container bytes, keeps the
/// assertion about BAM content rather than block boundaries.
fn bgzf_payload(p: &std::path::Path) -> Vec<u8> {
    let mut r = noodles::bgzf::io::Reader::new(std::fs::File::open(p).unwrap());
    let mut v = Vec::new();
    r.read_to_end(&mut v).unwrap();
    v
}

fn plain(i: usize, pos: i32) -> Rec {
    Rec { name: format!("r{i:06}"), pos, flag: 0, cigar: vec![10 << 4], l_seq: 10, aux: vec![] }
}

/// compress → decompress → the BAM content must come back identical.
fn assert_roundtrips(tag: &str, recs: &[Rec]) {
    let t = TempDir::new().unwrap();
    let input = t.path().join("in.bam");
    write_bam(&input, recs);
    let archive = t.path().join(format!("{tag}.bz"));
    let out = t.path().join(format!("{tag}.out.bam"));

    bz_lib::compress(&CompressConfig {
        input: input.clone(),
        output: archive.clone(),
        working_dir: t.path().to_path_buf(),
        advanced: bz_lib::AdvancedOptions::default(),
    })
    .unwrap_or_else(|e| panic!("[{tag}] compress failed: {e:#}"));

    bz_lib::decompress(&DecompressConfig {
        input: archive,
        output: out.clone(),
        working_dir: t.path().to_path_buf(),
    })
    .unwrap_or_else(|e| panic!("[{tag}] archive is UNDECODABLE: {e:#}"));

    assert_eq!(
        bgzf_payload(&input),
        bgzf_payload(&out),
        "[{tag}] decoded BAM content differs from the input"
    );
}

/// HIGH #4. `l_read_name` in BAM counts the NUL, so the SAM maximum 254-character QNAME
/// is 255 bytes here and trips a `> 254` gate on decode. Compresses fine, then refuses.
#[test]
fn a_254_character_qname_the_sam_maximum_roundtrips() {
    let mut recs: Vec<Rec> = (0..20).map(|i| plain(i, i as i32 * 100)).collect();
    recs[5].name = "Q".repeat(254);
    assert_roundtrips("qname254", &recs);
}

/// HIGH #5. A secondary alignment with `SEQ=*` (l_seq 0) is routine output from
/// `bwa -a` and `minimap2`; fqzcomp has no zero-length representation and the whole
/// compress aborts.
#[test]
fn a_record_with_no_sequence_roundtrips() {
    let mut recs: Vec<Rec> = (0..300).map(|i| plain(i, i as i32 * 10)).collect();
    recs[150] = Rec {
        name: "secondary".into(),
        pos: 1500,
        flag: 256, // secondary alignment
        cigar: vec![],
        l_seq: 0,
        aux: vec![],
    };
    assert_roundtrips("noseq", &recs);
}

/// HIGH #2. Decode caps each stream at `clamp(64 MiB, n*64 KiB, 8 GiB)` but the encoder
/// never checks the RAW size against that bound, so long reads produce an archive the
/// decoder refuses. 1000 x 150 kb is ONT/HiFi-shaped and well under any real chunk.
#[test]
fn long_reads_do_not_exceed_a_bound_the_encoder_never_checked() {
    let l = 150_000usize;
    let recs: Vec<Rec> = (0..1000)
        .map(|i: i32| Rec {
            name: format!("ont{i:05}"),
            pos: i * 100,
            flag: 0,
            cigar: vec![(l as u32) << 4],
            l_seq: l,
            aux: vec![],
        })
        .collect();
    assert_roundtrips("longreads", &recs);
}

/// HIGH #1. Two reads at the same position with inconsistent MD, placed in DIFFERENT
/// parallel build ranges. The conflict guard is per-range, so neither range sees the
/// other and both strip MD — the regenerated MD is then wrong for one of them.
/// `md_conflict_within_one_range_is_the_control` proves the fixture itself is sound.
#[test]
fn md_conflict_across_parallel_ranges_roundtrips() {
    let mut recs: Vec<Rec> = (0..7).map(|i| plain(i, i as i32)).collect();
    recs.push(Rec { name: "rA".into(), pos: 100, flag: 0, cigar: vec![10 << 4], l_seq: 10, aux: b"MDZ10\0NMC\0".to_vec() });
    recs.push(Rec { name: "rB".into(), pos: 100, flag: 0, cigar: vec![10 << 4], l_seq: 10, aux: b"MDZ5G4\0NMC\x01".to_vec() });
    assert_roundtrips("md_cross_range", &recs);
}

/// Control for the case above: the SAME conflicting pair inside one range already works.
/// Without this, a fix that simply disabled MD consensus everywhere would look correct.
#[test]
fn md_conflict_within_one_range_is_the_control() {
    let recs = vec![
        Rec { name: "rA".into(), pos: 100, flag: 0, cigar: vec![10 << 4], l_seq: 10, aux: b"MDZ10\0NMC\0".to_vec() },
        Rec { name: "rB".into(), pos: 100, flag: 0, cigar: vec![10 << 4], l_seq: 10, aux: b"MDZ5G4\0NMC\x01".to_vec() },
    ];
    assert_roundtrips("md_same_range", &recs);
}

/// Aux block holding an MD tag followed by an NM tag, the pair the MD codec strips together.
fn md_aux(md: &[u8], nm: u8) -> Vec<u8> {
    let mut aux = b"MDZ".to_vec();
    aux.extend_from_slice(md);
    aux.extend_from_slice(&[0, b'N', b'M', b'C', nm]);
    aux
}

/// Ten records, so the parallel build splits them into ranges `[0,8)` and `[8,10)`:
///
/// | idx | read      | span      | MD       | intent                                    |
/// |-----|-----------|-----------|----------|-------------------------------------------|
/// | 0   | `first`   | 20M @100  | `20`     | commits 100..120 as 'A'                   |
/// | 1   | `hidden`  | 10M @100  | `5G4`    | wants 105='G'; blocked in pass 1 by `first` |
/// | 2-7 | filler    | 10M @100  | none     | only to push the next two into range 2    |
/// | 8   | `other`   | 10M @100  | `10`     | commits 100..110 as 'A'                   |
/// | 9   | `trigger` | 20M @100  | caller's | `15C4` disputes 115; `20` disputes nothing |
///
/// Every read's sequence is all 'A' (see `write_bam`), so each MD above is derivable and
/// regenerates byte-exactly — these are reads the codec really does try to strip.
fn md_cascade_records(trigger_md: &[u8], trigger_nm: u8) -> Vec<Rec> {
    let mut recs = vec![
        Rec {
            name: "first".into(),
            pos: 100,
            flag: 0,
            cigar: vec![20 << 4],
            l_seq: 20,
            aux: md_aux(b"20", 0),
        },
        Rec {
            name: "hidden".into(),
            pos: 100,
            flag: 0,
            cigar: vec![10 << 4],
            l_seq: 10,
            aux: md_aux(b"5G4", 1),
        },
    ];
    recs.extend((2..8).map(|i| plain(i, 100)));
    recs.push(Rec {
        name: "other".into(),
        pos: 100,
        flag: 0,
        cigar: vec![10 << 4],
        l_seq: 10,
        aux: md_aux(b"10", 0),
    });
    recs.push(Rec {
        name: "trigger".into(),
        pos: 100,
        flag: 0,
        cigar: vec![20 << 4],
        l_seq: 20,
        aux: md_aux(trigger_md, trigger_nm),
    });
    recs
}

/// The cross-range MD guard REPAIRS a conflict by rebuilding with the disputed positions
/// poisoned — and the repair can create a fresh conflict of its own. Poisoning a position
/// keeps a read verbatim, which WITHDRAWS that read's reference bases from its range's
/// committed map; a read the withdrawn one used to block is then newly strippable, and can
/// disagree with a read in another range at a position nobody disputed in the first pass.
///
/// Here pass 1 disputes only 115 (`first` says 'A', `trigger` says 'C'). Poisoning 115
/// keeps both of those verbatim, which frees 105 — so `hidden` commits 105='G' while
/// `other` commits 105='A', a conflict that did not exist before the repair ran.
///
/// Found by review on 2026-09-05 against b911de2, where the guard rebuilt exactly ONCE and
/// never re-checked, shipping an archive that failed its own content CRC on decode.
#[test]
fn the_md_conflict_repair_does_not_create_a_new_conflict() {
    assert_roundtrips("md_cascade", &md_cascade_records(b"15C4", 1));
}

/// Control for the case above: the same ten records with `trigger`'s MD agreeing with
/// `first`, so pass 1 finds no conflict and no rebuild happens at all. Without this, a
/// cascade fix that broke the ordinary no-conflict path would still look correct.
#[test]
fn the_md_cascade_fixture_passes_with_its_trigger_removed() {
    assert_roundtrips("md_cascade_no_trigger", &md_cascade_records(b"20", 0));
}

/// The same cascade, reached WITHOUT any two MD tags contradicting each other.
///
/// `md_codec::recover_ref` fills `N` for bases a CIGAR skips (`N` ops), so a spliced read
/// "claims" `N` across its intron while an ordinary read spanning that intron claims real
/// bases. Both MD tags are correct — `samtools calmd` produces exactly this pair — yet the
/// shared exception map cannot hold both, so the guard fires on plain spliced RNA-seq.
/// That is what makes the cascade a real-data defect rather than a crafted-input one.
///
/// Ten records, all at pos 100 except the last, so the BAM stays coordinate-sorted and the
/// build splits into ranges `[0,8)` and `[8,10)`:
///
/// | idx | read      | CIGAR       | pos | claims                                          |
/// |-----|-----------|-------------|-----|-------------------------------------------------|
/// | 0   | `spliced` | `6M5N6M5N6M`| 100 | 100-105 A, 106-110 N, 111-116 A, 117-121 N, 122-127 A |
/// | 1   | `hidden`  | `12M`       | 100 | 100-111 A - conflicts at 106-110, blocked in pass 1 |
/// | 2-7 | filler    | `10M`, no MD| 100 | only to push the last two into range 2          |
/// | 8   | `other`   | `6M5N6M`    | 100 | 100-105 A, 106-110 N, 111-116 A - agrees with `spliced` |
/// | 9   | `trigger` | `6M`        | 117 | 117-122 A - disagrees with `spliced` at 117-121 |
///
/// Pass 1 disputes only 117-121. Poisoning it keeps `spliced` verbatim, withdrawing its
/// claim on 106-110 as well — `hidden` is freed and claims `A` there while `other` still
/// claims `N`. The repair created the second conflict.
///
/// Every read length here is EVEN on purpose: an odd `l_seq` pads the last SEQ nibble, and
/// a fixture that got that wrong would fail for a reason unrelated to MD.
#[test]
fn the_md_conflict_repair_does_not_create_a_new_conflict_on_spliced_reads() {
    let n5 = (5 << 4) | 3; // 5N — a reference skip, which `recover_ref` fills with 'N'
    let mut recs = vec![
        Rec {
            name: "spliced".into(),
            pos: 100,
            flag: 0,
            cigar: vec![6 << 4, n5, 6 << 4, n5, 6 << 4],
            l_seq: 18,
            aux: md_aux(b"18", 0),
        },
        Rec {
            name: "hidden".into(),
            pos: 100,
            flag: 0,
            cigar: vec![12 << 4],
            l_seq: 12,
            aux: md_aux(b"12", 0),
        },
    ];
    recs.extend((2..8).map(|i| plain(i, 100)));
    recs.push(Rec {
        name: "other".into(),
        pos: 100,
        flag: 0,
        cigar: vec![6 << 4, n5, 6 << 4],
        l_seq: 12,
        aux: md_aux(b"12", 0),
    });
    recs.push(Rec {
        name: "trigger".into(),
        pos: 117,
        flag: 0,
        cigar: vec![6 << 4],
        l_seq: 6,
        aux: md_aux(b"6", 0),
    });
    assert_roundtrips("md_cascade_spliced", &recs);
}

/// HIGH #3. A record whose CIGAR query length disagrees with `l_seq` (samtools only
/// warns) is silently truncated on encode, and decode then derives a different l_seq.
/// Either outcome is acceptable as a FIX — reject at validate, or keep the record
/// verbatim — but "compress succeeds and the archive is undecodable" is not.
#[test]
fn cigar_query_length_disagreeing_with_l_seq_does_not_produce_a_broken_archive() {
    let mut recs: Vec<Rec> = (0..20).map(|i| plain(i, i as i32 * 100)).collect();
    recs[5].l_seq = 20; // CIGAR stays 10M
    let t = TempDir::new().unwrap();
    let input = t.path().join("in.bam");
    write_bam(&input, &recs);
    let archive = t.path().join("cigar.bz");
    let c = bz_lib::compress(&CompressConfig {
        input: input.clone(),
        output: archive.clone(),
        working_dir: t.path().to_path_buf(),
        advanced: bz_lib::AdvancedOptions::default(),
    });
    if c.is_err() {
        return; // rejecting the record up front is a valid fix
    }
    let out = t.path().join("cigar.out.bam");
    bz_lib::decompress(&DecompressConfig {
        input: archive,
        output: out.clone(),
        working_dir: t.path().to_path_buf(),
    })
    .expect("compress accepted the record, so the archive must decode");
    assert_eq!(bgzf_payload(&input), bgzf_payload(&out), "decoded content differs");
}
