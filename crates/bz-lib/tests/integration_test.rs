use bz_lib::{AdvancedOptions, CompressConfig, DecompressConfig, VerifyConfig};
use roundtrip_oracle::{Fidelity, Record, assert_records_roundtrip, assert_roundtrip};
use std::io::{Read, Write};
use tempfile::TempDir;

/// Create a minimal valid BAM file with synthetic records.
fn create_test_bam(path: &std::path::Path, num_records: usize) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    // BAM magic
    writer.write_all(b"BAM\x01").unwrap();

    // SAM header
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();

    // Reference dictionary: 1 reference
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    // Write records
    for i in 0..num_records {
        let read_name = format!("read{:06}\0", i);
        let l_read_name = read_name.len() as u8;
        let n_cigar_op: u16 = 1;
        let l_seq: i32 = 10;

        // CIGAR: 10M
        let cigar_op: u32 = 10 << 4; // 10M

        // Sequence: ACGTACGTAC in BAM 4-bit encoding
        // A=1, C=2, G=4, T=8 → packed pairs: 0x12, 0x48, 0x12, 0x48, 0x12
        let seq_bytes: Vec<u8> = vec![0x12, 0x48, 0x12, 0x48, 0x12];

        // Quality: Phred 30
        let qual_bytes: Vec<u8> = vec![30u8; 10];

        let block_size: i32 =
            32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // refID = 0
        writer.write_all(&(i as i32 * 100).to_le_bytes()).unwrap(); // pos
        writer.write_all(&[l_read_name]).unwrap();
        writer.write_all(&[60u8]).unwrap(); // mapq
        writer.write_all(&0u16.to_le_bytes()).unwrap(); // bin
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap(); // flag
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_refID
        writer.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_pos
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // tlen
        writer.write_all(read_name.as_bytes()).unwrap();
        writer.write_all(&cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
        // no aux tags
    }

    writer.finish().unwrap();
}

/// Create a BAM whose SEQ fields contain IUPAC ambiguity codes and '=' (every
/// BAM 4-bit nibble value, not just A/C/G/T/N). These must round-trip byte-exact.
fn create_iupac_bam(path: &std::path::Path) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    // SEQ nibbles covering all 16 BAM codes: =,A,C,M,G,R,S,V,T,W,Y,H,K,D,B,N
    // (values 0..=15). Length 16 → 8 packed bytes.
    let seq_nibbles: [u8; 16] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
    let mut seq_bytes = Vec::new();
    for pair in seq_nibbles.chunks(2) {
        seq_bytes.push((pair[0] << 4) | pair[1]);
    }
    let l_seq: i32 = 16;

    for i in 0..3i32 {
        let read_name = format!("read{:06}\0", i);
        let l_read_name = read_name.len() as u8;
        let n_cigar_op: u16 = 1;
        let cigar_op: u32 = (l_seq as u32) << 4; // 16M
        let qual_bytes: Vec<u8> = vec![30u8; l_seq as usize];

        let block_size: i32 =
            32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(&(i * 100).to_le_bytes()).unwrap();
        writer.write_all(&[l_read_name]).unwrap();
        writer.write_all(&[60u8]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name.as_bytes()).unwrap();
        writer.write_all(&cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    }

    writer.finish().unwrap();
}

/// Create a BAM file with more realistic overlapping reads (tests consensus-delta).
fn create_overlapping_bam(path: &std::path::Path, num_records: usize) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    // A repeating 20-base "reference" pattern: ACGTACGTACGTACGTACGT
    // BAM nibbles: A=1, C=2, G=4, T=8
    let ref_pattern: Vec<u8> = vec![1, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8, 1, 2, 4, 8];

    for i in 0..num_records {
        let read_name = format!("r{:06}\0", i);
        let l_read_name = read_name.len() as u8;
        let l_seq: i32 = 20;
        let n_cigar_op: u16 = 1;
        let cigar_op: u32 = 20 << 4; // 20M

        // Position: reads overlap significantly (every 5 bases)
        let pos = (i as i32) * 5;

        // Sequence: mostly matches the reference pattern, with occasional SNP
        let mut nibbles: Vec<u8> = Vec::with_capacity(20);
        for j in 0..20usize {
            let base = ref_pattern[j % ref_pattern.len()];
            // Introduce a mismatch at position 10 for every 3rd read
            if j == 10 && i % 3 == 0 {
                nibbles.push(if base == 1 { 2 } else { 1 }); // A→C or X→A
            } else {
                nibbles.push(base);
            }
        }

        // Pack nibbles
        let mut seq_bytes = Vec::with_capacity(10);
        for chunk in nibbles.chunks(2) {
            seq_bytes.push((chunk[0] << 4) | chunk[1]);
        }

        let qual_bytes: Vec<u8> = vec![35u8; 20];

        let block_size: i32 =
            32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(&pos.to_le_bytes()).unwrap();
        writer.write_all(&[l_read_name]).unwrap();
        writer.write_all(&[60u8]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name.as_bytes()).unwrap();
        writer.write_all(&cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    }

    writer.finish().unwrap();
}

/// Two fully-overlapping reads at the same position with IDENTICAL read bases but
/// INCONSISTENT MD tags: read A's MD says the reference matches its bases at every
/// position, read B's MD says the reference is `G` at one shared position (a base
/// where both reads read `A`). Such input arises from merging BAMs aligned to
/// different reference builds / hand-edited MD. Both reads pass the MD self-check
/// and would both be stripped; the shared per-position exception map can only hold
/// one reference base per position, so stripping both makes one read's regenerated
/// MD diverge on decode (content-CRC failure — an undecodable archive from a
/// successful compress). The codec must keep the conflicting read's MD verbatim so
/// the archive round-trips byte-exact.
fn create_inconsistent_md_bam(path: &std::path::Path) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer.write_all(&(header.len() as i32).to_le_bytes()).unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer.write_all(&(ref_name.len() as i32).to_le_bytes()).unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    // Both reads: pos 100, CIGAR 10M, SEQ = "AAAAAAAAAA" (nibble A=1), qual 35.
    // read A aux = MD:Z:10 (all match); read B aux = MD:Z:5G4 (ref 'G' at offset 5).
    let write_record = |w: &mut noodles::bgzf::io::Writer<std::fs::File>, name: &str, md: &[u8]| {
        let read_name = format!("{name}\0");
        let l_read_name = read_name.len() as u8;
        let l_seq: i32 = 10;
        let n_cigar_op: u16 = 1;
        let cigar_op: u32 = 10 << 4; // 10M
        let seq_bytes: Vec<u8> = vec![0x11; 5]; // 10 nibbles of A(=1)
        let qual_bytes: Vec<u8> = vec![35u8; 10];
        // aux: 'M','D','Z', <md bytes>, 0x00
        let mut aux: Vec<u8> = vec![b'M', b'D', b'Z'];
        aux.extend_from_slice(md);
        aux.push(0);

        let block_size: i32 = 32
            + l_read_name as i32
            + 4 * n_cigar_op as i32
            + seq_bytes.len() as i32
            + l_seq
            + aux.len() as i32;
        w.write_all(&block_size.to_le_bytes()).unwrap();
        w.write_all(&0i32.to_le_bytes()).unwrap(); // ref_id = 0 (chr1)
        w.write_all(&100i32.to_le_bytes()).unwrap(); // pos = 100
        w.write_all(&[l_read_name]).unwrap();
        w.write_all(&[60u8]).unwrap(); // mapq
        w.write_all(&0u16.to_le_bytes()).unwrap(); // bin
        w.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        w.write_all(&0u16.to_le_bytes()).unwrap(); // flag (mapped, primary)
        w.write_all(&l_seq.to_le_bytes()).unwrap();
        w.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_ref_id
        w.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_pos
        w.write_all(&0i32.to_le_bytes()).unwrap(); // tlen
        w.write_all(read_name.as_bytes()).unwrap();
        w.write_all(&cigar_op.to_le_bytes()).unwrap();
        w.write_all(&seq_bytes).unwrap();
        w.write_all(&qual_bytes).unwrap();
        w.write_all(&aux).unwrap();
    };

    write_record(&mut writer, "rA", b"10"); // ref matches read everywhere
    write_record(&mut writer, "rB", b"5G4"); // ref 'G' at offset 5 (read is 'A' there)

    writer.finish().unwrap();
}

/// Create a coordinate-sorted BAM of paired reads to exercise PNEXT/RNEXT
/// mate-derivation (archive v10). Each pair shares a QNAME with opposite
/// read1/read2 bits; for derivable pairs the stored next_pos/next_ref_id point
/// exactly at the mate (so the derivable bit fires). The final pair stores a
/// deliberately *wrong* next_pos on read2 (mate pointer that doesn't match the
/// mate's POS) to force the non-derivable exception path — the roundtrip must
/// still reproduce that stored value byte-exactly.
fn create_paired_bam(path: &std::path::Path, num_pairs: usize) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    // Emit, in coordinate order, read1@(i*200) then read2@(i*200+100) per pair.
    let mut emit = |pos: i32, flag: u16, name: &str, next_pos: i32| {
        let read_name = format!("{name}\0");
        let l_read_name = read_name.len() as u8;
        let n_cigar_op: u16 = 1;
        let l_seq: i32 = 10;
        let cigar_op: u32 = 10 << 4; // 10M
        let seq_bytes: Vec<u8> = vec![0x12, 0x48, 0x12, 0x48, 0x12]; // ACGTACGTAC
        let qual_bytes: Vec<u8> = vec![30u8; 10];
        let block_size: i32 =
            32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;
        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // refID = 0
        writer.write_all(&pos.to_le_bytes()).unwrap();
        writer.write_all(&[l_read_name]).unwrap();
        writer.write_all(&[60u8]).unwrap(); // mapq
        writer.write_all(&0u16.to_le_bytes()).unwrap(); // bin
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&flag.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // next_refID = 0 (same ref)
        writer.write_all(&next_pos.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // tlen
        writer.write_all(read_name.as_bytes()).unwrap();
        writer.write_all(&cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    };

    for i in 0..num_pairs {
        let p1 = i as i32 * 200;
        let p2 = p1 + 100;
        let name = format!("pair{:06}", i);
        // read1 (0x1 paired | 0x40 first): mate at p2.
        emit(p1, 0x41, &name, p2);
        // read2 (0x1 paired | 0x80 second): mate at p1, except the last pair
        // stores a wrong pointer to force the non-derivable exception path.
        let r2_next = if i + 1 == num_pairs { 123456 } else { p1 };
        emit(p2, 0x81, &name, r2_next);
    }

    writer.finish().unwrap();
}

/// Create a BAM with records that have insertions and soft clips.
fn create_indel_bam(path: &std::path::Path) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    // Record 1: 5S 10M (soft clip + match)
    {
        let read_name = b"indel1\0";
        let l_seq: i32 = 15;
        let n_cigar_op: u16 = 2;
        let cigar: Vec<u32> = vec![
            (5 << 4) | 4, // 5S
            (10 << 4),    // 10M
        ];
        // Sequence: 15 bases, A=1 for all
        let nibbles: Vec<u8> = vec![1; 15];
        let mut seq_bytes = Vec::new();
        for chunk in nibbles.chunks(2) {
            if chunk.len() == 2 {
                seq_bytes.push((chunk[0] << 4) | chunk[1]);
            } else {
                seq_bytes.push(chunk[0] << 4);
            }
        }
        let qual_bytes: Vec<u8> = vec![30u8; 15];

        let block_size: i32 =
            32 + read_name.len() as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // refID
        writer.write_all(&100i32.to_le_bytes()).unwrap(); // pos
        writer.write_all(&[read_name.len() as u8]).unwrap();
        writer.write_all(&[60u8]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name).unwrap();
        for op in &cigar {
            writer.write_all(&op.to_le_bytes()).unwrap();
        }
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    }

    // Record 2: 5M 2I 8M (match + insertion + match)
    {
        let read_name = b"indel2\0";
        let l_seq: i32 = 15;
        let n_cigar_op: u16 = 3;
        let cigar: Vec<u32> = vec![
            (5 << 4),     // 5M
            (2 << 4) | 1, // 2I
            (8 << 4),     // 8M
        ];
        let nibbles: Vec<u8> = vec![2; 15]; // all C
        let mut seq_bytes = Vec::new();
        for chunk in nibbles.chunks(2) {
            if chunk.len() == 2 {
                seq_bytes.push((chunk[0] << 4) | chunk[1]);
            } else {
                seq_bytes.push(chunk[0] << 4);
            }
        }
        let qual_bytes: Vec<u8> = vec![25u8; 15];

        let block_size: i32 =
            32 + read_name.len() as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(&200i32.to_le_bytes()).unwrap();
        writer.write_all(&[read_name.len() as u8]).unwrap();
        writer.write_all(&[60u8]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name).unwrap();
        for op in &cigar {
            writer.write_all(&op.to_le_bytes()).unwrap();
        }
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    }

    // Record 3: unmapped (no CIGAR, flag 0x4)
    {
        let read_name = b"unmapped\0";
        let l_seq: i32 = 10;
        let n_cigar_op: u16 = 0;
        let nibbles: Vec<u8> = vec![8; 10]; // all T
        let mut seq_bytes = Vec::new();
        for chunk in nibbles.chunks(2) {
            seq_bytes.push((chunk[0] << 4) | chunk[1]);
        }
        let qual_bytes: Vec<u8> = vec![20u8; 10];

        let block_size: i32 = 32 + read_name.len() as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap(); // unmapped refID
        writer.write_all(&(-1i32).to_le_bytes()).unwrap(); // unmapped pos
        writer.write_all(&[read_name.len() as u8]).unwrap();
        writer.write_all(&[0u8]).unwrap(); // mapq 0
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&4u16.to_le_bytes()).unwrap(); // flag 0x4 = unmapped
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name).unwrap();
        // no cigar ops
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    }

    writer.finish().unwrap();
}

/// BGZF-decompress an entire BAM file to raw bytes for comparison.
fn bgzf_decompress_all(path: &std::path::Path) -> Vec<u8> {
    let mut reader = noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap());
    let mut data = Vec::new();
    reader.read_to_end(&mut data).unwrap();
    data
}

/// Split a BGZF-decompressed BAM into its header block and one oracle [`Record`]
/// per alignment: `invariant` is every byte of the alignment record EXCEPT the
/// QUAL field, `quality` is QUAL.
///
/// Hand-parsed from the raw block rather than routed through `noodles` on purpose.
/// The oracle has to compare the bytes the archive actually reproduced; decoding
/// and re-serializing through a parser would compare the parser's normalization of
/// them instead. This file already hand-WRITES BAM records, so the layout
/// knowledge is not new here — and it keeps `noodles` out of the oracle crate.
fn bam_header_and_records(bam: &[u8]) -> (Vec<u8>, Vec<Record>) {
    fn i32_at(b: &[u8], o: usize) -> usize {
        i32::from_le_bytes(b[o..o + 4].try_into().unwrap()) as usize
    }

    assert_eq!(&bam[..4], b"BAM\x01", "not a BAM stream");
    let l_text = i32_at(bam, 4);
    let mut o = 8 + l_text;
    let n_ref = i32_at(bam, o);
    o += 4;
    for _ in 0..n_ref {
        let l_name = i32_at(bam, o);
        o += 4 + l_name + 4; // l_name, name, l_ref
    }
    let header = bam[..o].to_vec();

    let mut records = Vec::new();
    while o < bam.len() {
        let block_size = i32_at(bam, o);
        let block = &bam[o + 4..o + 4 + block_size];
        o += 4 + block_size;

        // Fixed 32-byte prefix, then read_name, cigar, seq, qual, aux.
        let l_read_name = block[8] as usize;
        let n_cigar_op = u16::from_le_bytes(block[12..14].try_into().unwrap()) as usize;
        let l_seq = i32_at(block, 16);
        let qual_start = 32 + l_read_name + 4 * n_cigar_op + l_seq.div_ceil(2);
        let qual_end = qual_start + l_seq;

        let mut invariant = block[..qual_start].to_vec();
        invariant.extend_from_slice(&block[qual_end..]);
        records.push(Record {
            invariant,
            quality: block[qual_start..qual_end].to_vec(),
            // BAM is a binary format with no line terminators. Empty on every record,
            // so the oracle's terminator comparison is a no-op here rather than a
            // silently-passing check on a value that does not exist.
            quality_terminator: Vec::new(),
        });
    }
    (header, records)
}

/// Assert a `--reduce-quality` round-trip: QUAL may change (but not in length),
/// and NOTHING else may — not the BAM header, not SEQ, CIGAR, QNAME or aux.
fn assert_lossy_quality_roundtrip(
    context: &str,
    input_bam: &std::path::Path,
    output_bam: &std::path::Path,
) {
    let (in_header, in_records) = bam_header_and_records(&bgzf_decompress_all(input_bam));
    let (out_header, out_records) = bam_header_and_records(&bgzf_decompress_all(output_bam));
    // The header carries no quality, so it owes byte-exactness even in lossy mode.
    assert_roundtrip(
        &format!("{context}: BAM header"),
        Fidelity::ByteExact,
        &in_header,
        &out_header,
    );
    assert_records_roundtrip(context, Fidelity::LossyQuality, &in_records, &out_records);
}

fn roundtrip(create_fn: impl Fn(&std::path::Path)) {
    roundtrip_named("bz lossless", create_fn);
}

/// [`roundtrip`] with the oracle context naming the case, so a failure inside a
/// loop over generated shapes says WHICH shape failed instead of just "bz lossless".
fn roundtrip_named(context: &str, create_fn: impl Fn(&std::path::Path)) {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();

    let input_bam = temp_path.join("input.bam");
    create_fn(&input_bam);

    let archive_path = temp_path.join("test.bz");
    let output_bam = temp_path.join("output.bam");

    // Compress
    bz_lib::compress(&CompressConfig {
        input: input_bam.clone(),
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: bz_lib::AdvancedOptions::default(),
    })
    .unwrap();

    assert!(archive_path.exists(), "Archive file was not created");

    // Decompress
    bz_lib::decompress(&DecompressConfig {
        input: archive_path,
        output: output_bam.clone(),
        working_dir: temp_path.to_path_buf(),
    })
    .unwrap();

    assert!(output_bam.exists(), "Output BAM was not created");

    // Compare BGZF-decompressed content through the shared oracle: bz lossless
    // owes every byte, and a mismatch must name the offset, not just "differ".
    assert_roundtrip(
        context,
        Fidelity::ByteExact,
        &bgzf_decompress_all(&input_bam),
        &bgzf_decompress_all(&output_bam),
    );
}

#[test]
fn test_roundtrip_small() {
    roundtrip(|p| create_test_bam(p, 10));
}

#[test]
fn test_roundtrip_medium() {
    roundtrip(|p| create_test_bam(p, 1000));
}

#[test]
fn test_roundtrip_empty() {
    roundtrip(|p| create_test_bam(p, 0));
}

#[test]
fn test_roundtrip_single_record() {
    roundtrip(|p| create_test_bam(p, 1));
}

#[test]
fn test_roundtrip_overlapping() {
    roundtrip(|p| create_overlapping_bam(p, 100));
}

#[test]
fn test_roundtrip_indels_and_unmapped() {
    roundtrip(create_indel_bam);
}

#[test]
fn test_roundtrip_inconsistent_md() {
    // Two overlapping reads whose MD tags disagree on the reference base at a
    // shared position must still round-trip byte-exact: the codec keeps the
    // conflicting read's MD verbatim rather than shipping an undecodable archive.
    roundtrip(create_inconsistent_md_bam);
}

#[test]
fn test_roundtrip_iupac_ambiguity_bases() {
    // SEQ with IUPAC ambiguity codes (M/R/S/V/W/Y/H/K/D/B) and '=' must
    // round-trip byte-exact, not collapse to N.
    roundtrip(create_iupac_bam);
}

#[test]
fn test_lossy_quality_reduction_roundtrips() {
    // Variant-aware quality reduction is lossy on quality but must still
    // round-trip self-consistently: decompress recomputes the per-chunk content
    // CRC over the reconstructed (reduced) records and errors on any mismatch, so
    // a successful decompress proves the reduced quality round-trips byte-exact
    // and that non-quality fields are untouched. (Size is data-dependent — the
    // win is on varied real-world quality, verified on chr20, not on the constant
    // synthetic quality here, where flattening can add entropy.)
    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    create_overlapping_bam(&input, 400);

    for scheme in [
        bz_lib::FlattenScheme::TwoBin {
            thresh: 20,
            low: 6,
            high: 40,
        },
        bz_lib::FlattenScheme::Coarse8,
        bz_lib::FlattenScheme::Single(40),
    ] {
        let lossy = p.join("lossy.bz");
        let advanced = bz_lib::AdvancedOptions {
            quality_reduction: Some(bz_lib::QualityReduction::level(2, scheme)),
            ..Default::default()
        };
        bz_lib::compress(&CompressConfig {
            input: input.clone(),
            output: lossy.clone(),
            working_dir: p.to_path_buf(),
            advanced,
        })
        .unwrap();

        // Decompress must succeed: the content CRC validates the reduced
        // round-trip. This is the core correctness gate.
        let out = p.join("out.bam");
        bz_lib::decompress(&DecompressConfig {
            input: lossy.clone(),
            output: out.clone(),
            working_dir: p.to_path_buf(),
        })
        .unwrap_or_else(|e| panic!("lossy decompress failed for {scheme:?}: {e}"));
        assert!(
            out.exists(),
            "lossy decompress produced no output for {scheme:?}"
        );
        // The content CRC proves self-consistency; it does NOT prove the archive
        // kept the non-quality fields. Declare the fidelity and check it.
        assert_lossy_quality_roundtrip(
            &format!("bz --reduce-quality {scheme:?}"),
            &input,
            &out,
        );
    }
}

#[test]
fn lossy_quality_reduction_roundtrips_on_the_bsc_quality_codec_too() {
    // `quality_compressor` picks the QUALITY CODEC (0 = fqzcomp, 1 = BSC). It is a
    // codec choice, so it must not change the reconstructed bytes at all -- which
    // makes the fqz path a ready-made oracle for the BSC path.
    //
    // Regression: with `--reduce-quality`, the per-chunk content CRC is computed
    // over the REDUCED quality, but the BSC path's `populate_qual_stream` rebuilt
    // the quality stream from `rec.qual_bytes()` -- the ORIGINAL quality. So the
    // archive stored unreduced quality while claiming a reduced CRC, and decode
    // rejected the archive it had just written. `test_lossy_quality_reduction_roundtrips`
    // never caught it because `..Default::default()` is quality_compressor = 0.
    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    create_overlapping_bam(&input, 400);

    for scheme in [
        bz_lib::FlattenScheme::TwoBin {
            thresh: 20,
            low: 6,
            high: 40,
        },
        bz_lib::FlattenScheme::Coarse8,
        bz_lib::FlattenScheme::Single(40),
    ] {
        let mut out_per_codec = Vec::new();
        for quality_compressor in [0u8, 1u8] {
            let archive = p.join(format!("q{quality_compressor}.bz"));
            bz_lib::compress(&CompressConfig {
                input: input.clone(),
                output: archive.clone(),
                working_dir: p.to_path_buf(),
                advanced: bz_lib::AdvancedOptions {
                    quality_reduction: Some(bz_lib::QualityReduction::level(2, scheme)),
                    quality_compressor,
                    ..Default::default()
                },
            })
            .unwrap();

            let out = p.join(format!("out_q{quality_compressor}.bam"));
            bz_lib::decompress(&DecompressConfig {
                input: archive,
                output: out.clone(),
                working_dir: p.to_path_buf(),
            })
            .unwrap_or_else(|e| {
                panic!("lossy decompress failed for {scheme:?} quality_compressor={quality_compressor}: {e}")
            });
            assert_lossy_quality_roundtrip(
                &format!("bz --reduce-quality {scheme:?}, quality_compressor={quality_compressor}"),
                &input,
                &out,
            );
            out_per_codec.push(bgzf_decompress_all(&out));
        }

        assert!(
            out_per_codec[0] == out_per_codec[1],
            "{scheme:?}: BSC quality codec reconstructed different bytes than fqz; \
             the quality codec must not change the output"
        );

        // Guard against the oracle going vacuous: the reduction must actually have
        // been applied, or the two codecs would agree simply by both being lossless.
        let lossless = p.join("lossless.bz");
        bz_lib::compress(&CompressConfig {
            input: input.clone(),
            output: lossless.clone(),
            working_dir: p.to_path_buf(),
            advanced: bz_lib::AdvancedOptions::default(),
        })
        .unwrap();
        let lossless_out = p.join("lossless.bam");
        bz_lib::decompress(&DecompressConfig {
            input: lossless,
            output: lossless_out.clone(),
            working_dir: p.to_path_buf(),
        })
        .unwrap();
        assert!(
            bgzf_decompress_all(&lossless_out) != out_per_codec[1],
            "{scheme:?}: reduced output equals the lossless output, so no reduction \
             was applied and the codec comparison proves nothing"
        );
    }
}

#[test]
fn test_compress_rejects_invalid_options_without_panicking() {
    // The public `bz_lib::compress` entry must validate options at the library
    // boundary: a zero `fqz_block_size` previously reached `.step_by(0)`
    // and panicked instead of returning a clean error.
    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    create_test_bam(&input, 10);

    let advanced = AdvancedOptions {
        fqz_block_size: 0,
        ..Default::default()
    };
    let err = bz_lib::compress(&CompressConfig {
        input,
        output: p.join("out.bz"),
        working_dir: p.to_path_buf(),
        advanced,
    })
    .expect_err("zero fqz_block_size must be rejected");
    assert!(
        err.to_string().contains("fqz_block_size"),
        "expected option-validation error, got: {err}"
    );
}

#[test]
fn test_roundtrip_paired_pnext_rnext() {
    // Exercises PNEXT/RNEXT mate-derivation (v10): mate-in-chunk pairs take the
    // derivable path, the final pair's wrong mate pointer takes the exception
    // path. Full byte-level BAM comparison proves both reconstruct exactly.
    roundtrip(|p| create_paired_bam(p, 50));
}

// --- Edge case tests ---

/// BAM with reads that have all-0xFF quality (unavailable quality).
fn create_bam_with_unavailable_quality(path: &std::path::Path) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    for i in 0i32..50 {
        let read_name = format!("q{:04}\0", i);
        let l_read_name = read_name.len() as u8;
        let l_seq: i32 = 10;
        let n_cigar_op: u16 = 1;
        let cigar_op: u32 = 10 << 4;
        let seq_bytes: Vec<u8> = vec![0x12, 0x48, 0x12, 0x48, 0x12];

        // All quality bytes are 0xFF (unavailable)
        let qual_bytes: Vec<u8> = vec![0xFF; 10];

        let block_size: i32 =
            32 + l_read_name as i32 + 4 * n_cigar_op as i32 + seq_bytes.len() as i32 + l_seq;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(&(i * 100).to_le_bytes()).unwrap();
        writer.write_all(&[l_read_name]).unwrap();
        writer.write_all(&[60u8]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name.as_bytes()).unwrap();
        writer.write_all(&cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
    }

    writer.finish().unwrap();
}

/// BAM with reads that have aux tags.
fn create_bam_with_aux_tags(path: &std::path::Path) {
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    for i in 0i32..100 {
        let read_name = format!("aux{:04}\0", i);
        let l_read_name = read_name.len() as u8;
        let l_seq: i32 = 10;
        let n_cigar_op: u16 = 1;
        let cigar_op: u32 = 10 << 4;
        let seq_bytes: Vec<u8> = vec![0x12, 0x48, 0x12, 0x48, 0x12];
        let qual_bytes: Vec<u8> = vec![30u8; 10];

        // Aux tags: NM:i:3 + MD:Z:5A4
        let mut aux_bytes = Vec::new();
        // NM tag (type 'C' = u8)
        aux_bytes.extend_from_slice(b"NM");
        aux_bytes.push(b'C'); // type = uint8
        aux_bytes.push(3u8); // value
        // MD tag (type 'Z' = string)
        aux_bytes.extend_from_slice(b"MD");
        aux_bytes.push(b'Z');
        aux_bytes.extend_from_slice(b"5A4\0");

        let block_size: i32 = 32
            + l_read_name as i32
            + 4 * n_cigar_op as i32
            + seq_bytes.len() as i32
            + l_seq
            + aux_bytes.len() as i32;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(&(i * 100).to_le_bytes()).unwrap();
        writer.write_all(&[l_read_name]).unwrap();
        writer.write_all(&[60u8]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&n_cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap();
        writer.write_all(&l_seq.to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap();
        writer.write_all(&0i32.to_le_bytes()).unwrap();
        writer.write_all(read_name.as_bytes()).unwrap();
        writer.write_all(&cigar_op.to_le_bytes()).unwrap();
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual_bytes).unwrap();
        writer.write_all(&aux_bytes).unwrap();
    }

    writer.finish().unwrap();
}

#[test]
fn test_roundtrip_unavailable_quality() {
    // Tests the BSC fallback path (fqz is skipped when 0xFF is present)
    roundtrip(create_bam_with_unavailable_quality);
}

#[test]
fn test_roundtrip_with_aux_tags() {
    roundtrip(create_bam_with_aux_tags);
}

#[test]
fn test_roundtrip_bsc_quality_compressor() {
    // Test with quality_compressor=1 (BSC instead of fqz)
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 100);

    let archive_path = temp_path.join("test.bz");
    let output_bam = temp_path.join("output.bam");

    let opts = AdvancedOptions {
        quality_compressor: 1, // BSC for quality
        ..Default::default()
    };

    bz_lib::compress(&CompressConfig {
        input: input_bam.clone(),
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: opts,
    })
    .unwrap();

    bz_lib::decompress(&DecompressConfig {
        input: archive_path,
        output: output_bam.clone(),
        working_dir: temp_path.to_path_buf(),
    })
    .unwrap();

    let original = bgzf_decompress_all(&input_bam);
    let roundtripped = bgzf_decompress_all(&output_bam);
    assert_eq!(original, roundtripped);
}

#[test]
fn test_corrupt_archive_magic() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 10);

    let archive_path = temp_path.join("test.bz");
    let output_bam = temp_path.join("output.bam");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    // Corrupt the magic bytes
    let mut data = std::fs::read(&archive_path).unwrap();
    data[0] = b'X';
    std::fs::write(&archive_path, &data).unwrap();

    let result = bz_lib::decompress(&DecompressConfig {
        input: archive_path,
        output: output_bam,
        working_dir: temp_path.to_path_buf(),
    });

    assert!(result.is_err(), "Should fail on corrupt magic");
    let err_msg = format!("{}", result.unwrap_err());
    assert!(
        err_msg.contains("invalid magic"),
        "Error should mention invalid magic: {err_msg}"
    );
}

#[test]
fn test_truncated_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 100);

    let archive_path = temp_path.join("test.bz");
    let output_bam = temp_path.join("output.bam");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    // Truncate to half the size
    let data = std::fs::read(&archive_path).unwrap();
    std::fs::write(&archive_path, &data[..data.len() / 2]).unwrap();

    let result = bz_lib::decompress(&DecompressConfig {
        input: archive_path,
        output: output_bam,
        working_dir: temp_path.to_path_buf(),
    });

    assert!(result.is_err(), "Should fail on truncated archive");
}

#[test]
fn test_config_validation() {
    let mut opts = AdvancedOptions::default();

    // Valid config should pass
    assert!(opts.validate().is_ok());

    // Invalid chunk_size
    opts.chunk_size = 0;
    assert!(opts.validate().is_err());
    opts.chunk_size = 2_500_000;

    // Invalid quality_compressor
    opts.quality_compressor = 5;
    assert!(opts.validate().is_err());
}

// --- Verify tests ---

#[test]
fn test_verify_valid_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 100);

    let archive_path = temp_path.join("test.bz");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    let result = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    })
    .unwrap();

    assert_eq!(result.num_records, 100);
    assert!(
        result.crc32 != 0,
        "CRC32 should be non-zero for non-empty archive"
    );
    assert!(result.total_bytes > 0);
    assert!(result.elapsed_secs >= 0.0);
}

#[test]
fn test_verify_paired_bam_with_derived_mate_fields() {
    // v10 PNEXT/RNEXT derivation omits next_ref_id (stream 6) and next_pos
    // (stream 7) for in-chunk mates, so those streams are NOT num_records × 4.
    // The structural validator must account for the next_derivable bitmap rather
    // than rigidly expecting fixed-width streams (the roundtrip already proves the
    // data is intact; verify must not false-positive on it).
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_paired_bam(&input_bam, 50);

    let archive_path = temp_path.join("test.bz");
    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    let result = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    });
    assert!(
        result.is_ok(),
        "verify must accept a paired archive with derived mate fields: {:?}",
        result.err()
    );
    assert_eq!(result.unwrap().num_records, 100);
}

#[test]
fn test_verify_consistent_crc() {
    // Verify twice → same CRC32
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_overlapping_bam(&input_bam, 200);

    let archive_path = temp_path.join("test.bz");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    let result1 = bz_lib::verify(&VerifyConfig {
        input: archive_path.clone(),
        fast: false,
    })
    .unwrap();

    let result2 = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    })
    .unwrap();

    assert_eq!(
        result1.crc32, result2.crc32,
        "CRC32 should be deterministic"
    );
    assert_eq!(result1.num_records, result2.num_records);
    assert_eq!(result1.total_bytes, result2.total_bytes);
}

#[test]
fn test_verify_corrupted_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 100);

    let archive_path = temp_path.join("test.bz");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    // Corrupt bytes in the middle of the compressed data
    let mut data = std::fs::read(&archive_path).unwrap();
    let mid = data.len() / 2;
    for i in mid..std::cmp::min(mid + 16, data.len()) {
        data[i] ^= 0xFF;
    }
    std::fs::write(&archive_path, &data).unwrap();

    let result = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    });

    assert!(result.is_err(), "Verify should fail on corrupted archive");
}

#[test]
fn test_verify_truncated_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 100);

    let archive_path = temp_path.join("test.bz");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    // Truncate to half
    let data = std::fs::read(&archive_path).unwrap();
    std::fs::write(&archive_path, &data[..data.len() / 2]).unwrap();

    let result = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    });

    assert!(result.is_err(), "Verify should fail on truncated archive");
}

#[test]
fn test_verify_empty_archive() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 0);

    let archive_path = temp_path.join("test.bz");

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    let result = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    })
    .unwrap();

    assert_eq!(result.num_records, 0);
}

#[test]
fn test_verify_bsc_quality_compressor() {
    // Verify an archive compressed with BSC quality (not fqz)
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();
    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 100);

    let archive_path = temp_path.join("test.bz");

    let opts = AdvancedOptions {
        quality_compressor: 1, // BSC quality
        ..Default::default()
    };

    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: opts,
    })
    .unwrap();

    let result = bz_lib::verify(&VerifyConfig {
        input: archive_path,
        fast: false,
    })
    .unwrap();

    assert_eq!(result.num_records, 100);
    assert!(result.crc32 != 0);
}

/// Decompression must detect a content-fidelity mismatch: the per-chunk
/// content CRC is computed over the original records at compress time and
/// recomputed over the reconstructed records at decompress time. Corrupting the
/// stored content CRC (without touching the compressed payloads or their own
/// CRC) must cause decompression to fail rather than silently emit a BAM that
/// doesn't match the source.
#[test]
fn test_decompress_detects_content_hash_mismatch() {
    let temp_dir = TempDir::new().unwrap();
    let temp_path = temp_dir.path();

    let input_bam = temp_path.join("input.bam");
    create_test_bam(&input_bam, 5);

    let archive_path = temp_path.join("test.bz");
    bz_lib::compress(&CompressConfig {
        input: input_bam,
        output: archive_path.clone(),
        working_dir: temp_path.to_path_buf(),
        advanced: AdvancedOptions::default(),
    })
    .unwrap();

    // Archive header is 21 bytes + compressed SAM header: magic(2) + version(1) +
    // reserved(1) + flags(1) + num_records(8) + num_chunks(4) + sam_len(4), so the
    // SAM-length field is at bytes 17..21. The first chunk header follows; its
    // content_crc32 sits at offset num_records(4) + chunk_flags(1) + crc32(4) = +9.
    let mut bytes = std::fs::read(&archive_path).unwrap();
    let sam_len = u32::from_le_bytes(bytes[17..21].try_into().unwrap()) as usize;
    let content_crc_off = 21 + sam_len + 9;
    bytes[content_crc_off] ^= 0xFF;
    std::fs::write(&archive_path, &bytes).unwrap();

    let output_bam = temp_path.join("output.bam");
    let result = bz_lib::decompress(&DecompressConfig {
        input: archive_path,
        output: output_bam,
        working_dir: temp_path.to_path_buf(),
    });
    assert!(
        result.is_err(),
        "decompress must reject a content-hash mismatch"
    );
}

// --- NUMA decode-sharding surface (read_bz_chunk_layout / decode_chunk_range) ---

/// Inflate a whole BGZF/BAM file to its uncompressed bytes (magic + header + all
/// records). Robust to BGZF block reframing: two BAMs with identical records but
/// different block boundaries inflate to identical bytes.
fn inflate_bam(path: &std::path::Path) -> Vec<u8> {
    let mut r = noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap());
    let mut buf = Vec::new();
    r.read_to_end(&mut buf).unwrap();
    buf
}

#[test]
fn test_numa_decode_chunk_range_layout_and_assembly() {
    // The fixed 28-byte BGZF EOF marker noodles' `finish()` appends. The NUMA driver
    // strips it from every part except the last so the parts concatenate into one
    // valid BAM; the test mirrors that here.
    const BGZF_EOF_LEN: usize = 28;

    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    // bz's level presets override any explicit chunk_size (smallest = level 1 @ 500K
    // records/chunk), so force multiple chunks with > 500K records at level 1.
    create_test_bam(&input, 600_000);

    let archive = p.join("a.bz");
    bz_lib::compress(&CompressConfig {
        input: input.clone(),
        output: archive.clone(),
        working_dir: p.to_path_buf(),
        advanced: AdvancedOptions {
            level: 1,
            ..Default::default()
        },
    })
    .unwrap();

    // Layout pre-scan: counts sum to the total, offsets strictly increase.
    let layout = bz_lib::compression::read_bz_chunk_layout(&archive).unwrap();
    assert!(layout.num_chunks >= 2, "need multiple chunks to test ranges");
    assert_eq!(layout.per_chunk_reads.len(), layout.num_chunks as usize);
    assert_eq!(layout.chunk_offsets.len(), layout.num_chunks as usize);
    assert_eq!(layout.per_chunk_reads.iter().sum::<u64>(), layout.num_records);
    assert_eq!(layout.num_records, 600_000);
    assert!(
        layout.chunk_offsets.windows(2).all(|w| w[1] > w[0]),
        "chunk offsets must strictly increase"
    );

    // Reference: the full in-process decode.
    let full = p.join("full.bam");
    bz_lib::decompress(&DecompressConfig {
        input: archive.clone(),
        output: full.clone(),
        working_dir: p.to_path_buf(),
    })
    .unwrap();
    let full_bytes = inflate_bam(&full);

    // Two-way split: part A (header + chunks [0,k)), part B (chunks [k,N), no header).
    // Strip A's trailing BGZF EOF marker, concatenate → one valid BAM that must
    // inflate to the same bytes as the full decode (exactly what the NUMA driver does).
    let k = layout.num_chunks / 2;
    let part_a = p.join("a.part");
    let part_b = p.join("b.part");
    let na = bz_lib::compression::decode_chunk_range(&archive, 0, k, 4, &part_a).unwrap();
    let nb = bz_lib::compression::decode_chunk_range(&archive, k, layout.num_chunks, 4, &part_b).unwrap();
    assert_eq!(na + nb, 600_000, "split ranges must cover every record");

    let mut a_bytes = std::fs::read(&part_a).unwrap();
    assert!(a_bytes.len() >= BGZF_EOF_LEN);
    a_bytes.truncate(a_bytes.len() - BGZF_EOF_LEN); // strip A's EOF marker
    let b_bytes = std::fs::read(&part_b).unwrap();
    let assembled = p.join("assembled.bam");
    {
        let mut out = std::fs::File::create(&assembled).unwrap();
        out.write_all(&a_bytes).unwrap();
        out.write_all(&b_bytes).unwrap();
    }
    assert_eq!(
        inflate_bam(&assembled),
        full_bytes,
        "EOF-stripped concatenation of range parts != full decode"
    );
}

#[test]
fn test_decode_chunk_range_rejects_bad_range() {
    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    create_test_bam(&input, 50);
    let archive = p.join("a.bz");
    bz_lib::compress(&CompressConfig {
        input,
        output: archive.clone(),
        working_dir: p.to_path_buf(),
        advanced: AdvancedOptions {
            chunk_size: 10,
            ..Default::default()
        },
    })
    .unwrap();
    let layout = bz_lib::compression::read_bz_chunk_layout(&archive).unwrap();
    let out = p.join("o.bam");
    assert!(
        bz_lib::compression::decode_chunk_range(&archive, 2, 2, 2, &out).is_err(),
        "start >= end must error"
    );
    assert!(
        bz_lib::compression::decode_chunk_range(&archive, 0, layout.num_chunks + 1, 2, &out).is_err(),
        "end past num_chunks must error"
    );
}

/// NUMA compress-sharding oracle: splitting a BAM into contiguous chunk ranges,
/// compressing each range independently (header in part 0 only), and concatenating
/// the parts must reproduce the single-process archive BYTE-FOR-BYTE. This proves
/// (a) `compress_one_chunk`'s output is independent of where a worker starts
/// (chunk bytes depend only on the chunk's records), and (b) the part layout +
/// pure-concat assembly is correct. A 3-way split also exercises a middle part
/// (chunks-only, not the last range).
#[test]
fn test_numa_compress_chunk_range_byte_identical() {
    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    // bz level presets override explicit chunk_size (level 1 = 500K/chunk), so
    // > 500K records guarantees multiple chunks.
    create_test_bam(&input, 600_000);

    let make_config = |out: &std::path::Path| CompressConfig {
        input: input.clone(),
        output: out.to_path_buf(),
        working_dir: p.to_path_buf(),
        advanced: AdvancedOptions {
            level: 1,
            ..Default::default()
        },
    };

    // Reference: single-process compress.
    let full = p.join("full.bz");
    bz_lib::compress(&make_config(&full)).unwrap();
    let full_bytes = std::fs::read(&full).unwrap();

    // Prescan: one virtual-offset per chunk, counts sum to the total.
    let cfg = make_config(&full);
    let layout = bz_lib::compression::read_bam_compress_layout(&input, &cfg).unwrap();
    assert_eq!(layout.num_records, 600_000);
    assert!(layout.num_chunks >= 2, "need multiple chunks to test ranges");
    assert_eq!(
        layout.chunk_start_vpos.len(),
        layout.num_chunks as usize,
        "one start offset per chunk"
    );

    // 2-way split: part 0 = header + chunks [0, k); part 1 = chunks [k, N) (no
    // header). This covers both code paths — the header-carrying first part and a
    // headerless, seeked, budget-bounded later part (identical path for any
    // interior or final range).
    let n = layout.num_chunks;
    let k = n / 2;
    assert!(0 < k && k < n, "split point must be interior");

    let bounds = [(0u32, k), (k, n)];
    let mut total = 0u64;
    let mut part_paths = Vec::new();
    for (i, &(a, b)) in bounds.iter().enumerate() {
        let part = p.join(format!("part{i}.bz"));
        let expected_records: u64 =
            layout.per_chunk_reads[a as usize..b as usize].iter().sum();
        let written = bz_lib::compression::compress_chunk_range(
            &input,
            a,
            b,
            layout.chunk_start_vpos[a as usize],
            layout.num_records,
            layout.num_chunks,
            expected_records,
            &cfg,
            &part,
        )
        .unwrap();
        total += written;
        part_paths.push(part);
    }
    assert_eq!(total, 600_000, "split ranges must cover every record exactly once");

    // Pure concat: part 0 carries the global header (with the WHOLE-archive
    // totals), later parts are headerless chunk streams — exactly what the driver
    // does. Result must equal the single-process archive byte-for-byte.
    let assembled = p.join("assembled.bz");
    {
        let mut out = std::fs::File::create(&assembled).unwrap();
        for part in &part_paths {
            out.write_all(&std::fs::read(part).unwrap()).unwrap();
        }
    }
    let assembled_bytes = std::fs::read(&assembled).unwrap();
    assert_eq!(
        assembled_bytes.len(),
        full_bytes.len(),
        "assembled archive size != single-process archive size"
    );
    assert_eq!(
        assembled_bytes, full_bytes,
        "concatenated range parts != single-process archive (chunk bytes are not \
         position-independent, or the part layout is wrong)"
    );

    // Sanity: the assembled archive decodes without error (byte-identity already
    // implies this, but exercise the round-trip explicitly).
    let back = p.join("back.bam");
    bz_lib::decompress(&DecompressConfig {
        input: assembled.clone(),
        output: back.clone(),
        working_dir: p.to_path_buf(),
    })
    .unwrap();
    assert!(
        std::fs::metadata(&back).unwrap().len() > 0,
        "decoded BAM is empty"
    );
}

/// `compress_chunk_range` rejects an empty/inverted chunk range, and bails (no
/// output) when the records it compresses disagree with the prescan's
/// `expected_records` — the defensive guard against a chunk-size divergence
/// silently dropping or duplicating records.
#[test]
fn test_compress_chunk_range_rejects_empty_range() {
    let temp = TempDir::new().unwrap();
    let p = temp.path();
    let input = p.join("in.bam");
    create_test_bam(&input, 1_000);
    let cfg = CompressConfig {
        input: input.clone(),
        output: p.join("unused.bz"),
        working_dir: p.to_path_buf(),
        advanced: AdvancedOptions {
            level: 1,
            ..Default::default()
        },
    };
    let part = p.join("part.bz");
    // Empty/inverted ranges error before any work.
    assert!(
        bz_lib::compression::compress_chunk_range(&input, 2, 2, 0, 1_000, 4, 0, &cfg, &part)
            .is_err(),
        "empty range [2,2) must error"
    );
    assert!(
        bz_lib::compression::compress_chunk_range(&input, 3, 1, 0, 1_000, 4, 0, &cfg, &part)
            .is_err(),
        "inverted range [3,1) must error"
    );
    // A valid single-chunk range (1000 records at level 1) compresses fine when
    // expected_records matches, and BAILS when it does not (the drift guard).
    let layout = bz_lib::compression::read_bam_compress_layout(&input, &cfg).unwrap();
    assert_eq!(layout.num_chunks, 1);
    assert_eq!(layout.num_records, 1_000);
    let vpos0 = layout.chunk_start_vpos[0];
    assert!(
        bz_lib::compression::compress_chunk_range(
            &input, 0, 1, vpos0, 1_000, 1, 1_000, &cfg, &part
        )
        .is_ok(),
        "correct expected_records must succeed"
    );
    let bad_part = p.join("bad.bz");
    assert!(
        bz_lib::compression::compress_chunk_range(
            &input, 0, 1, vpos0, 1_000, 1, 999, &cfg, &bad_part
        )
        .is_err(),
        "wrong expected_records (999 vs 1000) must bail"
    );
    assert!(
        !bad_part.exists(),
        "a bailed compress_chunk_range must leave NO output (atomic temp discarded)"
    );
}

// ---------------------------------------------------------------------------
// Generated BAM shapes — the ones that have actually bitten this project
// ---------------------------------------------------------------------------
//
// Every `create_*_bam` above is one hand-written file pinning one situation. The
// table below instead ENUMERATES the dimensions that produced real, reproduced
// data-loss bugs here and builds a BAM per combination, each asserted through the
// shared oracle at `Fidelity::ByteExact` (bz lossless owes every byte):
//
// * **QNAME at the 254-character ceiling** — `l_read_name` COUNTS the NUL, so a
//   legal 254-char QNAME is 255 bytes and a `> 254` gate rejected it.
// * **`SEQ = *` (zero-length reads)** — fqzcomp returns NULL for a zero-length
//   read, which used to abort the compress of any `bwa -a` / `minimap2` output.
// * **150 kb reads** — decode used to cap a stream at `num_records * 64 KiB`
//   with no encode twin, making ONT/HiFi archives undecodable.
// * **a wide length spread inside one file** — 1 base next to 5000.
// * **0xFF ("quality unavailable")** — a SINGLE such byte flips a whole chunk
//   from fqz to BSC, and 0xFF cannot be recovered from `qualities_ascii`.
// * **Phred above 93** — `Phred + 33` is then a non-printable byte in the output
//   QUAL and every CRC still passes, so only a byte comparison can see it.
//
// Why this is a hand-rolled seeded loop and not a proptest: bz-lib has no
// `proptest` dev-dependency and must not gain one (no new third-party crate may
// reach qz-lib, bz-lib, qz-cli or bz-cli, dev-dependencies included), so the
// breadth comes from a fixed table of shapes plus a 12-line xorshift. qz-lib
// already dev-depends on `proptest`, so its generator is a real property test —
// the same shapes, a different mechanism, for that reason alone.
//
// NOT covered here, deliberately: crossing a chunk boundary. bz's level presets
// overwrite any explicit `chunk_size` (the smallest, level 1, is 500_000 records
// per chunk), so a multi-chunk case costs > 500k records — which the two NUMA
// tests above already pay for. Adding that cost to every generated shape would
// blow this file's runtime budget for no new shape.

/// Deterministic xorshift64*, so one seed expands into every read's length,
/// bases and quality symbols. Duplicated from the qz test file on purpose: the
/// two are separate integration-test binaries with no shared module, and the
/// alternative — putting a generator into the `roundtrip-oracle` crate — would
/// make the oracle depend on what it is supposed to be judging.
struct ShapeRng(u64);

impl ShapeRng {
    fn new(seed: u64) -> Self {
        // 0 is a fixed point of xorshift; any other state is fine.
        Self(seed | 1)
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// A value in `0..n`. `n` must be non-zero.
    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

/// How the reads in a generated BAM are sized.
#[derive(Clone, Copy, Debug)]
enum Lengths {
    /// Every read the same length.
    Const(usize),
    /// 1 base next to 5000 — far apart within one file.
    Spread,
    /// Every fifth read is `SEQ = *`.
    WithEmpty,
    /// Every read is `SEQ = *`.
    AllEmpty,
    /// One 150 kb read among 100 bp ones.
    WithLong,
    /// Empty, long and spread all in the same file.
    Mixed,
}

/// How the QUAL bytes of a generated BAM are filled. BAM QUAL is raw Phred, not
/// `Phred + 33`, and 0xFF means "unavailable" for the WHOLE record.
#[derive(Clone, Copy, Debug)]
enum Quality {
    /// One constant Phred value.
    Phred(u8),
    /// Phred 0..=93 — the range that stays printable as `Phred + 33`.
    Varied,
    /// Phred 94..=253 — `Phred + 33` is a non-printable byte in the output QUAL.
    AbovePhred93,
    /// Every record 0xFF.
    Unavailable,
    /// Exactly ONE record 0xFF: enough to flip the whole chunk's quality codec.
    OneUnavailable,
    /// 0xFF, above-93 and ordinary records in the same chunk.
    Mixed,
}

/// How long the QNAMEs of a generated BAM are.
#[derive(Clone, Copy, Debug)]
enum QNames {
    /// `read000000`-style, like every other fixture in this file.
    Short,
    /// Every QNAME 254 characters — 255 bytes with the NUL `l_read_name` counts.
    Max,
    /// 254-character QNAMEs interleaved with 1-character ones.
    MixedShortAndMax,
}

/// One generated BAM's shape.
#[derive(Clone, Copy, Debug)]
struct BamShape {
    /// Names the case in the oracle's failure message.
    name: &'static str,
    seed: u64,
    records: usize,
    lengths: Lengths,
    quality: Quality,
    qnames: QNames,
}

/// The SAM maximum QNAME length in CHARACTERS; `l_read_name` counts one more for
/// the NUL, so these records carry a 255-byte name field.
const MAX_QNAME_CHARS: usize = 254;

/// BAM packs SEQ as 4-bit codes: A=1, C=2, G=4, T=8, N=15. Runs of one code give
/// both homopolymers and the N runs that real unplaced reads are full of.
const BAM_SEQ_NIBBLES: [u8; 5] = [1, 2, 4, 8, 15];

const GENERATED_BAM_SHAPES: &[BamShape] = &[
    BamShape {
        name: "acgt-const-100bp",
        seed: 1,
        records: 40,
        lengths: Lengths::Const(100),
        quality: Quality::Phred(30),
        qnames: QNames::Short,
    },
    BamShape {
        name: "qname-at-the-254-char-ceiling",
        seed: 2,
        records: 24,
        lengths: Lengths::Const(100),
        quality: Quality::Phred(30),
        qnames: QNames::Max,
    },
    BamShape {
        name: "qname-1-char-to-254-char-mix",
        seed: 3,
        records: 24,
        lengths: Lengths::Const(60),
        quality: Quality::Varied,
        qnames: QNames::MixedShortAndMax,
    },
    BamShape {
        name: "seq-star-every-fifth-read",
        seed: 4,
        records: 30,
        lengths: Lengths::WithEmpty,
        quality: Quality::Phred(30),
        qnames: QNames::Short,
    },
    BamShape {
        name: "seq-star-every-read",
        seed: 5,
        records: 20,
        lengths: Lengths::AllEmpty,
        quality: Quality::Phred(30),
        qnames: QNames::Short,
    },
    BamShape {
        name: "one-150kb-read-among-100bp-ones",
        seed: 6,
        records: 12,
        lengths: Lengths::WithLong,
        quality: Quality::Varied,
        qnames: QNames::Short,
    },
    BamShape {
        name: "length-spread-1bp-to-kilobases",
        seed: 7,
        records: 24,
        lengths: Lengths::Spread,
        quality: Quality::Varied,
        qnames: QNames::Short,
    },
    BamShape {
        name: "quality-unavailable-0xff-one-read",
        seed: 8,
        records: 24,
        lengths: Lengths::Const(100),
        quality: Quality::OneUnavailable,
        qnames: QNames::Short,
    },
    BamShape {
        name: "quality-unavailable-0xff-every-read",
        seed: 9,
        records: 24,
        lengths: Lengths::Const(100),
        quality: Quality::Unavailable,
        qnames: QNames::Short,
    },
    BamShape {
        name: "quality-above-phred-93",
        seed: 10,
        records: 24,
        lengths: Lengths::Const(100),
        quality: Quality::AbovePhred93,
        qnames: QNames::Short,
    },
    BamShape {
        name: "quality-varied-phred-0-93",
        seed: 11,
        records: 24,
        lengths: Lengths::Const(151),
        quality: Quality::Varied,
        qnames: QNames::Short,
    },
    BamShape {
        name: "everything-at-once",
        seed: 12,
        records: 32,
        lengths: Lengths::Mixed,
        quality: Quality::Mixed,
        qnames: QNames::MixedShortAndMax,
    },
];

/// `l_seq` for record `i` of `shape`.
fn generated_read_length(rng: &mut ShapeRng, shape: BamShape, i: usize) -> usize {
    match shape.lengths {
        Lengths::Const(n) => n,
        // Record 0 is pinned to a single base so the spread really does put 1 next
        // to ~5000 rather than whatever the seed happened to draw.
        Lengths::Spread => {
            if i == 0 {
                1
            } else {
                1 + rng.below(5_000)
            }
        }
        Lengths::WithEmpty => {
            if i.is_multiple_of(5) {
                0
            } else {
                100
            }
        }
        Lengths::AllEmpty => 0,
        // 150 kb is ONT/HiFi scale: the length that made archives undecodable
        // when decode capped a stream at `num_records * 64 KiB`.
        Lengths::WithLong => {
            if i + 1 == shape.records {
                150_000
            } else {
                100
            }
        }
        Lengths::Mixed => {
            if i.is_multiple_of(7) {
                0
            } else if i + 1 == shape.records {
                60_000
            } else {
                1 + rng.below(5_000)
            }
        }
    }
}

/// The QUAL bytes for record `i` of `shape`.
fn generated_qualities(rng: &mut ShapeRng, shape: BamShape, i: usize, l_seq: usize) -> Vec<u8> {
    // 0xFF is a WHOLE-RECORD property in BAM ("quality unavailable"), never a
    // per-base one, so the choice is resolved per record before any byte is filled.
    let kind = match shape.quality {
        Quality::OneUnavailable => {
            if i == shape.records / 2 {
                Quality::Unavailable
            } else {
                Quality::Phred(30)
            }
        }
        Quality::Mixed => match i % 4 {
            0 => Quality::Unavailable,
            1 => Quality::AbovePhred93,
            _ => Quality::Varied,
        },
        resolved => resolved,
    };
    match kind {
        Quality::Phred(p) => vec![p; l_seq],
        Quality::Varied => (0..l_seq).map(|_| rng.below(94) as u8).collect(),
        Quality::AbovePhred93 => (0..l_seq).map(|_| 94 + rng.below(160) as u8).collect(),
        Quality::Unavailable => vec![0xFF; l_seq],
        Quality::OneUnavailable | Quality::Mixed => {
            unreachable!("both are resolved to a concrete kind above")
        }
    }
}

/// The QNAME for record `i` of `shape`, INCLUDING its NUL terminator.
fn generated_qname(shape: BamShape, i: usize) -> Vec<u8> {
    let chars = match shape.qnames {
        QNames::Short => return format!("read{i:06}\0").into_bytes(),
        QNames::Max => MAX_QNAME_CHARS,
        QNames::MixedShortAndMax => {
            if i.is_multiple_of(3) {
                MAX_QNAME_CHARS
            } else {
                1 + i % 20
            }
        }
    };
    let mut name = format!("read{i:06}").into_bytes();
    name.truncate(chars);
    while name.len() < chars {
        name.push(b'x');
    }
    name.push(0);
    name
}

/// Write the BAM described by `shape`.
///
/// Hand-written like every other `create_*_bam` in this file, for the same
/// reason: the test has to put exact bytes on disk, including the ones a BAM
/// writer library would normalize away.
fn write_generated_bam(path: &std::path::Path, shape: BamShape) {
    let mut rng = ShapeRng::new(shape.seed);
    let mut writer = noodles::bgzf::io::Writer::new(std::fs::File::create(path).unwrap());

    writer.write_all(b"BAM\x01").unwrap();
    let header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:248956422\n";
    writer
        .write_all(&(header.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(header).unwrap();
    writer.write_all(&1i32.to_le_bytes()).unwrap();
    let ref_name = b"chr1\0";
    writer
        .write_all(&(ref_name.len() as i32).to_le_bytes())
        .unwrap();
    writer.write_all(ref_name).unwrap();
    writer.write_all(&248956422i32.to_le_bytes()).unwrap();

    for i in 0..shape.records {
        let l_seq = generated_read_length(&mut rng, shape, i);

        // SEQ as 4-bit codes in runs, then packed two per byte, high nibble first;
        // an odd length pads the low nibble of the last byte with 0.
        let mut nibbles = Vec::with_capacity(l_seq);
        while nibbles.len() < l_seq {
            let code = BAM_SEQ_NIBBLES[rng.below(BAM_SEQ_NIBBLES.len())];
            let run = (1 + rng.below(16)).min(l_seq - nibbles.len());
            nibbles.extend(std::iter::repeat_n(code, run));
        }
        let mut seq_bytes = Vec::with_capacity(l_seq.div_ceil(2));
        for pair in nibbles.chunks(2) {
            seq_bytes.push((pair[0] << 4) | pair.get(1).copied().unwrap_or(0));
        }

        let qual = generated_qualities(&mut rng, shape, i, l_seq);
        let read_name = generated_qname(shape, i);

        // A CIGAR whose query length disagrees with `l_seq` is refused by the
        // encoder (it used to be silently truncated), so a mapped read gets
        // exactly `{l_seq}M`. A zero-length read is written unmapped with no
        // CIGAR — the `SEQ = *` shape `bwa -a` and `minimap2` emit.
        let unmapped = l_seq == 0;
        let cigar: Vec<u32> = if unmapped {
            Vec::new()
        } else {
            vec![(l_seq as u32) << 4]
        };

        let block_size: i32 = 32
            + read_name.len() as i32
            + 4 * cigar.len() as i32
            + seq_bytes.len() as i32
            + qual.len() as i32;

        writer.write_all(&block_size.to_le_bytes()).unwrap();
        writer
            .write_all(&(if unmapped { -1i32 } else { 0 }).to_le_bytes())
            .unwrap();
        writer
            .write_all(&(if unmapped { -1i32 } else { i as i32 * 200 }).to_le_bytes())
            .unwrap();
        writer.write_all(&[read_name.len() as u8]).unwrap();
        writer.write_all(&[if unmapped { 0u8 } else { 60 }]).unwrap();
        writer.write_all(&0u16.to_le_bytes()).unwrap(); // bin
        writer
            .write_all(&(cigar.len() as u16).to_le_bytes())
            .unwrap();
        writer
            .write_all(&(if unmapped { 4u16 } else { 0 }).to_le_bytes())
            .unwrap();
        writer.write_all(&(l_seq as i32).to_le_bytes()).unwrap();
        writer.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_refID
        writer.write_all(&(-1i32).to_le_bytes()).unwrap(); // next_pos
        writer.write_all(&0i32.to_le_bytes()).unwrap(); // tlen
        writer.write_all(&read_name).unwrap();
        for op in &cigar {
            writer.write_all(&op.to_le_bytes()).unwrap();
        }
        writer.write_all(&seq_bytes).unwrap();
        writer.write_all(&qual).unwrap();
        // No aux tags: `create_bam_with_aux_tags` above owns that dimension.
    }

    writer.finish().unwrap();
}

#[test]
fn generated_bam_shapes_round_trip_byte_exact() {
    for &shape in GENERATED_BAM_SHAPES {
        roundtrip_named(
            &format!("bz lossless, generated shape {}", shape.name),
            |path| write_generated_bam(path, shape),
        );
    }
}
