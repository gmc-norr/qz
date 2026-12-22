use crate::compression::streams::NUM_STREAMS;
use crate::limits::MAX_COMPRESSED_SAM_HEADER_BYTES;
use anyhow::Result;
use std::io::{Read, Write};

/// Directory to place an output's sibling temp file in: the output's parent, or
/// the current directory when the path has no parent component. Used so atomic
/// temp files land on the same filesystem as the final output (rename must be
/// intra-filesystem).
pub(crate) fn output_parent(path: &std::path::Path) -> &std::path::Path {
    match path.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent,
        _ => std::path::Path::new("."),
    }
}

pub const ARCHIVE_MAGIC: [u8; 2] = *b"BZ";
// v7: fqz v2 context (drop base, full prev_q2).
// v8: MD:Z derivation — MD stripped from aux, regenerated on decode from the
// consensus + an exception map (3 new streams).
// v9: MC:Z + TLEN mate-derivation (3 more streams; tlen stream holds only
// non-derivable values). Older archives aren't decodable — re-compress.
// v10: PNEXT/RNEXT mate-derivation (1 more stream, next_derivable bitmap;
// next_pos/next_ref_id streams hold only non-derivable values).
// v11: NM:i derivation (3 more streams: nm_present bitmap, nm_index, nm_type);
// NM = MD-substitutions + CIGAR(I+D), regenerated from the recovered reference.
// v12: quality codec switched to htscodecs fqzcomp on raw Phred, with
// reverse-strand reads reoriented to sequencing-cycle order (reversed back on
// decode via the FLAG stream). ~-3% smaller archives on full-resolution WGS.
// v13: zstd backend removed — the two per-archive compressor-selector bytes
// (alignment_compressor/aux_compressor) were dropped from the header, so the
// v13 body layout is incompatible with v12. The reader rejects any version !=
// ARCHIVE_VERSION, so old v12 archives fail with a clear version error rather
// than silently misparsing the shorter header (re-compress them with current bz).
pub const ARCHIVE_VERSION: u8 = 14;

/// Flags for the archive header.
pub const FLAG_CONSENSUS_DELTA: u8 = 0x01;
/// Archive-level flag: quality was lossily reduced (variant-aware reduction).
/// Informational — decode emits the stored (reduced) quality regardless.
pub const FLAG_QUALITY_LOSSY: u8 = 0x02;

/// Archive header (global, written once).
pub struct ArchiveHeader {
    pub flags: u8,
    pub num_records: u64,
    pub num_chunks: u32,
    pub sam_header_compressed: Vec<u8>,
}

impl ArchiveHeader {
    pub fn write_to<W: Write>(&self, w: &mut W) -> Result<()> {
        // The ENCODE TWIN of the identical cap in `read_from`: refusing here means
        // the writer can never emit a header its own reader is required to reject.
        // First, before a single byte goes out, so a refusal leaves no partial
        // archive behind for a caller that reports the error and keeps going.
        if self.sam_header_compressed.len() > MAX_COMPRESSED_SAM_HEADER_BYTES {
            anyhow::bail!(
                "Compressed SAM header size {} exceeds limit ({} MB)",
                self.sam_header_compressed.len(),
                MAX_COMPRESSED_SAM_HEADER_BYTES / (1024 * 1024)
            );
        }

        // Magic + version + reserved
        w.write_all(&ARCHIVE_MAGIC)?;
        w.write_all(&[ARCHIVE_VERSION])?;
        w.write_all(&[0u8])?; // reserved

        // Flags
        w.write_all(&[self.flags])?;

        // Total record count
        w.write_all(&self.num_records.to_le_bytes())?;

        // Number of chunks
        w.write_all(&self.num_chunks.to_le_bytes())?;

        // SAM header (compressed)
        w.write_all(&(self.sam_header_compressed.len() as u32).to_le_bytes())?;
        w.write_all(&self.sam_header_compressed)?;

        Ok(())
    }

    pub fn read_from<R: Read>(r: &mut R) -> Result<Self> {
        // Magic
        let mut magic = [0u8; 2];
        r.read_exact(&mut magic)?;
        if magic != ARCHIVE_MAGIC {
            anyhow::bail!("Not a BZ archive (invalid magic: {:?})", magic);
        }

        // Version
        let mut version = [0u8; 1];
        r.read_exact(&mut version)?;
        if version[0] != ARCHIVE_VERSION {
            anyhow::bail!(
                "Unsupported BZ archive version {} (expected {})",
                version[0],
                ARCHIVE_VERSION
            );
        }

        // Reserved
        let mut reserved = [0u8; 1];
        r.read_exact(&mut reserved)?;

        // Flags
        let mut flags = [0u8; 1];
        r.read_exact(&mut flags)?;

        // Num records
        let mut buf8 = [0u8; 8];
        r.read_exact(&mut buf8)?;
        let num_records = u64::from_le_bytes(buf8);

        // Num chunks
        let mut buf4 = [0u8; 4];
        r.read_exact(&mut buf4)?;
        let num_chunks = u32::from_le_bytes(buf4);

        // SAM header compressed (with size limit to prevent OOM on malicious input).
        // The decompressed twin of this cap is `limits::MAX_SAM_HEADER_BYTES`.
        r.read_exact(&mut buf4)?;
        let sam_len = u32::from_le_bytes(buf4) as usize;
        if sam_len > MAX_COMPRESSED_SAM_HEADER_BYTES {
            anyhow::bail!(
                "Compressed SAM header size {} exceeds limit ({} MB)",
                sam_len,
                MAX_COMPRESSED_SAM_HEADER_BYTES / (1024 * 1024)
            );
        }
        let mut sam_header_compressed = vec![0u8; sam_len];
        if sam_len > 0 {
            r.read_exact(&mut sam_header_compressed)?;
        }

        Ok(Self {
            flags: flags[0],
            num_records,
            num_chunks,
            sam_header_compressed,
        })
    }
}

/// Build the compressed SAM-header blob that goes into [`ArchiveHeader`].
///
/// Both encode paths (single-process and NUMA part-0) built this payload with the
/// same five lines; sharing them means the layout can only be changed in one place.
pub fn compress_sam_header(header_raw: &[u8], ref_dict_bytes: &[u8]) -> Result<Vec<u8>> {
    let header_raw_len = u32::try_from(header_raw.len())
        .map_err(|_| anyhow::anyhow!("SAM header too large ({} bytes)", header_raw.len()))?;
    let payload_len = 4usize
        .saturating_add(header_raw.len())
        .saturating_add(ref_dict_bytes.len());

    // The ENCODE TWIN of `decompress_sam_header`'s MAX_SAM_HEADER_BYTES cap.
    // Without it the encoder can compress a header the decoder is required to
    // refuse, producing an archive that compresses with exit 0 and cannot be read
    // back -- the same defect shape as the chunk-stream caps above.
    //
    // This is the cap that actually bites: a SAM header compresses well, so a
    // header far over this limit still lands under the COMPRESSED cap enforced in
    // `write_to`. Measured on the whole payload because that is what the decoder
    // decompresses, and checked before the payload is built so an oversized header
    // costs neither the copy nor the BSC pass.
    if payload_len > crate::limits::MAX_SAM_HEADER_BYTES {
        anyhow::bail!(
            "SAM header + reference dictionary is {} bytes, over the {} byte limit a \
             decoder will accept ({} MiB); the archive would not be readable",
            payload_len,
            crate::limits::MAX_SAM_HEADER_BYTES,
            crate::limits::MAX_SAM_HEADER_BYTES / (1024 * 1024)
        );
    }

    let mut header_payload = Vec::with_capacity(payload_len);
    header_payload.extend_from_slice(&header_raw_len.to_le_bytes());
    header_payload.extend_from_slice(header_raw);
    header_payload.extend_from_slice(ref_dict_bytes);
    qz_lib::compression::bsc::compress_parallel(&header_payload)
}

/// Per-chunk flag: quality stream uses fqz encoding.
pub const CHUNK_FLAG_FQZ_QUALITY: u8 = 0x01;

/// Per-chunk header (written before each chunk's stream data).
pub struct ChunkHeader {
    pub num_records: u32,
    /// Per-chunk flags (bit 0 = fqz used for this chunk's quality stream).
    pub chunk_flags: u8,
    /// CRC32 (IEEE) over the concatenated compressed stream payloads for this chunk.
    /// Computed at write time; verified before BSC decompression at read time.
    /// Detects on-disk corruption of the compressed bytes.
    pub crc32: u32,
    /// CRC32 (IEEE) over the original BAM record bytes (each record's raw bytes,
    /// concatenated in order) for this chunk. Computed at compress time from the
    /// source records; recomputed at decompress/verify time over the
    /// *reconstructed* records and compared. Detects encode/decode asymmetries
    /// — i.e. proves the chunk round-trips, which the compressed-payload CRC
    /// above does not.
    pub content_crc32: u32,
    /// COMPRESSED length of each stream's payload, used to slice the chunk body.
    pub stream_sizes: [u32; NUM_STREAMS],
    /// RAW (uncompressed) length of each stream.
    ///
    /// This is what bounds decompression. The old bound was a heuristic --
    /// `num_records * 64 KiB`, floored at 64 MiB -- with NO encode-side twin, so the
    /// encoder happily wrote streams the decoder then refused to read: 150 kb ONT/HiFi
    /// reads overflow `64 KiB per record` immediately, and the archive was undecodable
    /// with `bz compress` having exited 0. Recording the true size makes the guard both
    /// correct for long reads and TIGHTER against a decompression bomb, since it no
    /// longer has to leave headroom for a guess. `u64` because a chunk's raw stream can
    /// exceed 4 GiB at large chunk sizes.
    pub raw_stream_sizes: [u64; NUM_STREAMS],
}

impl ChunkHeader {
    pub fn write_to<W: Write>(&self, w: &mut W) -> Result<()> {
        w.write_all(&self.num_records.to_le_bytes())?;
        w.write_all(&[self.chunk_flags])?;
        w.write_all(&self.crc32.to_le_bytes())?;
        w.write_all(&self.content_crc32.to_le_bytes())?;
        for &size in &self.stream_sizes {
            w.write_all(&size.to_le_bytes())?;
        }
        for &size in &self.raw_stream_sizes {
            w.write_all(&size.to_le_bytes())?;
        }
        Ok(())
    }

    pub fn read_from<R: Read>(r: &mut R) -> Result<Self> {
        let mut buf4 = [0u8; 4];
        r.read_exact(&mut buf4)?;
        let num_records = u32::from_le_bytes(buf4);

        let mut flags_buf = [0u8; 1];
        r.read_exact(&mut flags_buf)?;
        let chunk_flags = flags_buf[0];

        r.read_exact(&mut buf4)?;
        let crc32 = u32::from_le_bytes(buf4);

        r.read_exact(&mut buf4)?;
        let content_crc32 = u32::from_le_bytes(buf4);

        let mut stream_sizes = [0u32; NUM_STREAMS];
        for size in &mut stream_sizes {
            r.read_exact(&mut buf4)?;
            *size = u32::from_le_bytes(buf4);
        }

        let mut buf8 = [0u8; 8];
        let mut raw_stream_sizes = [0u64; NUM_STREAMS];
        for size in &mut raw_stream_sizes {
            r.read_exact(&mut buf8)?;
            *size = u64::from_le_bytes(buf8);
        }

        Ok(Self {
            num_records,
            chunk_flags,
            crc32,
            content_crc32,
            stream_sizes,
            raw_stream_sizes,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn current_archive_version_is_14() {
        // 12 -> 13 when the zstd backend (and its two header bytes) was removed.
        // 13 -> 14 when the chunk header gained `raw_stream_sizes`, which is what
        // bounds decompression; the layout is incompatible with v13.
        assert_eq!(ARCHIVE_VERSION, 14);
    }

    #[test]
    fn read_from_rejects_old_archive_version() {
        // A v12 (pre-zstd-removal) archive must be rejected with a clear version
        // error rather than silently misparsing the shorter v13 header.
        let mut bytes = Vec::new();
        bytes.extend_from_slice(&ARCHIVE_MAGIC);
        bytes.push(12); // old version
        let mut cur = std::io::Cursor::new(bytes);
        let err = ArchiveHeader::read_from(&mut cur).map(|_| ()).unwrap_err();
        assert!(
            err.to_string()
                .contains("Unsupported BZ archive version 12"),
            "expected version-rejection error, got: {err}"
        );
    }

    #[test]
    fn compress_sam_header_refuses_a_payload_the_decoder_would_refuse() {
        // ENCODE TWIN of `decompress_sam_header`'s MAX_SAM_HEADER_BYTES cap.
        // Without this the encoder compresses a header the reader is REQUIRED to
        // refuse: `bz compress` exits 0 and no `bz decompress` can read the result.
        // A SAM header compresses well, so this is the cap that actually bites --
        // a 600 MiB header of contig lines lands well under the 100 MB COMPRESSED
        // cap and is still undecodable.
        //
        // The decoder caps the whole payload (4-byte length prefix + header + ref
        // dict), not just the header, so the encoder must measure the same thing.
        // The vec is never touched before the size check rejects it, so this stays
        // a lazily-mapped allocation rather than 512 MiB of resident memory.
        let over = vec![0u8; crate::limits::MAX_SAM_HEADER_BYTES];
        let err = compress_sam_header(&over, &[0u8; 8]).unwrap_err();
        assert!(
            err.to_string().contains("SAM header"),
            "expected a SAM-header size refusal, got: {err}"
        );

        // And the ref dict counts toward the same budget: a header that fits alone
        // must still be refused once the dict pushes the payload over.
        let head = vec![0u8; crate::limits::MAX_SAM_HEADER_BYTES - 64];
        let dict = vec![0u8; 128];
        assert!(
            compress_sam_header(&head, &dict).is_err(),
            "the ref dict must count toward the payload cap, not be measured separately"
        );
    }

    #[test]
    fn write_to_refuses_a_compressed_header_read_from_would_refuse() {
        // ENCODE TWIN of `read_from`'s MAX_COMPRESSED_SAM_HEADER_BYTES cap, placed
        // in `write_to` so it mirrors the reader exactly and cannot be bypassed by
        // constructing an ArchiveHeader some other way.
        let header = ArchiveHeader {
            flags: 0,
            num_records: 0,
            num_chunks: 0,
            sam_header_compressed: vec![0u8; crate::limits::MAX_COMPRESSED_SAM_HEADER_BYTES + 1],
        };
        let mut sink = Vec::new();
        let err = header.write_to(&mut sink).unwrap_err();
        assert!(
            err.to_string().contains("Compressed SAM header"),
            "expected a compressed-header size refusal, got: {err}"
        );
        assert!(
            sink.is_empty(),
            "write_to must refuse BEFORE emitting a partial header"
        );
    }
}
