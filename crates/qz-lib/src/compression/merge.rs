//! v5 archive merge: type-dispatched merge engine for single-end, paired, and
//! reference. Single-end/paired merge through `merge_archives` (verbatim frame copy);
//! reference goes through `merge_reference_archives_to_path` (it needs the FASTA to
//! re-derive the coverage globals — see `reference::merge`).
//!
//! Used by the NUMA-compress track (shard input → compress each shard on a pinned
//! process → merge) and exposed as `qz merge`. Approach: directory-driven
//! block-granular copy — the encoder is never re-run; each shard's block frames
//! are relocated verbatim (per-block CRCs are position-independent), the directory
//! is rebuilt with shifted offsets + renumbered `chunk_index`, and the per-shard
//! `ChunkDecodedSizes` tables are merged into one so the result stays NUMA
//! direct-write decodable. Seek-free: streams to `out`.
//!
//! Inputs are fully validated up front with the SAME contract decode runs
//! (`validate_single_end_directory`), and per-chunk decoded sizes come from
//! `read_chunk_layout` (which CRC-checks the source table) — so a malformed or
//! corrupt input is rejected, never laundered into a fresh, valid-looking output.

use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use anyhow::{Result, bail};

use super::chunk_directory::{
    ChunkDirEntry, ChunkDirectory, GLOBAL_SENTINEL, StreamRole, encode_decoded_sizes,
    read_v5_footer, validate_directory_spans, write_footer_and_locator,
};
use super::compress_impl::write_role_blocks;
use super::decompress_impl::{
    decode_block_bounds, read_fixed_header, validate_single_end_directory,
    validate_single_end_directory_structure,
};
use super::ArchiveKind;
use super::read_chunk_layout;

struct Shard {
    path: PathBuf,
    dir: ChunkDirectory,
    /// Validated, CRC-checked per-chunk decoded output byte lengths (from
    /// `read_chunk_layout`). Length == `dir.num_chunks`.
    decoded_sizes: Vec<u64>,
}

/// The one FASTA `(wrap_width, max_line)` pair shared by every input of a merge.
///
/// The merged footer holds ONE width and decode re-wraps every input at it, so two inputs
/// with different non-zero widths cannot both come back byte-identical. Those are refused.
///
/// **Width 0 is not evidence of a different file.** It means "no record in this piece had
/// two or more sequence lines" — exactly what a piece of a uniformly wrapped file looks
/// like when every record in it happens to be short. Splitting `>a\nACG\n` +
/// `>c\nACGT\nACGT\nA\n` at the record boundary yields widths 0 and 4 although the
/// concatenation is uniformly wrapped at 4.
///
/// Such a piece may adopt the width W iff its longest line fits in W. A zero-width piece
/// has at most one line per record, so `max_line <= W` is precisely "no record here
/// re-wraps", which keeps both the emitted bytes and the copied `ChunkDecodedSizes`
/// correct. Where it does not fit, the pieces really are not one uniformly wrapped file.
///
/// This used to refuse every `[0, W]` merge with the false diagnosis "these are not pieces
/// of one file", because no archive stored the longest line. `fasta_max_line` does now.
///
/// **Undocumented-until-now precondition:** the adoption rule is sound only because a
/// shard's `fasta_max_line` is the true longest OUTPUT line. That holds for genuine FASTA
/// input, but NOT for a `--no-quality` / `--to-fasta` archive (FASTQ input, FASTA-shaped
/// output): such an archive never wraps, so it records `wrap=0, max_line=0` even though
/// its emitted sequence lines are full length, not zero-length. If such a shard could
/// merge with a genuinely wrapped one, `0 <= W` would pass here and every one of its
/// records would be re-wrapped on decode — a byte-identity break this function cannot see,
/// because it only ever looks at the two stored integers, not at what produced them.
///
/// This is unreachable today ONLY because `merge_single_core`'s front-header
/// byte-identity gate (see the "front headers differ" check) refuses to merge archives
/// whose flags bytes differ, and a `--no-quality` archive sets `FLAG_HEADERS_ARE_FASTQ`
/// while a genuine FASTA archive does not — so the two can never reach this function
/// side by side. That gate is load-bearing for this rule's soundness, not merely an
/// unrelated config check.
pub(crate) fn common_fasta_layout(shards: &[(u16, u32)]) -> Result<(u16, u32)> {
    let max_line = shards.iter().map(|&(_, m)| m).max().unwrap_or(0);

    let mut width: Option<(usize, u16)> = None;
    for (i, &(w, _)) in shards.iter().enumerate() {
        if w == 0 {
            continue;
        }
        match width {
            None => width = Some((i, w)),
            Some((_, known)) if known == w => {}
            Some((j, known)) => bail!(
                "qz merge: input {i} wraps FASTA at {w} but input {j} wraps at {known} — \
                 one archive stores ONE wrap width, so these cannot both decode \
                 byte-identically"
            ),
        }
    }

    let Some((_, w)) = width else {
        return Ok((0, max_line));
    };

    for (i, &(shard_w, shard_max)) in shards.iter().enumerate() {
        if shard_w != 0 {
            // A non-zero-width shard's max_line already equals its width — enforced by
            // `ChunkDirectory::parse` (via `read_v5_footer`) before any shard ever reaches
            // this function. Restated here as a debug_assert so the invariant this loop
            // relies on (skipping non-zero-width shards below is safe) is checkable
            // locally, not three files away.
            debug_assert_eq!(
                shard_max,
                u32::from(shard_w),
                "input {i}: parse should have refused fasta_max_line {shard_max} != \
                 fasta_wrap_width {shard_w}, but it reached merge"
            );
        }
        if shard_w == 0 && shard_max > u32::from(w) {
            bail!(
                "qz merge: input {i} records no wrap width but holds a {shard_max}-byte \
                 sequence line, longer than the wrap width {w} of the other inputs. \
                 Merging would re-wrap that record, so these are not pieces of one \
                 uniformly wrapped file. Re-compress the concatenated FASTA in one pass."
            );
        }
    }
    Ok((w, max_line))
}

/// Refuse a non-final shard whose file ends SHORT of the archive's own line ending.
///
/// A short final terminator also SHORTENS that chunk's `ChunkDecodedSizes` entry. Once the
/// shard is followed by another, decode emits the FULL line ending at that former boundary
/// while the copied size table still says short: ordinary decode gains a byte relative to
/// concatenating the inputs, and the NUMA direct-write path fails its region check. Only
/// the LAST shard may end short.
///
/// Testing `n == 0` is NOT enough, and shipped that way: on a CRLF archive a file ending in
/// a bare `\r` stores `n == 1` — short, but not zero, so it passed the guard and produced
/// an archive whose decoded length and size table disagreed by one byte.
///
/// This never fires for the intended use: NUMA byte-range compress splits ONE file at
/// record boundaries, so only the final shard can end short.
pub(crate) fn refuse_short_nonfinal_terminator(
    input_index: usize,
    final_terminator_len: [u8; 2],
    n_mates: usize,
    nl_len: usize,
) -> Result<()> {
    for (mate, &n) in final_terminator_len.iter().take(n_mates).enumerate() {
        if usize::from(n) < nl_len {
            bail!(
                "qz merge: input {input_index} mate {mate} ends with {n} terminator byte(s), \
                 short of this archive's {nl_len}-byte line ending, so it cannot be followed \
                 by another archive. Merge it last."
            );
        }
    }
    Ok(())
}

/// Read the `archive_type` byte (header byte 3) of every input; require they all
/// agree. Returns the common type, or errors on disagreement / unreadable header.
fn common_archive_type(inputs: &[PathBuf]) -> Result<u8> {
    if inputs.is_empty() {
        bail!("qz merge: need at least one input archive");
    }
    let mut ty: Option<u8> = None;
    for p in inputs {
        let (hdr, _) = read_fixed_header(p)?;
        match ty {
            None => ty = Some(hdr.archive_type),
            Some(t) if t != hdr.archive_type => bail!(
                "qz merge: cannot mix archive types ({} has type {}, expected {})",
                p.display(),
                hdr.archive_type,
                t
            ),
            Some(_) => {}
        }
    }
    Ok(ty.expect("inputs non-empty"))
}

/// Merge N v5 archives of the same `archive_type` into one, streamed to `out`.
/// Dispatches on the kind: single-end and paired merge here; both reference kinds
/// are handled separately by `merge_reference_archives_to_path` (it needs the
/// FASTA); both cluster kinds cannot merge. Matched on `ArchiveKind` with no
/// catch-all over kinds, so a new kind is a compile error here rather than an
/// "unknown archive_type" report about a type qz itself wrote.
pub fn merge_archives(inputs: &[PathBuf], out: &mut dyn Write) -> Result<()> {
    let ty = common_archive_type(inputs)?;
    match ArchiveKind::from_wire(ty) {
        Some(ArchiveKind::SingleEnd) => merge_single_core(inputs, out),
        Some(ArchiveKind::Paired) => merge_paired_core(inputs, out),
        Some(ArchiveKind::PairedRef | ArchiveKind::SingleRef) => bail!(
            "qz merge: reference archives need `qz merge --reference <fasta>` (the per-shard coverage globals are re-derived from the reference, not concatenated)"
        ),
        Some(ArchiveKind::ClusterSingle | ArchiveKind::ClusterPaired) => bail!(
            "qz merge: cluster archives cannot be merged (order is dropped per-archive; a merged set would not be reconstructible)"
        ),
        None => bail!("qz merge: unknown archive_type {ty}"),
    }
}

/// File-output variant (atomic O_EXCL temp + rename), mirroring `compress()`.
pub fn merge_archives_to_path(inputs: &[PathBuf], output: &Path, force: bool) -> Result<()> {
    merge_to_path_with(inputs, output, force, merge_archives)
}

/// Merge N reference archives (`archive_type` 2 = paired reference / 4 = single-end
/// reference) into the file at `output`, re-deriving the coverage globals from
/// `reference` (the SAME FASTA the shards were compressed against). Atomic O_EXCL
/// temp + rename, like `compress()`.
///
/// Reference merge is split from the generic `merge_archives` (which has no reference
/// arm) because it needs the reference bytes to rebuild PackedBacking/NBitmap/
/// IntervalMap/ReferenceMeta over the union of the shards' covered intervals — see
/// [`super::reference::merge_reference_core`]. The reference is loaded ONCE here and
/// shared with the streaming core.
pub fn merge_reference_archives_to_path(
    inputs: &[PathBuf],
    reference: &Path,
    output: &Path,
    force: bool,
) -> Result<()> {
    let refs = super::reference::load_reference_normalized(reference)?;
    merge_to_path_with(inputs, output, force, move |inputs, out| {
        super::reference::merge_reference_core(inputs, &refs, out)
    })
}

/// Paired (`archive_type 1`) v5 merge: stitch N complete paired archives into one,
/// streamed to `out`. Mirrors `merge_single_core` — directory-driven verbatim frame copy,
/// rebuilt directory with renumbered `chunk_index`, `mate` carried verbatim, and ONE
/// rebuilt `ChunkDecodedSizes` global so NUMA direct-write decode still applies — with two
/// paired specifics: (1) the table is `n_mates=2` (per-mate R1/R2 decoded sizes, row-major
/// `sizes[chunk*2 + mate]`); (2) structural validation uses `validate_paired_directory`
/// (the 6-segment, mate-tagged contract). Like single-end, it does NOT re-CRC every block:
/// `read_v5_footer` already validates per-entry spans, and decode CRC-checks each block
/// frame at read time — so the eager whole-archive CRC walk is unnecessary.
///
/// Every input must carry the `ChunkDecodedSizes(n_mates=2)` table (the streaming paired
/// encoder always emits it, and the NUMA-compress shards go through that same engine), so
/// requiring it here is not a back-compat hazard — it keeps the merged paired archive
/// direct-write-decodable instead of silently dropping the table and forcing the slower
/// part-file decode path.
fn merge_paired_core(inputs: &[PathBuf], out: &mut dyn Write) -> Result<()> {
    if inputs.is_empty() {
        bail!("qz merge: need at least one input archive");
    }

    // Pass 1: validate + load each paired input (front-header identity + paired directory
    // contract + the per-mate decoded-size table). No per-block CRC walk.
    let mut header_bytes: Option<Vec<u8>> = None;
    let mut header_end0: u64 = 0;
    struct PShard {
        path: PathBuf,
        dir: ChunkDirectory,
        // decoded_sizes_per_mate[mate][chunk] for this shard (always 2 mates).
        per_mate: Vec<Vec<u64>>,
    }
    let mut shards: Vec<PShard> = Vec::with_capacity(inputs.len());
    // Front headers are gated byte-identical below, so any shard gives the same layout.
    let mut nl_len: usize = 1;

    for path in inputs {
        let (hdr, header_end) = read_fixed_header(path)?;
        nl_len = hdr.text_layout().line_ending.bytes().len();
        if hdr.archive_type != 1 {
            bail!(
                "qz merge: {} is not a paired archive (archive_type {})",
                path.display(),
                hdr.archive_type
            );
        }
        // Front-header byte-identity gate (same config across shards).
        let mut f = std::fs::File::open(path)?;
        let mut hbuf = vec![0u8; header_end as usize];
        f.read_exact(&mut hbuf)?;
        match &header_bytes {
            None => {
                header_bytes = Some(hbuf);
                header_end0 = header_end;
            }
            Some(h0) => {
                if header_end != header_end0 || &hbuf != h0 {
                    bail!(
                        "qz merge: incompatible archive configs (front headers differ) — cannot merge {}",
                        path.display()
                    );
                }
            }
        }
        let dir = read_v5_footer(path, header_end)?;
        // Full paired structural validation (the same §-contract decode runs).
        super::paired::format::validate_paired_directory(&dir)?;
        // Validated, CRC-checked per-mate decoded sizes (rejects a corrupt table).
        let layout = read_chunk_layout(path)?;
        if layout.decoded_sizes_per_mate.len() != 2
            || layout.decoded_sizes_per_mate.iter().any(|m| m.len() != dir.num_chunks as usize)
        {
            bail!(
                "qz merge: {} has no ChunkDecodedSizes(n_mates=2) table; every paired input must have one",
                path.display()
            );
        }
        shards.push(PShard { path: path.clone(), dir, per_mate: layout.decoded_sizes_per_mate });
    }
    let header_bytes = header_bytes.expect("inputs non-empty");

    // Emit the shared front header.
    out.write_all(&header_bytes)?;
    let mut pos: u64 = header_end0;

    // Pass 2: copy per-chunk frames verbatim in FOOTER order; renumber chunk_index; mate,
    // role, codec, record_count carried verbatim. Concatenate the per-mate size tables into
    // one row-major array (sizes[chunk*2 + mate]) for the rebuilt global.
    let mut merged: Vec<ChunkDirEntry> = Vec::new();
    let mut merged_sizes: Vec<u64> = Vec::new();
    let mut chunk_base: u32 = 0;
    let mut num_reads: u64 = 0;
    let overflow = || anyhow::anyhow!("qz merge: archive metadata overflow (forged input?)");

    // Only the LAST input's final-terminator value survives into the merged footer, so a
    // NON-final input that ends unterminated cannot be merged: its last chunk's entry in
    // the decoded-size table was shortened at encode, but in the merged archive that
    // chunk is no longer last, so decode emits the full line ending for it and overruns
    // its region on the NUMA direct-write path. Refuse rather than emit an archive that
    // fails only later, on one decode path.
    //
    // This never fires for the intended use: NUMA byte-range compress splits ONE file at
    // record boundaries, so only the final shard can end unterminated.
    for (i, shard) in shards.iter().enumerate().take(shards.len().saturating_sub(1)) {
        refuse_short_nonfinal_terminator(i, shard.dir.final_terminator_len, 2, nl_len)?;
    }
    let final_terminator_len = shards
        .last()
        .map(|s| s.dir.final_terminator_len)
        .unwrap_or([1, 1]);


    for shard in &shards {
        let mut f = std::fs::File::open(&shard.path)?;
        for e in shard.dir.entries.iter().filter(|e| e.chunk_index != GLOBAL_SENTINEL) {
            let frame = read_frame(&mut f, e.offset, e.length)?;
            out.write_all(&frame)?;
            merged.push(ChunkDirEntry {
                chunk_index: chunk_base.checked_add(e.chunk_index).ok_or_else(overflow)?,
                role: e.role,
                mate: e.mate,
                codec: e.codec,
                offset: pos,
                length: e.length,
                record_count: e.record_count,
            });
            pos = pos.checked_add(e.length).ok_or_else(overflow)?;
        }
        // Append this shard's chunks row-major: [r1_c0, r2_c0, r1_c1, r2_c1, …].
        for c in 0..shard.dir.num_chunks as usize {
            merged_sizes.push(shard.per_mate[0][c]);
            merged_sizes.push(shard.per_mate[1][c]);
        }
        chunk_base = chunk_base.checked_add(shard.dir.num_chunks).ok_or_else(overflow)?;
        num_reads = num_reads.checked_add(shard.dir.num_reads).ok_or_else(overflow)?;
    }

    // Rebuild the single merged ChunkDecodedSizes(n_mates=2) global (every input had one →
    // unconditional). Mirrors the paired streaming encoder exactly.
    debug_assert_eq!(merged_sizes.len(), chunk_base as usize * 2);
    let payload = encode_decoded_sizes(2, chunk_base, &merged_sizes);
    write_role_blocks(
        &[(chunk_base, payload)],
        StreamRole::ChunkDecodedSizes,
        0, // mate (the global is always mate 0)
        0, // codec (raw metadata)
        GLOBAL_SENTINEL,
        out,
        &mut pos,
        &mut merged,
    )?;

    // Self-check the rebuilt directory with decode's own validators, then write tail.
    let (fasta_wrap_width, fasta_max_line) = common_fasta_layout(
        &shards
            .iter()
            .map(|s| (s.dir.fasta_wrap_width, s.dir.fasta_max_line))
            .collect::<Vec<_>>(),
    )?;
    let dir = ChunkDirectory {
        final_terminator_len,
        fasta_wrap_width,
        // Always 0 here — paired input is never FASTA — but computed rather than
        // assumed, for the same reason the width above is.
        fasta_max_line,
        num_reads,
        num_chunks: chunk_base,
        entries: merged,
    };
    validate_directory_spans(&dir.entries, header_end0, pos)?;
    super::paired::format::validate_paired_directory(&dir)?;
    write_footer_and_locator(out, &dir)?;
    out.flush()?;
    Ok(())
}

/// Single-end (`archive_type 0`) v5 archive merge: stitch N complete single-end
/// archives (`inputs`, ≥1) into one, streamed to `out`.
///
/// Every input must be a complete, well-formed single-end (`archive_type 0`) v5
/// archive carrying a `ChunkDecodedSizes` table, and all must share a
/// **byte-identical front header** (same compression config). The output decodes
/// losslessly to the concatenation of the inputs' reads and keeps a rebuilt
/// `ChunkDecodedSizes` global so NUMA direct-write decode still applies.
fn merge_single_core(inputs: &[PathBuf], out: &mut dyn Write) -> Result<()> {
    if inputs.is_empty() {
        bail!("qz merge: need at least one input archive");
    }

    // Pass 1: validate + load every input (full single-end contract + config gate).
    let mut header_bytes: Option<Vec<u8>> = None;
    let mut header_end0: u64 = 0;
    let mut has_rc_canon0 = false;
    let mut shards: Vec<Shard> = Vec::with_capacity(inputs.len());
    // Front headers are gated byte-identical below, so any shard gives the same layout.
    let mut nl_len: usize = 1;

    for path in inputs {
        let (hdr, header_end) = read_fixed_header(path)?;
        nl_len = hdr.text_layout().line_ending.bytes().len();
        if hdr.archive_type != 0 {
            bail!(
                "qz merge: {} is not a single-end archive (archive_type {})",
                path.display(),
                hdr.archive_type
            );
        }

        // Front-header byte-identity gate (same config across shards).
        let mut f = std::fs::File::open(path)?;
        let mut hbuf = vec![0u8; header_end as usize];
        f.read_exact(&mut hbuf)?;
        match &header_bytes {
            None => {
                header_bytes = Some(hbuf);
                header_end0 = header_end;
                has_rc_canon0 = hdr.has_rc_canon();
            }
            Some(h0) => {
                if header_end != header_end0 || &hbuf != h0 {
                    bail!(
                        "qz merge: incompatible archive configs (front headers differ) — cannot merge {}",
                        path.display()
                    );
                }
            }
        }

        let dir = read_v5_footer(path, header_end)?;
        // FULL single-end structural validation — the same contract decode runs
        // (inline frame cross-checks, codec uniformity, role/chunk pairing,
        // per-chunk record-count agreement, RcFlags rule, global contract).
        let max_block_len = decode_block_bounds(hdr.encoding_type).0;
        validate_single_end_directory(&dir, &mut f, max_block_len, hdr.has_rc_canon())?;

        // Validated, CRC-checked per-chunk decoded sizes (rejects a corrupt table).
        let layout = read_chunk_layout(path)?;
        if layout.per_chunk_decoded_bytes.len() != dir.num_chunks as usize {
            bail!(
                "qz merge: {} has no ChunkDecodedSizes table; every input must have one",
                path.display()
            );
        }
        shards.push(Shard {
            path: path.clone(),
            dir,
            decoded_sizes: layout.per_chunk_decoded_bytes,
        });
    }
    let header_bytes = header_bytes.expect("inputs is non-empty");

    // Emit the shared front header.
    out.write_all(&header_bytes)?;
    let mut pos: u64 = header_end0;

    // Pass 2: copy per-chunk block frames; rebuild directory + concat size tables.
    let mut merged: Vec<ChunkDirEntry> = Vec::new();
    let mut merged_sizes: Vec<u64> = Vec::new();
    let mut chunk_base: u32 = 0;
    let mut num_reads: u64 = 0;

    let overflow = || anyhow::anyhow!("qz merge: archive metadata overflow (forged input?)");

    // Only the LAST input's final-terminator value survives into the merged footer, so a
    // NON-final input that ends unterminated cannot be merged: its last chunk's entry in
    // the decoded-size table was shortened at encode, but in the merged archive that
    // chunk is no longer last, so decode emits the full line ending for it and overruns
    // its region on the NUMA direct-write path. Refuse rather than emit an archive that
    // fails only later, on one decode path.
    //
    // This never fires for the intended use: NUMA byte-range compress splits ONE file at
    // record boundaries, so only the final shard can end unterminated.
    for (i, shard) in shards.iter().enumerate().take(shards.len().saturating_sub(1)) {
        refuse_short_nonfinal_terminator(i, shard.dir.final_terminator_len, 2, nl_len)?;
    }
    let final_terminator_len = shards
        .last()
        .map(|s| s.dir.final_terminator_len)
        .unwrap_or([1, 1]);


    for shard in &shards {
        let mut f = std::fs::File::open(&shard.path)?;
        merged_sizes.extend_from_slice(&shard.decoded_sizes);

        // Copy per-chunk frames in FOOTER ORDER (the order entries appear in the
        // directory — exactly what single-end decode consumes; `build_role_index`
        // preserves footer order and pairs records by position). Do NOT sort by
        // offset: a valid v5 archive need not have offset order == footer order, so
        // reordering could silently mis-pair records. For qz-produced archives the
        // two coincide, so reads stay sequential. Globals are excluded — the one
        // merged table is rebuilt below.
        for e in shard.dir.entries.iter().filter(|e| e.chunk_index != GLOBAL_SENTINEL) {
            let frame = read_frame(&mut f, e.offset, e.length)?;
            out.write_all(&frame)?;
            merged.push(ChunkDirEntry {
                chunk_index: chunk_base.checked_add(e.chunk_index).ok_or_else(overflow)?,
                role: e.role,
                mate: e.mate,
                codec: e.codec,
                offset: pos,
                length: e.length,
                record_count: e.record_count,
            });
            pos = pos.checked_add(e.length).ok_or_else(overflow)?;
        }

        chunk_base = chunk_base.checked_add(shard.dir.num_chunks).ok_or_else(overflow)?;
        num_reads = num_reads.checked_add(shard.dir.num_reads).ok_or_else(overflow)?;
    }

    // Rebuild the single merged ChunkDecodedSizes global (every input had one →
    // unconditional). Mirrors the single-end encoder exactly.
    debug_assert_eq!(merged_sizes.len(), chunk_base as usize);
    let payload = encode_decoded_sizes(1, chunk_base, &merged_sizes);
    write_role_blocks(
        &[(chunk_base, payload)],
        StreamRole::ChunkDecodedSizes,
        0, // mate
        0, // codec (raw metadata)
        GLOBAL_SENTINEL,
        out,
        &mut pos,
        &mut merged,
    )?;

    // Self-check the rebuilt directory with decode's own validators, then write tail.
    // The file-based inline-frame half is intentionally NOT re-run: merged frames are
    // verbatim copies of inputs already validated in pass 1, and `out` may be stdout.
    let (fasta_wrap_width, fasta_max_line) = common_fasta_layout(
        &shards
            .iter()
            .map(|s| (s.dir.fasta_wrap_width, s.dir.fasta_max_line))
            .collect::<Vec<_>>(),
    )?;
    let dir = ChunkDirectory {
        final_terminator_len,
        fasta_wrap_width,
        // The longest line the inputs saw. FASTA is single-end only, so this is the ONE
        // merge path where it can be non-zero. `common_fasta_layout` may now let a
        // zero-width shard ADOPT the others' width when its own line fits under it — see
        // `ChunkDirectory::fasta_max_line`'s field doc (chunk_directory.rs) for why
        // hardcoding this to 0 previously made `merge` write an archive its OWN `parse`
        // refuses ("fasta_max_line 0 contradicts wrap width 4"), and
        // `merging_two_equally_wrapped_fasta_shards_produces_a_decodable_archive`
        // (integration_test.rs) for the regression this guards against.
        fasta_max_line,
        num_reads,
        num_chunks: chunk_base,
        entries: merged,
    };
    validate_directory_spans(&dir.entries, header_end0, pos)?;
    validate_single_end_directory_structure(&dir, has_rc_canon0)?;
    write_footer_and_locator(out, &dir)?;
    out.flush()?;
    Ok(())
}

/// Shared atomic file-output wrapper for the merge entries: writes the result of
/// `f(inputs, out)` through an O_EXCL sibling temp and renames on success (so a
/// failed merge never leaves a partial archive), with the same
/// reject-existing-unless-`force` semantics as `compress()`. For streaming to an
/// arbitrary writer (e.g. stdout) call the writer-based entry (`merge_archives`)
/// directly.
fn merge_to_path_with(
    inputs: &[PathBuf],
    output: &Path,
    force: bool,
    f: impl FnOnce(&[PathBuf], &mut dyn Write) -> Result<()>,
) -> Result<()> {
    if output.exists() && !force {
        bail!(
            "Output file already exists: {}\nUse --force to overwrite",
            output.display()
        );
    }
    // Unpredictable O_EXCL sibling temp; rename atomically on success.
    let tmp = {
        let mut name = output
            .file_name()
            .ok_or_else(|| anyhow::anyhow!("output path has no file name: {}", output.display()))?
            .to_os_string();
        name.push(super::atomic_tmp_suffix());
        output.with_file_name(name)
    };
    let file = super::create_new_for_write(&tmp)
        .map_err(|e| anyhow::anyhow!("Failed to create temp output {}: {}", tmp.display(), e))?;
    let guard = super::TmpCleanup::new(tmp.clone());
    let mut out = BufWriter::new(file);
    f(inputs, &mut out)?;
    out.flush()?;
    drop(out);
    guard.disarm(); // success: keep the renamed output
    if let Err(e) = std::fs::rename(&tmp, output) {
        let _ = std::fs::remove_file(&tmp);
        bail!("Failed to rename temp file to {}: {}", output.display(), e);
    }
    Ok(())
}

/// Thin wrapper over [`merge_archives`] retained for the `qz merge` CLI and the
/// existing single-end test suite. Errors if any input is not single-end, with the
/// same per-input "is not a single-end archive" message the single-end core uses.
pub fn merge_single_end_archives(inputs: &[PathBuf], out: &mut dyn Write) -> Result<()> {
    if inputs.is_empty() {
        bail!("qz merge: need at least one input archive");
    }
    for p in inputs {
        let (hdr, _) = read_fixed_header(p)?;
        if hdr.archive_type != 0 {
            bail!(
                "qz merge: {} is not a single-end archive (archive_type {})",
                p.display(),
                hdr.archive_type
            );
        }
    }
    merge_archives(inputs, out)
}

/// Merge N single-end v5 archives into the file at `output`, with the same
/// atomic-write + reject-existing-unless-`force` semantics as `compress()`:
/// writes through an O_EXCL sibling temp and renames on success, so a failed merge
/// never leaves a partial archive. For streaming to an arbitrary writer (e.g.
/// stdout) call [`merge_single_end_archives`] directly.
pub fn merge_single_end_archives_to_path(
    inputs: &[PathBuf],
    output: &Path,
    force: bool,
) -> Result<()> {
    merge_to_path_with(inputs, output, force, merge_single_end_archives)
}

/// Read a `[offset, offset+length)` block frame from `f` into a fresh buffer.
fn read_frame(f: &mut std::fs::File, offset: u64, length: u64) -> Result<Vec<u8>> {
    f.seek(SeekFrom::Start(offset))?;
    let mut buf = vec![0u8; length as usize];
    f.read_exact(&mut buf)?;
    Ok(buf)
}

#[cfg(test)]
mod tests {

    use super::common_fasta_layout;

    /// Agreement always merges, including all-zero.
    #[test]
    fn merge_accepts_one_agreed_fasta_layout() {
        assert_eq!(common_fasta_layout(&[]).unwrap(), (0, 0));
        assert_eq!(common_fasta_layout(&[(0, 3), (0, 9)]).unwrap(), (0, 9));
        assert_eq!(common_fasta_layout(&[(60, 60), (60, 60)]).unwrap(), (60, 60));
    }

    /// Two genuinely different widths cannot both decode byte-identically.
    #[test]
    fn merge_refuses_two_different_nonzero_widths() {
        let err = common_fasta_layout(&[(60, 60), (70, 70)]).unwrap_err().to_string();
        assert!(err.contains("wraps at 60") && err.contains("wraps FASTA at 70"), "got: {err}");
    }

    /// A zero-width piece whose longest line FITS the other's width is a piece of the same
    /// uniformly wrapped file: adopting W leaves every one of its records on one line, so
    /// the merge is lossless. This is the case that used to be refused outright.
    #[test]
    fn merge_adopts_the_width_when_a_zero_width_piece_fits() {
        assert_eq!(common_fasta_layout(&[(0, 3), (4, 4)]).unwrap(), (4, 4));
        assert_eq!(common_fasta_layout(&[(4, 4), (0, 3)]).unwrap(), (4, 4));
        // Exactly equal fits: a 4-byte line under width 4 stays on one line.
        assert_eq!(common_fasta_layout(&[(0, 4), (4, 4)]).unwrap(), (4, 4));
    }

    /// A zero-width piece with a line LONGER than the other's width is not a piece of the
    /// same file: adopting W would re-wrap that record and change the bytes.
    #[test]
    fn merge_refuses_a_zero_width_piece_whose_line_exceeds_the_width() {
        let err = common_fasta_layout(&[(0, 9), (4, 4)]).unwrap_err().to_string();
        assert!(
            err.contains("9-byte") && err.contains("wrap width 4"),
            "the error must name the offending line and the width, got: {err}"
        );
        assert!(
            !err.contains("not pieces of one file"),
            "that claim was the old false diagnosis, got: {err}"
        );
        // Pin the boundary one byte over: the sibling "adopts" test covers max == W and
        // the case above is far over (9 vs 4), leaving `> W` vs `> W + 1` itself untested.
        // A permissive off-by-one at the fit check would keep every other test green.
        assert!(
            common_fasta_layout(&[(0, 5), (4, 4)]).is_err(),
            "a 5-byte line must be refused against wrap width 4 (boundary is W+1)"
        );
    }

    /// `merge_archives` must reject reference archives by archive_type.
    ///
    /// Lives here rather than in `tests/archive_merge.rs` because the front header is
    /// now CRC32-protected: flipping the type byte in a finished archive is caught as
    /// corruption before the dispatcher ever sees it. Building the header through
    /// `FixedHeader::write_v5` stamps a valid CRC, so this exercises the dispatcher
    /// arm the integration test used to reach by forging.
    #[test]
    fn merge_rejects_reference_archive_types() {
        for archive_type in [2u8, 4] {
            let td = tempfile::TempDir::new().unwrap();
            let path = td.path().join("ref.qz");
            let hdr = crate::compression::FixedHeader {
                encoding_type: 0,
                flags: 0,
                archive_type,
                quality_binning_code: 0,
                quality_compressor_code: 3,
                sequence_compressor_code: 1,
                header_compressor_code: 1,
                const_seq_len: 0,
                const_qual_len: 0,
            };
            let mut bytes = Vec::new();
            hdr.write_v5(&mut bytes).unwrap();
            std::fs::write(&path, &bytes).unwrap();

            let mut out = Vec::new();
            let err = merge_archives(&[path], &mut out)
                .expect_err("reference archives must not merge")
                .to_string();
            assert!(
                err.contains("reference"),
                "archive_type {archive_type} must be rejected as a reference archive, got: {err}"
            );
        }
    }

    /// Cluster archives are likewise rejected by type.
    #[test]
    fn merge_rejects_cluster_archive_type() {
        let td = tempfile::TempDir::new().unwrap();
        let path = td.path().join("cluster.qz");
        let hdr = crate::compression::FixedHeader {
            encoding_type: 11,
            flags: 0,
            archive_type: 3,
            quality_binning_code: 0,
            quality_compressor_code: 3,
            sequence_compressor_code: 1,
            header_compressor_code: 1,
            const_seq_len: 0,
            const_qual_len: 0,
        };
        let mut bytes = Vec::new();
        hdr.write_v5(&mut bytes).unwrap();
        std::fs::write(&path, &bytes).unwrap();
        let mut out = Vec::new();
        let err = merge_archives(&[path], &mut out).unwrap_err().to_string();
        assert!(err.contains("cluster"), "expected a cluster rejection, got: {err}");
    }

    /// Review finding (Important 1): paired cluster archives declare `archive_type =
    /// 5` (Task 1, `feat(cluster)!: paired cluster gets archive_type = 5`), and the
    /// dispatch arm above must accept BOTH 3 and 5. Before that fix, a type-5 archive
    /// fell through to the `other` arm and told the user their archive's type was
    /// unrecognised — for a type `qz` itself just wrote — instead of the correct
    /// cluster-cannot-be-merged refusal. Mirrors `merge_rejects_cluster_archive_type`
    /// above (hand-built header; `write_v5` stamps a valid CRC so this reaches the
    /// dispatcher arm rather than being rejected earlier as corrupt).
    #[test]
    fn merge_rejects_paired_cluster_archive_type() {
        let td = tempfile::TempDir::new().unwrap();
        let path = td.path().join("paired_cluster.qz");
        let hdr = crate::compression::FixedHeader {
            encoding_type: 11,
            flags: 0,
            archive_type: 5,
            quality_binning_code: 0,
            quality_compressor_code: 3,
            sequence_compressor_code: 1,
            header_compressor_code: 1,
            const_seq_len: 0,
            const_qual_len: 0,
        };
        let mut bytes = Vec::new();
        hdr.write_v5(&mut bytes).unwrap();
        std::fs::write(&path, &bytes).unwrap();
        let mut out = Vec::new();
        let err = merge_archives(&[path], &mut out).unwrap_err().to_string();
        assert!(
            err.contains("cluster"),
            "expected the cluster-cannot-be-merged rejection, not an unknown-type error, got: {err}"
        );
        assert!(
            !err.contains("unknown archive_type"),
            "type 5 must reach the cluster arm, not fall through to `other`, got: {err}"
        );
    }
    use super::*;
    use crate::cli::{AdvancedOptions, CompressConfig};
    use crate::compression::chunk_directory::{GLOBAL_SENTINEL, StreamRole, read_v5_footer};
    use crate::compression::decompress_impl::read_fixed_header;

    /// Review 2026-09-05, finding 1. The guard tested `n == 0`, so a CRLF file ending in a
    /// bare `\r` — n == 1, short but not zero — passed it. That shard's last chunk had a
    /// SHORTENED decoded-size entry, and once another archive follows it decode emits the
    /// full `\r\n` there while the copied size table still says short: ordinary decode
    /// gains a byte, and NUMA direct-write fails its region check.
    ///
    /// The control matters as much as the refusal — refusing everything would also pass a
    /// test that only asserted `is_err()`.
    #[test]
    fn merge_refuses_a_non_final_shard_short_of_the_line_ending() {
        let td = tempfile::TempDir::new().unwrap();
        let d = td.path();
        let full: &[u8] = b"@r0\r\nACGT\r\n+\r\nIIII\r\n@r1\r\nTGCA\r\n+\r\nJJJJ\r\n";

        let build = |name: &str, bytes: &[u8]| -> std::path::PathBuf {
            let input = d.join(format!("{name}.fastq"));
            std::fs::write(&input, bytes).unwrap();
            let arc = d.join(format!("{name}.qz"));
            crate::compression::compress(&CompressConfig {
                input: vec![input],
                output: arc.clone(),
                working_dir: d.to_path_buf(),
                threads: 1,
                force: true,
                advanced: AdvancedOptions { chunk_records: 2, ..AdvancedOptions::default() },
                ..CompressConfig::default()
            })
            .unwrap();
            arc
        };

        let tail = build("tail", full);
        // 2 = fully terminated (must merge), 1 = bare `\r`, 0 = nothing.
        for keep in [2usize, 1, 0] {
            let head = build(&format!("head{keep}"), &full[..full.len() - (2 - keep)]);
            let merged = d.join(format!("m{keep}.qz"));
            let result = merge_archives_to_path(&[head, tail.clone()], &merged, true);
            if keep == 2 {
                result.expect("a fully terminated non-final shard must still merge");
            } else {
                let err = result.expect_err("short non-final terminator must be refused").to_string();
                assert!(err.contains("terminator byte"), "wrong refusal for keep={keep}: {err}");
            }
        }
    }

    /// A CRC-corrupt source ChunkDecodedSizes table must be rejected by the merge
    /// (via read_chunk_layout's frame-CRC check), never laundered into the output.
    #[test]
    fn merge_rejects_corrupt_source_decoded_sizes_table() {
        let td = tempfile::TempDir::new().unwrap();
        let d = td.path();

        // Build a small single-end archive (chunk_records = 4 → a few chunks).
        let input = d.join("in.fastq");
        let mut s = String::new();
        for i in 0..8 {
            s.push_str(&format!("@r{i}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n"));
        }
        std::fs::write(&input, &s).unwrap();
        let arc = d.join("a.qz");
        let cfg = CompressConfig {
            input: vec![input],
            output: arc.clone(),
            working_dir: d.to_path_buf(),
            threads: 1,
            advanced: AdvancedOptions { chunk_records: 4, ..AdvancedOptions::default() },
            ..CompressConfig::default()
        };
        crate::compression::compress(&cfg).unwrap();

        // Locate the ChunkDecodedSizes table frame via the footer (pub(crate) here).
        let (_, header_end) = read_fixed_header(&arc).unwrap();
        let dir = read_v5_footer(&arc, header_end).unwrap();
        let g = dir
            .entries
            .iter()
            .find(|e| e.chunk_index == GLOBAL_SENTINEL && e.role == StreamRole::ChunkDecodedSizes)
            .expect("single-end archive has a ChunkDecodedSizes global");

        // Flip a byte INSIDE the payload (the 12-byte frame header precedes it).
        let mut bytes = std::fs::read(&arc).unwrap();
        bytes[g.offset as usize + 12] ^= 0xFF;
        let corrupt = d.join("corrupt.qz");
        std::fs::write(&corrupt, &bytes).unwrap();

        // Merge must reject it.
        let out = d.join("out.qz");
        let mut w = std::io::BufWriter::new(std::fs::File::create(&out).unwrap());
        let r = merge_single_end_archives(&[corrupt], &mut w);
        // Pin the failure to the table CRC path (read_chunk_layout's frame-CRC
        // check emits "block frame CRC32 mismatch"), not an unrelated error.
        let err = r.unwrap_err().to_string();
        assert!(err.contains("CRC"), "expected a table CRC failure, got: {err}");
    }

    /// Build a tiny single-end fqz archive (`Fqzcomp` quality, small fqz sub-block
    /// size) so a chunk spans MULTIPLE `Qual` sub-blocks — the production NUMA-shard
    /// shape. `chunk_records = 8`, `quality_ctx_block_size = 2` → many Qual frames.
    fn build_fqz_archive(d: &Path, name: &str, n: usize) -> PathBuf {
        use crate::cli::QualityCompressor;
        let input = d.join(format!("{name}.fastq"));
        let mut s = String::new();
        for i in 0..n {
            // Vary quality so fqz has something to model.
            let q: String = (0..12).map(|j| (b'I' - ((i + j) % 5) as u8) as char).collect();
            s.push_str(&format!("@r{i}\nACGTACGTACGT\n+\n{q}\n"));
        }
        std::fs::write(&input, &s).unwrap();
        let arc = d.join(format!("{name}.qz"));
        let cfg = CompressConfig {
            input: vec![input],
            output: arc.clone(),
            working_dir: d.to_path_buf(),
            threads: 1,
            advanced: AdvancedOptions {
                chunk_records: 8,
                quality_compressor: QualityCompressor::Fqzcomp,
                quality_ctx_block_size: 2,
                ..AdvancedOptions::default()
            },
            ..CompressConfig::default()
        };
        crate::compression::compress(&cfg).unwrap();
        arc
    }

    /// Count `Qual` directory entries belonging to `chunk_index`.
    fn qual_entries_in_chunk(dir: &ChunkDirectory, chunk_index: u32) -> usize {
        dir.entries
            .iter()
            .filter(|e| e.role == StreamRole::Qual && e.chunk_index == chunk_index)
            .count()
    }

    /// The merge must (a) only ever be tested against the production fqz shape where
    /// a chunk spans >1 Qual sub-block, and (b) preserve that shape — every shard's
    /// Qual frames are relocated verbatim, so the merged chunk 0 still has >1 Qual
    /// frame and chunk indices are renumbered contiguously across shards.
    #[test]
    fn merge_preserves_multi_qual_subblocks_per_chunk() {
        let td = tempfile::TempDir::new().unwrap();
        let d = td.path();

        // Shard A: 8 reads → 1 chunk, multiple Qual sub-blocks (qblock = 2).
        let a = build_fqz_archive(d, "fa", 8);
        let (_, header_end_a) = read_fixed_header(&a).unwrap();
        let dir_a = read_v5_footer(&a, header_end_a).unwrap();
        assert!(
            qual_entries_in_chunk(&dir_a, 0) > 1,
            "shard must have >1 Qual sub-block in chunk 0 (production fqz shape); got {}",
            qual_entries_in_chunk(&dir_a, 0)
        );

        // Shard B: 4 reads → 1 chunk, also multiple Qual sub-blocks.
        let b = build_fqz_archive(d, "fb", 4);
        let (_, header_end_b) = read_fixed_header(&b).unwrap();
        let dir_b = read_v5_footer(&b, header_end_b).unwrap();
        assert!(
            qual_entries_in_chunk(&dir_b, 0) > 1,
            "second shard must also have >1 Qual sub-block in chunk 0"
        );

        // Merge the two shards.
        let merged = d.join("merged_fqz.qz");
        let mut w = std::io::BufWriter::new(std::fs::File::create(&merged).unwrap());
        merge_single_end_archives(&[a.clone(), b.clone()], &mut w).unwrap();
        use std::io::Write;
        w.flush().unwrap();
        drop(w);

        // The merged archive must preserve the multi-Qual-per-chunk shape AND
        // renumber chunk indices contiguously (shard B's chunk → merged chunk 1).
        let (_, header_end_m) = read_fixed_header(&merged).unwrap();
        let dir_m = read_v5_footer(&merged, header_end_m).unwrap();
        assert!(
            qual_entries_in_chunk(&dir_m, 0) > 1,
            "merged chunk 0 must retain >1 Qual sub-block; got {}",
            qual_entries_in_chunk(&dir_m, 0)
        );
        assert!(
            qual_entries_in_chunk(&dir_m, 1) > 1,
            "merged chunk 1 (from shard B) must be present with >1 Qual sub-block; got {}",
            qual_entries_in_chunk(&dir_m, 1)
        );
        assert_eq!(
            dir_m.num_chunks,
            dir_a.num_chunks + dir_b.num_chunks,
            "merged num_chunks must equal the sum of the shards'"
        );
        assert_eq!(
            dir_m.num_reads,
            dir_a.num_reads + dir_b.num_reads,
            "merged num_reads must equal the sum of the shards'"
        );

        // Chunk indices present in the merged directory must be exactly 0..num_chunks.
        let mut chunks: Vec<u32> = dir_m
            .entries
            .iter()
            .filter(|e| e.chunk_index != GLOBAL_SENTINEL)
            .map(|e| e.chunk_index)
            .collect();
        chunks.sort_unstable();
        chunks.dedup();
        let expected: Vec<u32> = (0..dir_m.num_chunks).collect();
        assert_eq!(chunks, expected, "merged chunk indices must be contiguous 0..num_chunks");
    }
}
