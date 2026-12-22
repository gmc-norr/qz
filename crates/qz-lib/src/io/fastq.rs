use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// A single FASTQ record with byte-oriented fields.
///
/// Fields are stored as `Vec<u8>` rather than `String` because FASTQ data is
/// ASCII and most operations work on raw bytes (compression, hashing, output).
/// This avoids unnecessary UTF-8 validation when constructing records from
/// decompressed byte streams.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastqRecord {
    pub id: Vec<u8>,
    pub sequence: Vec<u8>,
    pub quality: Option<Vec<u8>>,
}

impl FastqRecord {
    /// Create a new FASTQ record
    pub fn new(id: Vec<u8>, sequence: Vec<u8>, quality: Option<Vec<u8>>) -> Self {
        Self {
            id,
            sequence,
            quality,
        }
    }
}

/// Which terminator a FASTQ/FASTA file ends its lines with.
///
/// An archive records ONE of these in its front header and re-emits it on decode,
/// so `qz compress | qz decompress` is byte-identical for CRLF input instead of
/// quietly converting it to LF. A file that MIXES the two cannot be described by a
/// single flag, so [`FastqReader`] refuses it rather than pick one and rewrite the
/// other — silently changing bytes is the failure this exists to prevent.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LineEnding {
    /// `\n`
    Lf,
    /// `\r\n`
    Crlf,
}

impl LineEnding {
    /// The bytes to write after each emitted line.
    pub fn bytes(self) -> &'static [u8] {
        match self {
            LineEnding::Lf => b"\n",
            LineEnding::Crlf => b"\r\n",
        }
    }
}

/// The exact bytes that terminated one line.
///
/// Distinct from [`LineEnding`], which is the ONE terminator an archive records for a
/// whole file. A single line can also end with no terminator at all, or with only the
/// `\r` of a CRLF, when the file ends mid-terminator. Decode reproduces those by
/// emitting a PREFIX of the file's line ending, so the length here is what the v5
/// footer carries.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum LineTerminator {
    /// Ran to EOF with nothing after it.
    None,
    /// `\n`.
    Lf,
    /// `\r\n`.
    CrLf,
    /// A lone `\r`. Only reachable at EOF, where the `\n` never arrived.
    BareCr,
    /// A run of CR/LF bytes that is not a single terminator, e.g. `\r\r\n`. Refused:
    /// re-emitting a prefix of the file's line ending cannot reproduce it.
    Malformed,
}

impl LineTerminator {
    /// Classify the CR/LF run that followed a line.
    ///
    /// CLASSIFYING, not counting, is the whole point: `\r\n` and `\r\r` are both two bytes
    /// and `\n` and `\r` are both one, yet only one of each pair can be reproduced by
    /// emitting a prefix of the file's line ending. Anything that merely counts these bytes
    /// will re-emit the wrong ones at the same length — invisible to a length check, and
    /// invisible to any checksum taken over reconstructed fields rather than raw bytes.
    pub(crate) fn classify(run: &[u8]) -> LineTerminator {
        match run {
            b"" => LineTerminator::None,
            b"\n" => LineTerminator::Lf,
            b"\r\n" => LineTerminator::CrLf,
            b"\r" => LineTerminator::BareCr,
            _ => LineTerminator::Malformed,
        }
    }

    /// How many bytes this terminator occupied in the input.
    pub(crate) fn len(self) -> usize {
        match self {
            LineTerminator::None | LineTerminator::Malformed => 0,
            LineTerminator::Lf | LineTerminator::BareCr => 1,
            LineTerminator::CrLf => 2,
        }
    }

    /// Which file-wide line ending this line implies, if any.
    ///
    /// A bare `\r` implies CRLF: it is the first half of one. An absent terminator
    /// implies nothing — a line that ran to EOF cannot tell LF from CRLF.
    pub(crate) fn line_ending(self) -> Option<LineEnding> {
        match self {
            LineTerminator::Lf => Some(LineEnding::Lf),
            LineTerminator::CrLf | LineTerminator::BareCr => Some(LineEnding::Crlf),
            LineTerminator::None | LineTerminator::Malformed => None,
        }
    }
}

/// Which form the FASTQ `+` separator line takes.
///
/// The line is either a bare `+` or a `+` followed by a verbatim copy of the record
/// id (the canonical SRA form, e.g. `@SRR001666.1 …` / `+SRR001666.1 …`). qz used to
/// read it only far enough to check the `+` and then throw the rest away, so an
/// archive of such a file decoded to bare `+` lines — not byte-identical, and deep
/// verify could not see it because its CRC is taken over the RECONSTRUCTED bytes.
///
/// Anything else (a `+` line carrying its own unrelated comment) cannot be described
/// by one archive flag, so [`FastqReader`] refuses it rather than silently drop it.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum PlusLine {
    /// `+`
    Bare,
    /// `+` followed by the record id verbatim (without the leading `@`).
    RepeatsId,
}

/// The input's incidental text formatting, reproduced verbatim on decode.
///
/// One struct rather than two loose parameters: both values are decided in the same
/// place, travel the same path, and are written to the same flags byte. Passing them
/// separately invites a call site that updates one and forgets the other.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct TextLayout {
    pub line_ending: LineEnding,
    pub plus_line: PlusLine,
    /// FASTA sequence-line wrap width; 0 when not wrapped (and always 0 for FASTQ).
    ///
    /// Unlike the other two fields this does NOT come from the front header — it is a
    /// whole-file fact, so it is carried in the v5 footer and stamped onto the layout by
    /// the decode plan. Default 0 emits one sequence line per record, which is what every
    /// archive written before the field existed meant.
    pub fasta_wrap: u16,
    /// The stored record headers carry FASTQ's `@` and decode must swap it for `>`.
    ///
    /// True only for an archive that is FASTA on OUTPUT because quality was dropped from
    /// FASTQ input. False when the input was itself FASTA — its headers already start
    /// with `>` and must be emitted verbatim. One flag used to mean both, so decode
    /// swapped unconditionally and silently rewrote the first byte of a FASTA header that
    /// did not have one.
    pub headers_are_fastq: bool,
}

impl Default for TextLayout {
    /// LF with a bare `+` — what every archive written before these flags existed
    /// used, so this default decodes those exactly as it always did.
    fn default() -> Self {
        Self {
            line_ending: LineEnding::Lf,
            plus_line: PlusLine::Bare,
            fasta_wrap: 0,
            headers_are_fastq: false,
        }
    }
}

impl TextLayout {
    /// The bytes to write after each emitted line.
    pub fn nl(self) -> &'static [u8] {
        self.line_ending.bytes()
    }
}

/// Classify a file's text layout by reading only its first record.
///
/// Cheap enough to call at header-write time, and sound: [`FastqReader`] refuses a
/// file whose terminator changes partway, so the first record settles it for the
/// whole file. Returns `None` for an empty file (or one unterminated line), which
/// callers treat as LF — an archive with no line to re-emit cannot be wrong either way.
pub fn peek_text_layout(path: impl AsRef<Path>, is_fasta: bool) -> Result<TextLayout> {
    let mut r = FastqReader::from_path(path, is_fasta)?;
    r.next()?;
    Ok(r.text_layout())
}

/// Classify a PAIRED input's text layout, requiring both mates to agree.
///
/// A v5 archive carries ONE line-ending flag for both mates (`FLAG_CRLF`), so a pair
/// whose mates disagree is not representable. Rewriting one mate to match the other
/// would silently change bytes in the file the user did not ask to convert, so this
/// refuses instead and names the one-liner that fixes it.
///
/// Every paired compress path must go through this rather than sniffing `input[0]`
/// alone. Reference-paired did the latter and stamped R1's ending onto the archive,
/// so decode re-emitted R2 with terminators it never had — measured at 3,999 invented
/// CR bytes over 1,000 real read pairs, with compress, decompress AND deep verify all
/// exiting 0.
pub fn peek_paired_text_layout(
    r1: impl AsRef<Path>,
    r2: impl AsRef<Path>,
    is_fasta: bool,
) -> Result<TextLayout> {
    let a = peek_text_layout(r1, is_fasta)?;
    let b = peek_text_layout(r2, is_fasta)?;
    if a != b {
        anyhow::bail!(
            "R1 and R2 use different line endings ({:?} vs {:?}). A paired archive \
             records ONE line ending, so qz will not rewrite one mate to match the \
             other. Normalize both files first (e.g. `dos2unix`).",
            a,
            b
        );
    }
    Ok(a)
}

/// Fast FASTQ reader with buffering and optional gzip support
pub struct FastqReader<R: BufRead> {
    reader: R,
    is_fasta: bool,
    buffer: Vec<u8>,
    bom_checked: bool,
    /// The terminator established by the first terminated line, then enforced.
    /// `None` until a line with a terminator has been read.
    line_ending: Option<LineEnding>,
    /// The `+` separator form established by the first record, then enforced.
    /// `None` until a record has been read (and always `None` for FASTA).
    plus_line: Option<PlusLine>,
    /// Byte length of the terminator on the most recently consumed line.
    ///
    /// After EOF this is the FINAL line's length — the fact the v5 footer carries so
    /// decode can stop inventing a terminator the input never had. `u8::MAX` before
    /// any line is read, so reading it too early is obviously wrong rather than
    /// plausibly `1`.
    last_terminator_len: u8,
    /// FASTA sequence-line wrap width, learned from the first record that HAS a wrapped
    /// sequence and enforced on every record after. `None` while nothing has been wrapped
    /// yet, which stays the answer for a flat (one-line-per-record) FASTA.
    fasta_wrap: Option<u16>,
    /// Longest sequence line seen while `fasta_wrap` was still `None`.
    ///
    /// A wrap width learned LATER must be at least this: the first record's sequence is
    /// routinely shorter than the wrap width and so looks unwrapped, which is fine, but a
    /// line already emitted LONGER than the width would mean the file is not uniformly
    /// wrapped and the archive could not reproduce it.
    max_line_before_wrap: usize,
    /// Longest sequence line seen anywhere in the file, wrapped or not.
    ///
    /// Distinct from `max_line_before_wrap`, which STOPS accumulating once a width is
    /// known because its only job is the "an earlier record is longer than the width"
    /// refusal. This one keeps going, because `qz merge` needs the whole-file maximum to
    /// decide whether adopting another shard's width would re-wrap a record here.
    fasta_max_line: usize,
}

// Enum to hold either a plain file reader, gzipped reader, stdin reader, or a plain
// file bounded to a byte range (the NUMA byte-range compress worker).
pub enum FileReader {
    Plain(BufReader<std::fs::File>),
    Gzipped(BufReader<MultiGzDecoder<BufReader<std::fs::File>>>),
    Stdin(BufReader<std::io::Stdin>),
    StdinGzipped(BufReader<MultiGzDecoder<BufReader<std::io::Stdin>>>),
    /// A plain file seeked to a start offset and limited to a byte length — yields the
    /// records in `[start, end)` (the range is record-aligned by the splitter).
    Bounded(BufReader<std::io::Take<std::fs::File>>),
}

impl Read for FileReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        match self {
            FileReader::Plain(r) => r.read(buf),
            FileReader::Gzipped(r) => r.read(buf),
            FileReader::Stdin(r) => r.read(buf),
            FileReader::StdinGzipped(r) => r.read(buf),
            FileReader::Bounded(r) => r.read(buf),
        }
    }
}

impl BufRead for FileReader {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        match self {
            FileReader::Plain(r) => r.fill_buf(),
            FileReader::Gzipped(r) => r.fill_buf(),
            FileReader::Stdin(r) => r.fill_buf(),
            FileReader::StdinGzipped(r) => r.fill_buf(),
            FileReader::Bounded(r) => r.fill_buf(),
        }
    }

    fn consume(&mut self, amt: usize) {
        match self {
            FileReader::Plain(r) => r.consume(amt),
            FileReader::Gzipped(r) => r.consume(amt),
            FileReader::Stdin(r) => r.consume(amt),
            FileReader::StdinGzipped(r) => r.consume(amt),
            FileReader::Bounded(r) => r.consume(amt),
        }
    }
}

impl FastqReader<FileReader> {
    /// Open a FASTQ file (auto-detects gzip), or read from stdin if path is `-`.
    pub fn from_path_or_stdin(path: impl AsRef<Path>, is_fasta: bool) -> Result<Self> {
        if crate::cli::is_stdio_path(path.as_ref()) {
            return Self::from_stdin(is_fasta);
        }
        Self::from_path(path, is_fasta)
    }

    /// Open a FASTQ file (auto-detects gzip)
    pub fn from_path(path: impl AsRef<Path>, is_fasta: bool) -> Result<Self> {
        let file = std::fs::File::open(path.as_ref())
            .with_context(|| format!("Failed to open file: {}", path.as_ref().display()))?;

        // Check if file is gzipped by reading magic bytes
        let mut buffered = BufReader::with_capacity(4 * 1024 * 1024, file);
        let is_gzipped = {
            let peek = buffered.fill_buf()?;
            peek.len() >= 2 && peek[0] == 0x1f && peek[1] == 0x8b
        };

        let reader = if is_gzipped {
            let decoder = MultiGzDecoder::new(buffered);
            FileReader::Gzipped(BufReader::new(decoder))
        } else {
            FileReader::Plain(buffered)
        };

        Ok(Self::new(reader, is_fasta))
    }

    /// Open a PLAIN (non-gzipped) FASTQ file bounded to the byte range `[start, end)`.
    ///
    /// The range MUST be record-aligned (the NUMA byte-range splitter guarantees this),
    /// so the reader yields whole records only. Used by the byte-range reference compress
    /// worker — the parallel to single-end/paired's `file.take()` bounded readers. Gzip is
    /// not supported here (gzipped reference sharding is rejected upstream).
    pub fn from_range(
        path: impl AsRef<Path>,
        start: u64,
        end: u64,
        is_fasta: bool,
    ) -> Result<Self> {
        use std::io::Seek;
        let mut file = std::fs::File::open(path.as_ref())
            .with_context(|| format!("Failed to open file: {}", path.as_ref().display()))?;
        file.seek(std::io::SeekFrom::Start(start))
            .with_context(|| format!("seek to {start} in {}", path.as_ref().display()))?;
        let bounded = file.take(end.saturating_sub(start));
        let reader = FileReader::Bounded(BufReader::with_capacity(4 * 1024 * 1024, bounded));
        Ok(Self::new(reader, is_fasta))
    }

    /// Read FASTQ from stdin (auto-detects gzip)
    pub fn from_stdin(is_fasta: bool) -> Result<Self> {
        let mut buffered = BufReader::with_capacity(4 * 1024 * 1024, std::io::stdin());
        let is_gzipped = {
            let peek = buffered.fill_buf()?;
            peek.len() >= 2 && peek[0] == 0x1f && peek[1] == 0x8b
        };

        let reader = if is_gzipped {
            let decoder = MultiGzDecoder::new(buffered);
            FileReader::StdinGzipped(BufReader::new(decoder))
        } else {
            FileReader::Stdin(buffered)
        };

        Ok(Self::new(reader, is_fasta))
    }
}

impl<R: BufRead> FastqReader<R> {
    /// Create a new FASTQ reader from any BufRead type
    pub fn new(reader: R, is_fasta: bool) -> Self {
        Self {
            reader,
            is_fasta,
            buffer: Vec::with_capacity(512), // Pre-allocate for typical read lengths
            bom_checked: false,
            fasta_wrap: None,
            max_line_before_wrap: 0,
            fasta_max_line: 0,
            line_ending: None,
            plus_line: None,
            last_terminator_len: u8::MAX,
        }
    }

    /// Byte length of the terminator on the final line this reader consumed.
    ///
    /// Call after `next()` has returned `Ok(None)`; before that it is `u8::MAX`.
    /// Deliberately NOT part of [`TextLayout`]: that struct is rebuilt on decode from
    /// front-header flags, which have no room for this value, so a field there would
    /// be permanently wrong on the decode side with no type-level signal.
    pub fn final_terminator_len(&self) -> u8 {
        self.last_terminator_len
    }

    /// The line terminator this file uses, or `None` if no terminated line has been
    /// read yet (an empty file, or a single line with no trailing newline). Callers
    /// that write the archive header read this after the prelude chunk.
    pub fn line_ending(&self) -> Option<LineEnding> {
        self.line_ending
    }

    /// The text layout this file uses. Fields not yet established (an empty file, or
    /// FASTA, which has no `+` line) fall back to [`TextLayout::default`] — a layout
    /// with nothing to reproduce cannot be reproduced wrongly.
    pub fn text_layout(&self) -> TextLayout {
        let d = TextLayout::default();
        TextLayout {
            line_ending: self.line_ending.unwrap_or(d.line_ending),
            plus_line: self.plus_line.unwrap_or(d.plus_line),
            fasta_wrap: self.fasta_wrap_width(),
            headers_are_fastq: false,
        }
    }

    /// Classify this record's `+` line AND hold the file to one form throughout.
    /// `self.buffer` holds the trimmed separator line; `id` is the record's id line
    /// (with its leading `@`).
    fn observe_plus_line(&mut self, id: &[u8]) -> Result<()> {
        let seen = if self.buffer.len() == 1 {
            PlusLine::Bare
        } else if self.buffer.len() == id.len() && self.buffer[1..] == id[1..] {
            PlusLine::RepeatsId
        } else {
            anyhow::bail!(
                "Invalid FASTQ: the '+' line for {:?} is neither a bare '+' nor a copy \
                 of the record id. An archive records ONE '+' form, so qz will not drop \
                 a comment it cannot put back. Got: {:?}",
                String::from_utf8_lossy(id),
                String::from_utf8_lossy(&self.buffer)
            );
        };
        match self.plus_line {
            None => self.plus_line = Some(seen),
            Some(known) if known != seen => anyhow::bail!(
                "Invalid FASTQ: this file mixes '+' separator forms (a bare '+' and a \
                 '+' repeating the id). An archive records ONE form, so qz will not \
                 guess and rewrite the others."
            ),
            Some(_) => {}
        }
        Ok(())
    }

    /// Trim trailing `\n` and `\r` from the buffer in-place and report exactly which
    /// bytes were removed.
    ///
    /// A line comes from `read_until(b'\n')`, so at most one `\n` can be present and
    /// it is last. That leaves four reproducible shapes plus one that is not:
    /// `""` (ran to EOF), `"\n"`, `"\r\n"`, and `"\r"` (a CRLF file whose final `\n`
    /// never arrived). Anything else — `"\r\r\n"`, `"\r\r"` — is bytes decode cannot
    /// put back, because the archive records ONE line ending and re-emits a prefix of
    /// it. Classifying rather than counting is the point: `"\r\r"` and `"\r\n"` are
    /// both two bytes, and only one of them is reproducible.
    #[inline]
    fn trim_newline(buf: &mut Vec<u8>) -> LineTerminator {
        let mut cut = buf.len();
        while cut > 0 && matches!(buf[cut - 1], b'\n' | b'\r') {
            cut -= 1;
        }
        let term = LineTerminator::classify(&buf[cut..]);
        buf.truncate(cut);
        term
    }

    /// Trim the buffer's terminator AND hold the file to one terminator throughout.
    ///
    /// This is the single choke point every line passes through, so the invariant
    /// cannot be bypassed by adding a read path that forgets to check — the same
    /// reason the cluster strand-bits check lives inside its decoder.
    #[inline]
    fn trim_newline_tracked(&mut self) -> Result<usize> {
        let term = Self::trim_newline(&mut self.buffer);
        if term == LineTerminator::Malformed {
            anyhow::bail!(
                "Invalid FASTQ: a line ends with a run of CR/LF bytes that is neither \
                 an LF nor a CRLF terminator (e.g. \"\\r\\r\\n\"). An archive records ONE \
                 line ending and reproduces the input byte for byte, so qz will not \
                 silently drop the extra bytes. Normalize the file first \
                 (e.g. `dos2unix`) and compress that."
            );
        }
        // Recorded for EVERY line; after EOF this holds the FINAL line's length, which
        // is the fact the v5 footer carries. A bare `\r` records 1, which is what makes
        // an unterminated-CRLF file reproducible — a boolean could not express it.
        self.last_terminator_len = term.len() as u8;
        let seen = term.line_ending();
        match (self.line_ending, seen) {
            // No terminator (last line at EOF) tells us nothing — leave the state.
            (_, None) => {}
            (None, Some(e)) => self.line_ending = Some(e),
            (Some(known), Some(e)) if known != e => {
                anyhow::bail!(
                    "Invalid FASTQ: mixed line endings — this file starts with {} but \
                     later uses {}. An archive records ONE line ending, so qz will not \
                     guess and silently rewrite the others. Normalize the file first \
                     (e.g. `dos2unix`) and compress that.",
                    match known {
                        LineEnding::Lf => "LF",
                        LineEnding::Crlf => "CRLF",
                    },
                    match e {
                        LineEnding::Lf => "LF",
                        LineEnding::Crlf => "CRLF",
                    }
                );
            }
            (Some(_), Some(_)) => {}
        }
        Ok(self.buffer.len())
    }

    /// Read the next FASTQ record.
    ///
    /// Not an `Iterator::next` (it returns `Result<Option<_>>` for fallible,
    /// lazy reads), so the trait-confusion lint doesn't apply.
    /// The FASTA sequence-line wrap width, or 0 if the file is not wrapped.
    ///
    /// Read after the whole input has been consumed — the width is a FILE fact, and the
    /// first record's sequence is routinely shorter than the width, so no prefix of the
    /// file can answer it. This is why it lives in the v5 footer, not the front header.
    pub fn fasta_wrap_width(&self) -> u16 {
        self.fasta_wrap.unwrap_or(0)
    }

    /// The longest FASTA sequence line in the whole input, or 0 if there are none.
    ///
    /// Read after the whole input has been consumed. For a wrapped file this equals
    /// `fasta_wrap_width()`; for a flat one it is the longest single-line sequence, which
    /// is bounded by `crate::limits::FASTQ_RECORD_MAX_BYTES` (63 MiB) and so always fits
    /// a `u32`.
    pub fn fasta_max_line(&self) -> u32 {
        // Unchecked truncating cast, made safe only by `FASTQ_RECORD_MAX_BYTES` (63 MiB,
        // enforced per-record in `compression::mod`) capping every line this field can
        // ever hold well below `u32::MAX`. Assert the invariant here rather than trust it
        // silently.
        debug_assert!(
            self.fasta_max_line <= u32::MAX as usize,
            "fasta_max_line {} does not fit u32 — FASTQ_RECORD_MAX_BYTES no longer bounds it",
            self.fasta_max_line
        );
        self.fasta_max_line as u32
    }

    /// Hold every FASTA record to ONE wrap width, so decode can rebuild the line breaks.
    ///
    /// A wrapped record is `k` full lines of width `w` followed by a last line of 1..=w.
    /// The width is learned from the first record that actually wraps (has 2+ lines) and
    /// enforced on every record after, in both directions:
    ///
    ///   * a later record wrapping at a DIFFERENT width is refused;
    ///   * a single-line record longer than the width is refused (it should have wrapped);
    ///   * a line seen BEFORE the width was known must not exceed it either, which is the
    ///     case a first-record-only peek cannot catch.
    ///
    /// Everything qz can reproduce is accepted; anything else is refused rather than
    /// silently reflowed onto one line, which is what it used to do.
    fn observe_fasta_wrap(&mut self, line_lens: &[usize], id: &[u8]) -> Result<()> {
        let name = || String::from_utf8_lossy(&id[..id.len().min(48)]).into_owned();
        // Accumulate before any refusal: every line the reader accepts counts, and the
        // refusals below only reject files that will not be stored at all.
        if let Some(&longest) = line_lens.iter().max() {
            self.fasta_max_line = self.fasta_max_line.max(longest);
        }
        // An empty sequence LINE cannot be told apart from "no sequence line at all" once
        // the sequence is stored unwrapped, and the two differ by a byte. Refuse rather
        // than pick one and hand back a file that is a newline off.
        if line_lens.contains(&0) {
            anyhow::bail!(
                "Invalid FASTA: record {} has an empty sequence line. qz stores sequences \
                 unwrapped and cannot tell that apart from a record with no sequence at \
                 all, so it will not guess. Remove the blank line.",
                name()
            );
        }
        if line_lens.len() >= 2 {
            let w = line_lens[0];
            if line_lens[..line_lens.len() - 1].iter().any(|&l| l != w) {
                anyhow::bail!(
                    "Invalid FASTA: record {} is not uniformly wrapped (line lengths {:?}). \
                     qz reproduces its input byte for byte and stores ONE wrap width, so it \
                     will not silently reflow the sequence onto a single line. Rewrap the \
                     file to a fixed width first, e.g. `seqkit seq -w 60`.",
                    name(),
                    &line_lens[..line_lens.len().min(8)]
                );
            }
            let last = line_lens[line_lens.len() - 1];
            if last > w {
                anyhow::bail!(
                    "Invalid FASTA: record {} ends with a {last}-byte line, longer than its \
                     {w}-byte wrap width. Rewrap the file to a fixed width first, e.g. \
                     `seqkit seq -w {w}`.",
                    name()
                );
            }
            let w16 = u16::try_from(w).map_err(|_| {
                anyhow::anyhow!(
                    "Invalid FASTA: wrap width {w} exceeds the 65535 qz can store. \
                     Rewrap narrower first, e.g. `seqkit seq -w 60`."
                )
            })?;
            match self.fasta_wrap {
                None => {
                    if self.max_line_before_wrap > w {
                        anyhow::bail!(
                            "Invalid FASTA: an earlier record has a {}-byte sequence line, \
                             longer than the {w}-byte wrap width first seen at record {}. \
                             The file is not uniformly wrapped. Rewrap it first, e.g. \
                             `seqkit seq -w {w}`.",
                            self.max_line_before_wrap,
                            name()
                        );
                    }
                    self.fasta_wrap = Some(w16);
                }
                Some(known) if known == w16 => {}
                Some(known) => anyhow::bail!(
                    "Invalid FASTA: mixed wrap widths — this file wraps at {known} but record \
                     {} wraps at {w}. An archive stores ONE wrap width. Rewrap the file to \
                     one width first, e.g. `seqkit seq -w {known}`.",
                    name()
                ),
            }
        } else if let Some(&only) = line_lens.first() {
            // One line: it cannot establish a width, but it must not CONTRADICT one.
            match self.fasta_wrap {
                Some(w) if only > usize::from(w) => anyhow::bail!(
                    "Invalid FASTA: record {} has a {only}-byte sequence on one line, longer \
                     than this file's {w}-byte wrap width. Rewrap the file first, e.g. \
                     `seqkit seq -w {w}`.",
                    name()
                ),
                Some(_) => {}
                None => self.max_line_before_wrap = self.max_line_before_wrap.max(only),
            }
        }
        Ok(())
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<Option<FastqRecord>> {
        // Read ID line (read_until avoids UTF-8 validation overhead of read_line).
        //
        // This used to SKIP blank lines — a trailing `\n\n` at EOF or a stray blank line
        // between records — to be lenient like seqkit/BioPython. But qz is not a parser
        // that reports what it read; it reproduces its input BYTE FOR BYTE, and there is
        // no field in which a skipped line could be recorded. So "lenient" meant compress
        // exited 0 and the archive decoded SHORT of the input: measured 33 bytes in, 32
        // out for one blank line between two records.
        //
        // Refuse instead. Same call as the `+id` separator, mixed line endings and a
        // malformed CR run: qz does not silently rewrite a file it cannot reproduce.
        // Straight-line, not a loop: there is nothing left to skip past.
        let id = {
            self.buffer.clear();
            let bytes_read = self.reader.read_until(b'\n', &mut self.buffer)?;
            if bytes_read == 0 {
                return Ok(None); // EOF
            }
            // A UTF-8 BOM (EF BB BF) is not FASTQ. qz used to DROP it, which cost three
            // bytes: measured 35 in, 32 out, with compress exiting 0. Refuse — there is no
            // field to record it in, and a misleading "expected '+' separator" further down
            // (the reason it was stripped at all) is better answered by naming the BOM here.
            if !self.bom_checked {
                self.bom_checked = true;
                if self.buffer.starts_with(&[0xEF, 0xBB, 0xBF]) {
                    anyhow::bail!(
                        "Invalid FASTQ: the file starts with a UTF-8 BOM (EF BB BF). qz \
                         reproduces its input byte for byte and has nowhere to record a BOM, \
                         so it will not silently drop one. Strip it first, e.g. \
                         `tail -c +4 IN > OUT`."
                    );
                }
            }
            self.trim_newline_tracked()?;
            if self.buffer.is_empty() {
                anyhow::bail!(
                    "Invalid FASTQ: a blank line where a record header was expected. qz \
                     reproduces its input byte for byte and has nowhere to record a blank \
                     line, so it will not silently drop one. This also covers a file that \
                     ends with two newlines. Strip the blank lines first, e.g. \
                     `grep -v '^$' IN > OUT`."
                );
            }
            self.buffer.clone()
        };

        if self.is_fasta {
            // A FASTA header MUST start with '>'. Decode USED TO rewrite the first byte to
            // '>' unconditionally (`assemble_fastq_record` swaps the sigil so a no-quality
            // archive built from FASTQ input emits FASTA), so a header that never had one
            // came back CHANGED: measured `Xr` in, `>r` out, with both compress and
            // decompress exiting 0. The rewrite preserved length, so neither the
            // `ChunkDecodedSizes` table nor any size check could see it.
            //
            // The swap is now gated on `FLAG_HEADERS_ARE_FASTQ`, so a genuine FASTA archive
            // (no such flag) no longer rewrites the sigil at all. This refusal is kept as
            // defence in depth rather than the only protection: same call as the BOM, blank
            // lines and mixed line endings — qz reproduces its input byte for byte, and this
            // input is not FASTA.
            if !id.starts_with(b">") {
                anyhow::bail!(
                    "Invalid FASTA: record header {:?} does not start with '>'. qz \
                     reproduces its input byte for byte and decode always emits '>', so it \
                     will not silently rewrite the first byte. Check that this really is a \
                     FASTA file, or drop --fasta.",
                    String::from_utf8_lossy(&id[..id.len().min(48)])
                );
            }
            // Multi-line FASTA: a record's sequence is every line up to the next
            // record header ('>') or EOF. Peek the first byte of each line via the
            // buffered reader rather than consuming it, so a header line stays for
            // the next record. Building from an EMPTY sequence (rather than reading
            // one line up front) means a header immediately followed by another
            // header yields an empty-sequence record instead of swallowing the next
            // header as this record's sequence — the latter would drop a record and
            // corrupt bytes (a losslessness violation).
            let mut sequence = Vec::new();
            let mut line_lens: Vec<usize> = Vec::new();
            loop {
                let stop = {
                    let peek = self
                        .reader
                        .fill_buf()
                        .context("Invalid FASTA: error reading sequence continuation")?;
                    peek.is_empty() || peek[0] == b'>'
                };
                if stop {
                    break;
                }
                self.buffer.clear();
                self.reader.read_until(b'\n', &mut self.buffer)?;
                self.trim_newline_tracked()?;
                line_lens.push(self.buffer.len());
                sequence.extend_from_slice(&self.buffer);
            }
            self.observe_fasta_wrap(&line_lens, &id)?;
            return Ok(Some(FastqRecord::new(id, sequence, None)));
        }

        // Read sequence line (FASTQ: exactly one sequence line per record)
        self.buffer.clear();
        self.reader
            .read_until(b'\n', &mut self.buffer)
            .context("Invalid FASTQ: missing sequence line")?;
        self.trim_newline_tracked()?;
        let sequence = self.buffer.clone();

        // Read and validate separator line ('+')
        self.buffer.clear();
        let sep_bytes = self
            .reader
            .read_until(b'\n', &mut self.buffer)
            .context("Invalid FASTQ: missing '+' line")?;
        if sep_bytes == 0 {
            anyhow::bail!("Invalid FASTQ: unexpected EOF at '+' separator line");
        }
        if self.buffer.first() != Some(&b'+') {
            // Error path: do NOT enforce the line-ending invariant here — the record is
            // already invalid and a terminator complaint would mask the real cause.
            let _ = Self::trim_newline(&mut self.buffer);
            anyhow::bail!(
                "Invalid FASTQ: expected '+' separator line, got {:?}",
                String::from_utf8_lossy(&self.buffer)
            );
        }
        // The '+' line is a real line: track its terminator, then record whether it is
        // bare or repeats the id so the decoder can put back exactly what was there.
        self.trim_newline_tracked()?;
        self.observe_plus_line(&id)?;

        // Read quality line
        self.buffer.clear();
        let qual_bytes = self
            .reader
            .read_until(b'\n', &mut self.buffer)
            .context("Invalid FASTQ: missing quality line")?;
        if qual_bytes == 0 {
            anyhow::bail!("Invalid FASTQ: unexpected EOF at quality line");
        }
        self.trim_newline_tracked()?;
        let quality = self.buffer.clone();

        // Validate sequence and quality lengths match
        if quality.len() != sequence.len() {
            anyhow::bail!(
                "Invalid FASTQ: sequence length ({}) != quality length ({}) for read {}",
                sequence.len(),
                quality.len(),
                String::from_utf8_lossy(&id)
            );
        }

        Ok(Some(FastqRecord::new(id, sequence, Some(quality))))
    }
}

#[cfg(test)]
mod line_ending_tests {
    use super::*;

    fn read_all(data: &[u8]) -> (Vec<FastqRecord>, Option<LineEnding>) {
        let mut r = FastqReader::new(std::io::Cursor::new(data.to_vec()), false);
        let mut out = Vec::new();
        while let Some(rec) = r.next().unwrap() {
            out.push(rec);
        }
        (out, r.line_ending())
    }

    #[test]
    fn line_ending_is_observed_and_the_record_bytes_are_identical_either_way() {
        // The archive stores ONE line-ending flag, so the reader has to report which
        // terminator the file used. The record payload must not differ between the
        // two — a `\r` leaking into a sequence would corrupt the data.
        let lf = b"@r1\nACGT\n+\nIIII\n";
        let crlf = b"@r1\r\nACGT\r\n+\r\nIIII\r\n";
        let (a, ea) = read_all(lf);
        let (b, eb) = read_all(crlf);
        assert_eq!(ea, Some(LineEnding::Lf));
        assert_eq!(eb, Some(LineEnding::Crlf));
        assert_eq!(a, b, "the parsed records must not depend on the terminator");
        assert_eq!(a[0].sequence, b"ACGT");
    }

    #[test]
    fn a_file_with_no_terminator_at_eof_reports_the_ending_it_did_use() {
        // The last line of a file often has no terminator. That must not erase or
        // contradict what the earlier lines established.
        let (_, e) = read_all(b"@r1\r\nACGT\r\n+\r\nIIII");
        assert_eq!(e, Some(LineEnding::Crlf));
    }

    /// Read every record and report the FINAL line's terminator length.
    fn final_terminator_len(data: &[u8]) -> u8 {
        let mut r = FastqReader::new(std::io::Cursor::new(data.to_vec()), false);
        while r.next().unwrap().is_some() {}
        r.final_terminator_len()
    }

    #[test]
    fn the_final_lines_terminator_length_is_recorded() {
        // Decode re-emits a PREFIX of the file's line ending, so this length is the
        // whole fix: 0 invents nothing, 1 on a CRLF file emits a bare `\r`.
        // A boolean cannot express that middle case, which is why this is a count.
        for (name, data, want) in [
            ("lf, terminated",     &b"@r1\nACGT\n+\nIIII\n"[..],           1u8),
            ("lf, unterminated",   &b"@r1\nACGT\n+\nIIII"[..],             0),
            ("crlf, terminated",   &b"@r1\r\nACGT\r\n+\r\nIIII\r\n"[..],   2),
            ("crlf, half a crlf",  &b"@r1\r\nACGT\r\n+\r\nIIII\r"[..],     1),
            ("crlf, unterminated", &b"@r1\r\nACGT\r\n+\r\nIIII"[..],       0),
            // Multi-record: the value must come from the LAST line, not the first.
            // `peek_text_layout` reads only record 1 and so can never carry this.
            ("multi-record, unterminated",
             &b"@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nJJJJ"[..],              0),
            ("multi-record, terminated",
             &b"@r1\nACGT\n+\nIIII\n@r2\nTTTT\n+\nJJJJ\n"[..],            1),
        ] {
            assert_eq!(final_terminator_len(data), want, "{name}");
        }
    }

    #[test]
    fn a_terminator_that_is_not_one_line_ending_is_refused() {
        // "\r\r\n" is three bytes. The archive records ONE line ending and re-emits a
        // prefix of it, so those bytes cannot be put back — decode would write "\r\n"
        // and silently lose one. Refuse instead. Note this is NOT an EOF-only case:
        // it corrupts a line in the middle of a file, where no footer field can help.
        for data in [
            &b"@r1\r\r\nACGT\r\n+\r\nIIII\r\n"[..], // mid-file
            &b"@r1\r\nACGT\r\n+\r\nIIII\r\r"[..],   // at EOF: two bytes, but not "\r\n"
        ] {
            let mut r = FastqReader::new(std::io::Cursor::new(data.to_vec()), false);
            let err = loop {
                match r.next() {
                    Ok(Some(_)) => continue,
                    Ok(None) => panic!("expected a refusal, got a clean EOF"),
                    Err(e) => break e,
                }
            };
            let msg = err.to_string();
            assert!(msg.contains("CR/LF"), "the error must name the bytes, got: {msg}");
            assert!(
                msg.contains("dos2unix") || msg.contains("ormali"),
                "the error must say what to do, got: {msg}"
            );
        }
    }

    #[test]
    fn mixed_line_endings_are_refused_rather_than_silently_rewritten() {
        // One flag cannot describe a file that mixes terminators. Normalizing it is
        // a silent byte change, which is exactly what the byte-identical claim
        // forbids — so refuse, and say what to do about it.
        let mut r = FastqReader::new(
            std::io::Cursor::new(b"@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\nACGT\n+\nIIII\n".to_vec()),
            false,
        );
        r.next().unwrap();
        let err = r
            .next()
            .expect_err("a file mixing CRLF and LF must be refused");
        let msg = err.to_string();
        assert!(msg.contains("line ending"), "got: {msg}");
        assert!(
            msg.contains("dos2unix") || msg.contains("normali"),
            "the error must tell the user what to do, got: {msg}"
        );
    }
}

#[cfg(test)]
mod plus_line_tests {
    use super::*;

    fn read_all(data: &[u8]) -> Result<(Vec<FastqRecord>, TextLayout)> {
        let mut r = FastqReader::new(std::io::Cursor::new(data.to_vec()), false);
        let mut out = Vec::new();
        while let Some(rec) = r.next()? {
            out.push(rec);
        }
        Ok((out, r.text_layout()))
    }

    #[test]
    fn plus_form_is_observed_and_the_records_are_identical_either_way() {
        let bare = b"@r1 x\nACGT\n+\nIIII\n";
        let echo = b"@r1 x\nACGT\n+r1 x\nIIII\n";
        let (a, la) = read_all(bare).unwrap();
        let (b, lb) = read_all(echo).unwrap();
        assert_eq!(la.plus_line, PlusLine::Bare);
        assert_eq!(lb.plus_line, PlusLine::RepeatsId);
        assert_eq!(a, b, "the parsed records must not depend on the '+' form");
    }

    #[test]
    fn a_plus_line_that_is_neither_bare_nor_the_id_is_refused() {
        // One flag describes two forms. A third would be silently dropped, which is
        // the byte-identity break this whole mechanism exists to prevent.
        let mut r = FastqReader::new(
            std::io::Cursor::new(b"@r1\nACGT\n+some other comment\nIIII\n".to_vec()),
            false,
        );
        let err = r.next().expect_err("an unrepresentable '+' comment must be refused");
        let msg = err.to_string();
        assert!(msg.contains("'+' line"), "got: {msg}");
    }

    #[test]
    fn mixing_plus_forms_within_one_file_is_refused() {
        let mut r = FastqReader::new(
            std::io::Cursor::new(b"@r1\nACGT\n+r1\nIIII\n@r2\nACGT\n+\nIIII\n".to_vec()),
            false,
        );
        r.next().unwrap();
        let err = r.next().expect_err("mixed '+' forms must be refused");
        assert!(err.to_string().contains("'+' separator forms"), "got: {err}");
    }

    #[test]
    fn a_plus_line_matching_the_id_only_in_length_is_not_treated_as_a_repeat() {
        // Same length, different bytes — a prefix/length check alone would misclassify
        // it as a repeat and then re-emit the WRONG text on decode.
        let mut r = FastqReader::new(
            std::io::Cursor::new(b"@abc\nACGT\n+xyz\nIIII\n".to_vec()),
            false,
        );
        assert!(r.next().is_err(), "a same-length non-matching '+' must not pass as a repeat");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn test_fastq_parsing() {
        let data = b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);

        let record1 = reader.next().unwrap().unwrap();
        assert_eq!(record1.id, b"@read1");
        assert_eq!(record1.sequence, b"ACGT");
        assert_eq!(record1.quality, Some(b"IIII".to_vec()));

        let record2 = reader.next().unwrap().unwrap();
        assert_eq!(record2.id, b"@read2");
        assert!(reader.next().unwrap().is_none());
    }

    /// Blank lines used to be SKIPPED, to be lenient like seqkit/BioPython. But qz
    /// reproduces its input byte for byte and has no field in which a skipped line could be
    /// recorded, so "lenient" meant compress exited 0 and the archive decoded SHORT:
    /// measured 33 bytes in, 32 out for one blank line between two records.
    ///
    /// Refusing is the fix. The reader must not silently rewrite a file it cannot reproduce.
    #[test]
    fn test_a_blank_line_between_records_is_refused() {
        let data = b"@read1\nACGT\n+\nIIII\n\n@read2\nTGCA\n+\nJJJJ\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);

        // The first record is intact and must still be returned.
        let r1 = reader.next().unwrap().unwrap();
        assert_eq!(r1.id, b"@read1");
        let err = reader.next().unwrap_err().to_string();
        assert!(err.contains("blank line"), "{err}");
    }

    /// The same rule at EOF: a file ending in two newlines has a trailing blank line, and
    /// dropping it costs exactly one byte.
    #[test]
    fn test_a_trailing_blank_line_is_refused() {
        let data = b"@read1\nACGT\n+\nIIII\n\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        assert_eq!(reader.next().unwrap().unwrap().id, b"@read1");
        let err = reader.next().unwrap_err().to_string();
        assert!(err.contains("blank line"), "{err}");
    }

    /// The control: a file ending in ONE newline is the ordinary case and must still work.
    /// Without this, refusing everything would also pass the two tests above.
    #[test]
    fn test_a_single_trailing_newline_is_still_fine() {
        let data = b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nJJJJ\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        assert_eq!(reader.next().unwrap().unwrap().id, b"@read1");
        assert_eq!(reader.next().unwrap().unwrap().id, b"@read2");
        assert!(reader.next().unwrap().is_none());
    }

    #[test]
    fn test_invalid_separator() {
        let data = b"@read1\nACGT\nBAD_LINE\nIIII\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        let result = reader.next();
        assert!(
            result.is_err(),
            "Should reject FASTQ with invalid '+' separator"
        );
    }

    #[test]
    fn test_length_mismatch() {
        let data = b"@read1\nACGT\n+\nIII\n"; // quality shorter than sequence
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        let result = reader.next();
        assert!(
            result.is_err(),
            "Should reject FASTQ with mismatched lengths"
        );
    }

    #[test]
    fn test_empty_file() {
        let data = b"";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        assert!(reader.next().unwrap().is_none());
    }

    #[test]
    fn test_fasta_parsing() {
        let data = b">seq1\nACGT\n>seq2\nTGCA\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, true);

        let record1 = reader.next().unwrap().unwrap();
        assert_eq!(record1.id, b">seq1");
        assert_eq!(record1.sequence, b"ACGT");
        assert!(record1.quality.is_none());
    }

    #[test]
    fn test_fasta_multiline_sequence() {
        // Standard wrapped FASTA: a sequence split across multiple lines must be
        // concatenated into one record, and a `>` line starts the next record.
        let data = b">seq1\nACGT\nGGCC\nTT\n>seq2\nAAAA\nCCCC\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, true);

        let r1 = reader.next().unwrap().unwrap();
        assert_eq!(r1.id, b">seq1");
        assert_eq!(r1.sequence, b"ACGTGGCCTT");
        assert!(r1.quality.is_none());

        let r2 = reader.next().unwrap().unwrap();
        assert_eq!(r2.id, b">seq2");
        assert_eq!(r2.sequence, b"AAAACCCC");

        assert!(reader.next().unwrap().is_none());
    }

    #[test]
    fn test_fasta_multiline_last_record_no_trailing_newline() {
        let data = b">s\nAC\nGT"; // no trailing newline
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, true);
        let r = reader.next().unwrap().unwrap();
        assert_eq!(r.id, b">s");
        assert_eq!(r.sequence, b"ACGT");
        assert!(reader.next().unwrap().is_none());
    }

    #[test]
    fn test_fasta_empty_sequence_record_not_merged() {
        // A FASTA record whose header is immediately followed by the next
        // record's header has an EMPTY sequence. It must be returned as its own
        // record — not silently merged with the following record (which would
        // drop a record and mangle its bytes: a losslessness violation).
        let data = b">seq1\n>seq2\nACGT\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, true);

        let r1 = reader.next().unwrap().unwrap();
        assert_eq!(r1.id, b">seq1");
        assert_eq!(r1.sequence, b"", "empty-sequence record must not absorb the next header");

        let r2 = reader.next().unwrap().unwrap();
        assert_eq!(r2.id, b">seq2");
        assert_eq!(r2.sequence, b"ACGT");

        assert!(reader.next().unwrap().is_none());
    }

    #[test]
    fn test_fasta_trailing_empty_sequence_record() {
        // An empty-sequence record at EOF (header with no following sequence).
        let data = b">only\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, true);
        let r = reader.next().unwrap().unwrap();
        assert_eq!(r.id, b">only");
        assert_eq!(r.sequence, b"");
        assert!(reader.next().unwrap().is_none());
    }

    #[test]
    fn test_crlf_line_endings() {
        // Windows-style CRLF must not appear in the stored bytes.
        let data = b"@r1\r\nACGT\r\n+\r\nIIII\r\n@r2\r\nTGCA\r\n+\r\nJJJJ\r\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        let r1 = reader.next().unwrap().unwrap();
        assert_eq!(r1.id, b"@r1");
        assert_eq!(r1.sequence, b"ACGT");
        assert_eq!(r1.quality, Some(b"IIII".to_vec()));
        let r2 = reader.next().unwrap().unwrap();
        assert_eq!(r2.id, b"@r2");
        assert_eq!(r2.sequence, b"TGCA");
        assert_eq!(r2.quality, Some(b"JJJJ".to_vec()));
        assert!(reader.next().unwrap().is_none());
    }

    /// A UTF-8 BOM used to be STRIPPED, so that the first id did not start with garbage and
    /// the next record's '+' check did not fail confusingly. But stripping it cost three
    /// bytes: measured 35 in, 32 out, compress exiting 0. Naming the BOM answers the
    /// confusing-message problem without dropping anything.
    #[test]
    fn test_a_utf8_bom_is_refused() {
        let mut data = vec![0xEF, 0xBB, 0xBF];
        data.extend_from_slice(b"@r1\nACGT\n+\nIIII\n");
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        let err = reader.next().unwrap_err().to_string();
        assert!(err.contains("BOM"), "the error must name the BOM, got: {err}");
    }

    /// Every FASTA refusal must carry a corrective one-liner, not just a diagnosis.
    /// Outside review found five that named the problem and left the user stuck; the
    /// commit message had promised all of them carried a fix. Drives them all through the
    /// reader so a new refusal added without a hint fails here.
    #[test]
    fn every_fasta_refusal_names_a_fix() {
        for (name, input) in [
            ("irregular wrapping", &b">a\nACGT\nAC\nACGT\n"[..]),
            ("last line too long", &b">a\nAC\nACGT\n"[..]),
            ("mixed widths", &b">a\nACGT\nAC\n>b\nAC\nA\n"[..]),
            ("earlier line too long", &b">a\nACGTAC\n>b\nACGT\nAC\n"[..]),
            ("later single line too long", &b">a\nACGT\nAC\n>b\nACGTACGT\n"[..]),
        ] {
            let cursor = BufReader::new(Cursor::new(input.to_vec()));
            let mut reader = FastqReader::new(cursor, true);
            let mut err = None;
            loop {
                match reader.next() {
                    Ok(Some(_)) => continue,
                    Ok(None) => break,
                    Err(e) => {
                        err = Some(e.to_string());
                        break;
                    }
                }
            }
            let err = err.unwrap_or_else(|| panic!("{name}: expected a refusal, got none"));
            assert!(
                err.contains("seqkit seq -w"),
                "{name}: refusal gives no corrective command: {err}"
            );
        }
    }

    /// A FASTA header that does not start with '>' must be REFUSED, not silently
    /// rewritten. Decode's `assemble_fastq_record` pushes '>' and copies `header[1..]`,
    /// so `Xr` came back as `>r` — same length, so no size check could catch it, and
    /// both compress and decompress exited 0. Found by outside review, reproduced end to
    /// end before this guard existed.
    #[test]
    fn test_a_fasta_header_without_a_gt_sigil_is_refused() {
        let cursor = BufReader::new(Cursor::new(b"Xr\nAC\nGT\n".to_vec()));
        let mut reader = FastqReader::new(cursor, true);
        let err = reader.next().unwrap_err().to_string();
        assert!(
            err.contains("does not start with '>'"),
            "the error must name the missing sigil, got: {err}"
        );
    }

    /// Control: an ordinary FASTA file is unaffected — the guard must not reject the
    /// normal form, which is what a refusal-shaped bug looks like.
    #[test]
    fn test_an_ordinary_fasta_header_is_unaffected() {
        let cursor = BufReader::new(Cursor::new(b">r\nAC\nGT\n>s\nAC\nGT\n".to_vec()));
        let mut reader = FastqReader::new(cursor, true);
        assert_eq!(reader.next().unwrap().unwrap().id, b">r");
        assert_eq!(reader.next().unwrap().unwrap().id, b">s");
        assert!(reader.next().unwrap().is_none());
    }

    /// Control: FASTQ is NOT affected — its header is stored and re-emitted verbatim, so
    /// a `@`-less FASTQ header round-trips byte-identically and must keep doing so. This
    /// pins the scope of the guard above to the FASTA path (verified end to end).
    #[test]
    fn test_a_fastq_header_without_an_at_sigil_is_still_accepted() {
        let cursor = BufReader::new(Cursor::new(b"Xr1\nACGT\n+\nIIII\n".to_vec()));
        let mut reader = FastqReader::new(cursor, false);
        assert_eq!(reader.next().unwrap().unwrap().id, b"Xr1");
    }

    /// Control: the same file WITHOUT the BOM must parse. The BOM check runs once, on the
    /// first line only, so it must not reject an ordinary file.
    #[test]
    fn test_a_file_without_a_bom_is_unaffected() {
        let data = b"@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nJJJJ\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        assert_eq!(reader.next().unwrap().unwrap().id, b"@r1");
        assert_eq!(reader.next().unwrap().unwrap().id, b"@r2");
    }

    #[test]
    fn test_truncated_at_quality_line() {
        // EOF in the middle of a record must error, not silently emit a partial record.
        let data = b"@r1\nACGT\n+\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        assert!(reader.next().is_err(), "truncated quality line must error");
    }

    #[test]
    fn test_truncated_at_separator() {
        let data = b"@r1\nACGT\n";
        let cursor = BufReader::new(Cursor::new(data));
        let mut reader = FastqReader::new(cursor, false);
        assert!(
            reader.next().is_err(),
            "truncated separator line must error"
        );
    }

    #[test]
    fn reads_all_records_from_multi_member_gzip() {
        use flate2::{Compression, write::GzEncoder};
        use std::io::Write;
        let recs: [&[u8]; 2] = [b"@r1\nACGT\n+\nIIII\n", b"@r2\nTTTT\n+\nIIII\n"];
        let mut blob = Vec::new();
        for rec in recs {
            let mut e = GzEncoder::new(Vec::new(), Compression::default());
            e.write_all(rec).unwrap();
            blob.extend_from_slice(&e.finish().unwrap());
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("multi.fastq.gz");
        std::fs::write(&path, &blob).unwrap();
        let mut reader = FastqReader::from_path(&path, false).unwrap();
        let mut ids = Vec::new();
        while let Some(rec) = reader.next().unwrap() {
            ids.push(rec.id.clone());
        }
        assert_eq!(ids, vec![b"@r1".to_vec(), b"@r2".to_vec()]);
    }

    /// The longest sequence LINE over the whole file, which `qz merge` needs to prove that
    /// adopting another shard's wrap width would not re-wrap any record here.
    ///
    /// For a wrapped file it equals the wrap width; for a flat one it is the longest single
    /// sequence. It must keep accumulating AFTER a width is known, which is what separates it
    /// from `max_line_before_wrap`.
    #[test]
    fn fasta_max_line_is_the_longest_line_over_the_whole_file() {
        // Flat: no record wraps, so width is 0 and the longest line is 6.
        let mut r = FastqReader::new(
            BufReader::new(Cursor::new(b">a\nACG\n>b\nACGTAC\n>c\nAC\n".to_vec())),
            true,
        );
        while r.next().unwrap().is_some() {}
        assert_eq!(r.fasta_wrap_width(), 0, "a flat file establishes no width");
        assert_eq!(r.fasta_max_line(), 6, "longest flat line");

        // Wrapped at 4: the maximum line equals the width, including lines seen AFTER the
        // width was established.
        let mut r = FastqReader::new(
            BufReader::new(Cursor::new(b">a\nACGT\nAC\n>b\nACGT\nACGT\nA\n".to_vec())),
            true,
        );
        while r.next().unwrap().is_some() {}
        assert_eq!(r.fasta_wrap_width(), 4);
        assert_eq!(r.fasta_max_line(), 4, "a wrapped file's max line IS its width");

        // No sequence lines at all.
        let mut r = FastqReader::new(BufReader::new(Cursor::new(b">a\n>b\n".to_vec())), true);
        while r.next().unwrap().is_some() {}
        assert_eq!(r.fasta_max_line(), 0, "no sequence lines means no maximum");
    }

    /// Change 1 sizes each record at the reader's LIVE wrap width, which is 0 until some
    /// record establishes one. That is only exact because a record staged at width 0 can
    /// never be longer than the width established later: `fastq_output_len` yields
    /// `lines_before_last = 1` at width 0 AND at width W only while `seq_len <= W`.
    ///
    /// This test pins the refusal that makes that true. Without it, `>a` below would be
    /// staged as one line (6 bytes + one terminator) and later emitted as two lines at
    /// width 4, and the size table would be short by exactly one terminator per such
    /// record — silently, because sequential decode never consults the table.
    #[test]
    fn a_pre_width_record_longer_than_the_later_width_is_refused() {
        // Record `a` is a single 6-byte sequence line, so it establishes no width and
        // only accumulates `max_line_before_wrap = 6`. Record `b` wraps at 4, which is
        // SHORTER than 6 — so `a` could not have been emitted at width 4.
        let input = b">a\nACGTAC\n>b\nACGT\nAC\n".to_vec();
        let cursor = BufReader::new(Cursor::new(input));
        let mut reader = FastqReader::new(cursor, true);

        let mut err = None;
        loop {
            match reader.next() {
                Ok(Some(_)) => continue,
                Ok(None) => break,
                Err(e) => {
                    err = Some(e.to_string());
                    break;
                }
            }
        }

        let err = err.expect("a pre-width 6-byte line under a later width of 4 must be refused");
        assert!(
            err.contains("an earlier record has a 6-byte sequence line"),
            "must name the offending earlier line, got: {err}"
        );
        assert!(
            err.contains("4-byte wrap width"),
            "must name the width that contradicts it, got: {err}"
        );
        assert!(
            err.contains("seqkit seq -w 4"),
            "must name the corrective command, got: {err}"
        );
    }
}
