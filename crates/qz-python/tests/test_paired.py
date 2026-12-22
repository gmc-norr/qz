#!/usr/bin/env python3
"""Roundtrip and routing tests for paired (R1/R2) I/O through the qz Python bindings.

Covers the list-input compress (one path = single-end, two = paired) and the two
paired-decode shapes: split (separate `_R1.fastq`/`_R2.fastq`) and interleaved
(one stream, R1/R2 records alternating).

Also covers `decompress`'s ROUTER: which archive kinds this single-output API
accepts, and the message each rejected kind gets. The binding resolves the kind
once (`ArchiveKind::of`) and hands it to the library, so every one of those
decisions is made from the front header before any decode begins.

Self-contained: synthetic FASTQ, no pytest. Run with the interpreter the `qz`
extension is built into:

    maturin develop -m crates/qz-python/Cargo.toml
    python crates/qz-python/tests/test_paired.py
"""

import os
import sys
import tempfile

import qz


def _write_fastq(path, n, *, mate, read_len=150):
    """Write `n` deterministic reads for one mate. R1 and R2 differ in both the
    header mate field and the sequence, so a mate-swap bug fails the roundtrip."""
    bases = "ACGT"
    with open(path, "w") as fh:
        for i in range(n):
            # vary the sequence by mate so R1 != R2
            seq = "".join(bases[(i * 7 + j + mate) % 4] for j in range(read_len))
            qual = "I" * read_len
            fh.write(f"@read_{i} {mate}:N:0:0\n{seq}\n+\n{qual}\n")


def _read(path):
    with open(path, "rb") as fh:
        return fh.read()


def _records(path):
    """Yield each 4-line FASTQ record (as bytes) from `path`."""
    lines = _read(path).splitlines(keepends=True)
    for i in range(0, len(lines), 4):
        yield b"".join(lines[i : i + 4])


def test_compress_paired_split_roundtrip(work):
    """compress [R1, R2] -> paired archive -> decompress split=True yields
    `<prefix>_R1.fastq` / `<prefix>_R2.fastq` byte-identical to the inputs."""
    r1 = os.path.join(work, "in_R1.fastq")
    r2 = os.path.join(work, "in_R2.fastq")
    _write_fastq(r1, 2000, mate=1)
    _write_fastq(r2, 2000, mate=2)

    arc = os.path.join(work, "sample.qz")
    qz.compress([r1, r2], arc, working_dir=work)

    info = qz.verify(arc, working_dir=work)
    assert info["ok"] is True, info

    prefix = os.path.join(work, "out")
    qz.decompress(arc, prefix, split=True, working_dir=work)

    got1 = _read(prefix + "_R1.fastq")
    got2 = _read(prefix + "_R2.fastq")
    assert got1 == _read(r1), "R1 mismatch after paired split decode"
    assert got2 == _read(r2), "R2 mismatch after paired split decode"


def test_compress_paired_interleaved_roundtrip(work):
    """The same paired archive decodes via interleaved=True to ONE stream with
    R1/R2 records alternating (r0/1, r0/2, r1/1, r1/2, ...)."""
    r1 = os.path.join(work, "i_R1.fastq")
    r2 = os.path.join(work, "i_R2.fastq")
    _write_fastq(r1, 1000, mate=1)
    _write_fastq(r2, 1000, mate=2)

    arc = os.path.join(work, "isample.qz")
    qz.compress([r1, r2], arc, working_dir=work)

    out = os.path.join(work, "interleaved.fastq")
    qz.decompress(arc, out, interleaved=True, working_dir=work)

    expected = b"".join(
        a + b for a, b in zip(_records(r1), _records(r2))
    )
    assert _read(out) == expected, "interleaved decode mismatch"


def test_compress_single_via_one_element_list(work):
    """A one-element list is single-end (same as passing the bare string)."""
    reads = os.path.join(work, "se.fastq")
    _write_fastq(reads, 1000, mate=1)

    arc = os.path.join(work, "se.qz")
    qz.compress([reads], arc, working_dir=work)

    out = os.path.join(work, "se_out.fastq")
    qz.decompress(arc, out, working_dir=work)
    assert _read(out) == _read(reads), "single-end (1-list) roundtrip mismatch"


def test_split_on_single_end_errors(work):
    """split=True is only valid for paired archives; a single-end archive errors
    instead of silently writing one file under a confusing name."""
    reads = os.path.join(work, "se2.fastq")
    _write_fastq(reads, 500, mate=1)
    arc = os.path.join(work, "se2.qz")
    qz.compress(reads, arc, working_dir=work)

    try:
        qz.decompress(arc, os.path.join(work, "p"), split=True, working_dir=work)
        raise AssertionError("expected split=True on a single-end archive to error")
    except RuntimeError:
        pass


def test_interleaved_and_split_mutually_exclusive(work):
    """Passing both interleaved=True and split=True errors (they conflict)."""
    r1 = os.path.join(work, "m_R1.fastq")
    r2 = os.path.join(work, "m_R2.fastq")
    _write_fastq(r1, 500, mate=1)
    _write_fastq(r2, 500, mate=2)
    arc = os.path.join(work, "m.qz")
    qz.compress([r1, r2], arc, working_dir=work)

    try:
        qz.decompress(
            arc, os.path.join(work, "x"), interleaved=True, split=True, working_dir=work
        )
        raise AssertionError("expected interleaved+split to error")
    except RuntimeError:
        pass


def test_paired_without_split_or_interleaved_errors(work):
    """A paired archive through the single-output API, with neither split nor
    interleaved, still errors with a hint (unchanged behavior)."""
    r1 = os.path.join(work, "n_R1.fastq")
    r2 = os.path.join(work, "n_R2.fastq")
    _write_fastq(r1, 500, mate=1)
    _write_fastq(r2, 500, mate=2)
    arc = os.path.join(work, "n.qz")
    qz.compress([r1, r2], arc, working_dir=work)

    try:
        qz.decompress(arc, os.path.join(work, "n_out.fastq"), working_dir=work)
        raise AssertionError("expected paired decode without split/interleaved to error")
    except RuntimeError:
        pass


def _header_only_archive(path, archive_type):
    """Write an 18-byte v5 front header declaring `archive_type`, and nothing else.

    The three rejections below are decided from that one byte, before any decode
    is attempted, so a header is a sufficient fixture for them -- they exercise
    the binding's ROUTER. Building the real thing is not an option here: the
    binding's own `compress` produces only single-end (0) and paired (1); a
    reference (2) or paired-cluster (5) archive needs the `qz` CLI, and this
    suite deliberately has no binary dependency.

    Each test asserts the ROUTER's message, not merely that something raised: a
    truncated header raises `RuntimeError` from the decoder too, so
    `except RuntimeError: pass` alone would stay green with the routing deleted.
    """
    hdr = bytearray(18)
    hdr[0:2] = b"QZ"
    hdr[2] = 5  # ARCHIVE_VERSION_CHUNK_MAJOR
    hdr[3] = archive_type
    hdr[4:8] = (18).to_bytes(4, "little")
    with open(path, "wb") as fh:
        fh.write(bytes(hdr))
    return path


def _expect_message(fn, needle, what):
    try:
        fn()
    except RuntimeError as e:
        if needle not in str(e):
            raise AssertionError(f"{what}: wrong error, got {e!r}") from None
        return
    raise AssertionError(f"{what}: expected an error, got success")


def test_reference_archive_without_split_or_interleaved_errors(work):
    """A paired-reference (type 2) archive reconstructs TWO files, so the
    single-output API rejects it with the CLI/interleaved hint."""
    arc = _header_only_archive(os.path.join(work, "ref.qz"), 2)
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "r_out.fastq"), working_dir=work),
        "reference archives must be decompressed with the CLI",
        "type-2 plain decode",
    )


def test_paired_cluster_archive_errors(work):
    """A paired-cluster (type 5) archive needs two exact `-o` paths, which this
    API cannot express, so it is rejected rather than half-decoded."""
    arc = _header_only_archive(os.path.join(work, "clp.qz"), 5)
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "c_out.fastq"), working_dir=work),
        "paired cluster archives must be decompressed with the CLI",
        "type-5 plain decode",
    )
    # The hint must name the shape the CLI actually accepts for this kind: TWO
    # exact `-o` paths. `-o <prefix>` is the paired/reference rule, and following
    # it here gets the user a second rejection from the CLI.
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "c_out.fastq"), working_dir=work),
        "`qz decompress -o <R1> <R2>`",
        "type-5 plain decode hint",
    )


def test_paired_cluster_split_errors(work):
    """split=True uses `output` as a PREFIX; paired cluster needs two exact
    paths, so it gets its own message rather than the prefix expansion."""
    arc = _header_only_archive(os.path.join(work, "clp2.qz"), 5)
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "c_pfx"), split=True, working_dir=work),
        "not split",
        "type-5 split decode",
    )


# The three tests above pin what the router REJECTS. These four pin the other
# half of the contract: archive kinds/paths the router must let PASS THROUGH
# untouched. Each uses the same header-only fixture, but the assertion is the
# mirror image of `_expect_message`'s usual job: a header-only archive that
# reaches the real decoder fails with the decoder's OWN truncated-header
# message ("Invalid v5 archive: header truncated" -- confirmed empirically,
# not assumed: this is what `compression::FixedHeader::parse_v5` raises for
# every one of these fixtures before any kind-specific decode logic runs), not
# any string from this file's own router. That is what discriminates "passed
# through correctly" from "the router wrongly grew a rejection arm here" --
# asserting only `except RuntimeError` would pass either way, since the
# decoder also raises RuntimeError.


def test_cluster_single_decode_is_not_rejected(work):
    """A single-end cluster (type 3) archive has `output_contract() == Single`,
    so plain decode (no split, no interleaved) must NOT hit any of the router's
    two-mate rejection arms -- there is no dedicated ClusterSingle case in the
    `match kind` block at all, on purpose. This is half of the case the
    deleted `is_reference_single_archive` predicate existed to keep decodable
    (see test_single_reference_decode_is_not_rejected for the other half)."""
    arc = _header_only_archive(os.path.join(work, "cls.qz"), 3)
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "cls_out.fastq"), working_dir=work),
        "Invalid v5 archive: header truncated",
        "type-3 plain decode",
    )


def test_single_reference_decode_is_not_rejected(work):
    """A single-end reference (type 4) archive is likewise single-output
    (`output_contract() == Single`) and must pass through the router
    untouched. Same discriminating technique as the type-3 test above."""
    arc = _header_only_archive(os.path.join(work, "sref.qz"), 4)
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "sref_out.fastq"), working_dir=work),
        "Invalid v5 archive: header truncated",
        "type-4 plain decode",
    )


def test_paired_reference_split_is_not_rejected(work):
    """split=True on a paired-reference (type 2) archive shares the `Prefix`
    output contract with plain paired, so it must reach
    `compression::decompress_with_kind` (-> `reference::decompress_reference`)
    -- not either split rejection ("not split" for `TwoExact`, or "split=True
    is only valid for paired..." for the `Single`/`None` fallback). A
    header-only fixture cannot complete the real reference decode, but which
    error surfaces still discriminates passthrough from a wrongly-added
    reject arm; the real success path (byte-identical R1/R2 after split) is
    exercised by test_compress_paired_split_roundtrip above for the
    plain-paired sibling archive type -- this suite has no `qz` CLI dependency
    to build a genuine reference archive fixture (see `_header_only_archive`'s
    docstring)."""
    arc = _header_only_archive(os.path.join(work, "refsplit.qz"), 2)
    _expect_message(
        lambda: qz.decompress(
            arc, os.path.join(work, "refsplit_pfx"), split=True, working_dir=work
        ),
        "Invalid v5 archive: header truncated",
        "type-2 split decode",
    )


def _legacy_v4_archive(path):
    """An 18-byte v4 front header carrying the legacy paired marker at byte 8
    (0xF0) -- mirrors
    `legacy_archives_are_rejected_with_a_recompress_hint_by_every_entry_point`
    in crates/qz-lib/tests/archive_kind.rs. `ArchiveKind::of` answers `None`
    for this (not v5, so it is not any of the six wire variants), which is the
    same answer it gives for stdin; the binding's router has no `None`-specific
    rejection on plain decode, so the fixture must reach the library's own
    legacy-marker bail."""
    hdr = bytearray(18)
    hdr[0:2] = b"QZ"
    hdr[2] = 4  # ARCHIVE_VERSION (v4, not v5 chunk-major)
    hdr[4:8] = (18).to_bytes(4, "little")
    hdr[8] = 0xF0  # legacy paired marker
    with open(path, "wb") as fh:
        fh.write(bytes(hdr))
    return path


def test_legacy_archive_reaches_recompress_hint(work):
    """A legacy (non-v5) archive classifies as `ArchiveKind::of() == None`.
    Plain decode has no special case for `None` in the router, so it must fall
    through to `compression::decompress_with_kind`'s own legacy-marker bail
    with the actionable recompress hint -- the same message every other entry
    point (`verify`, `decompress_interleaved`, `decompress_to_writer`) gives,
    not a routing-specific or a bare parse-failure message."""
    arc = _legacy_v4_archive(os.path.join(work, "legacy.qz"))
    _expect_message(
        lambda: qz.decompress(arc, os.path.join(work, "legacy_out.fastq"), working_dir=work),
        "legacy archive no longer supported",
        "legacy plain decode",
    )


def main():
    tests = [
        test_compress_paired_split_roundtrip,
        test_compress_paired_interleaved_roundtrip,
        test_compress_single_via_one_element_list,
        test_split_on_single_end_errors,
        test_interleaved_and_split_mutually_exclusive,
        test_paired_without_split_or_interleaved_errors,
        test_reference_archive_without_split_or_interleaved_errors,
        test_paired_cluster_archive_errors,
        test_paired_cluster_split_errors,
        test_cluster_single_decode_is_not_rejected,
        test_single_reference_decode_is_not_rejected,
        test_paired_reference_split_is_not_rejected,
        test_legacy_archive_reaches_recompress_hint,
    ]
    failed = 0
    for t in tests:
        with tempfile.TemporaryDirectory(prefix="qz_paired_test_") as work:
            try:
                t(work)
                print(f"PASS {t.__name__}")
            except Exception as e:  # noqa: BLE001
                failed += 1
                print(f"FAIL {t.__name__}: {e!r}")
                import traceback

                traceback.print_exc()
    if failed:
        print(f"\n{failed} test(s) FAILED")
        sys.exit(1)
    print(f"\nAll {len(tests)} paired tests passed")


if __name__ == "__main__":
    main()
