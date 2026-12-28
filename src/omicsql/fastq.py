"""Streaming FASTQ framing, Phred+33/Phred+64 classification, and Q20/Q30 checks."""

from __future__ import annotations

import gzip
import io
import math
from collections.abc import Iterator
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Literal, TextIO

from omicsql.models import AuditReport, Finding, Severity

_STRICT_DNA = frozenset("ACGTNacgtn")
_IUPAC_DNA = frozenset("ACGTURYSWKMBDHVNacgturyswkmbdhvn")

# Public Illumina TruSeq, Nextera transposase, and small-RNA 12-mer adapter prefixes.
DEFAULT_ADAPTER_SEQUENCES: tuple[str, ...] = (
    "AGATCGGAAGAG",
    "CTGTCTCTTATA",
    "TGGAATTCTCGG",
)


class PhredEncoding(str, Enum):
    PHRED_33 = "PHRED_33"  # Sanger / Illumina 1.8+ (ASCII 33..74 -> Q0..Q41)
    PHRED_33_EXTENDED = "PHRED_33_EXTENDED"  # High-Q Phred+33 up to Q60 (min < 59, max 75..93; >93 overlaps Phred+64)
    SOLEXA_64 = "SOLEXA_64"  # Solexa+64 (min 59..63, max 75..104)
    PHRED_64 = "PHRED_64"  # Illumina 1.3-1.7 (min >= 64, max 75..104)
    AMBIGUOUS_33_OR_64 = "AMBIGUOUS_33_OR_64"  # ASCII 59..74 (valid in Phred+33 Q26..Q41 and Solexa/Phred+64)
    MIXED_OR_CORRUPT = "MIXED_OR_CORRUPT"  # Inconsistent min/max range (e.g. min < 59 and max > 93)
    INVALID_ASCII = "INVALID_ASCII"  # Non-printable ASCII (<33 or >126)
    EMPTY = "EMPTY"


@dataclass(frozen=True, slots=True)
class FastqRecord:
    read_id: str
    header: str
    sequence: str
    quality: str
    record_index: int


@dataclass(frozen=True, slots=True)
class FastqQcPolicy:
    """Quality thresholds for FASTQ checks (use clinical_illumina() for Q30 >= 0.85)."""

    expected_encoding: Literal["auto", "phred33", "phred64"] = "phred33"
    min_q30_ratio: float = 0.80
    min_q20_ratio: float = 0.90
    max_n_ratio: float = 0.05
    min_read_length: int = 20
    disallow_duplicate_read_ids: bool = True
    max_tracked_read_ids: int = 5_000_000
    allow_ambiguous_when_expected_set: bool = True
    strict_acgtn: bool = True
    adapter_sequences: tuple[str, ...] = DEFAULT_ADAPTER_SEQUENCES
    max_adapter_read_ratio: float | None = None
    expected_gc_range: tuple[float, float] | None = None

    @classmethod
    def clinical_illumina(cls) -> FastqQcPolicy:
        return cls(
            min_q30_ratio=0.85,
            min_q20_ratio=0.92,
            min_read_length=50,
            max_adapter_read_ratio=0.05,
            expected_gc_range=(0.35, 0.65),
        )


def classify_phred_bounds(min_ord: int | None, max_ord: int | None) -> PhredEncoding:
    """Classify Phred encoding from observed ASCII ordinal bounds."""
    if min_ord is None or max_ord is None:
        return PhredEncoding.EMPTY
    if min_ord < 33 or max_ord > 126:
        return PhredEncoding.INVALID_ASCII
    if min_ord < 59:
        if max_ord <= 74:
            return PhredEncoding.PHRED_33
        if max_ord <= 93:
            return PhredEncoding.PHRED_33_EXTENDED
        return PhredEncoding.MIXED_OR_CORRUPT
    # ASCII 59..74 overlaps Phred+33 (Q26..Q41) and Solexa/Phred+64 (Q-5..Q10).
    if max_ord <= 74:
        return PhredEncoding.AMBIGUOUS_33_OR_64
    if min_ord < 64:
        if max_ord <= 104:
            return PhredEncoding.SOLEXA_64
        return PhredEncoding.MIXED_OR_CORRUPT
    if max_ord <= 104:
        return PhredEncoding.PHRED_64
    return PhredEncoding.MIXED_OR_CORRUPT


def detect_phred_encoding(quality_strings: Iterator[str] | list[str]) -> tuple[PhredEncoding, int | None, int | None]:
    """Classify Phred encoding across an iterable of FASTQ quality strings."""
    min_ord: int | None = None
    max_ord: int | None = None
    for q in quality_strings:
        if not q:
            continue
        # Use ord() directly so non-ASCII/surrogate code points are never masked into '?'.
        for ch in q:
            cp = ord(ch)
            min_ord = cp if min_ord is None else min(min_ord, cp)
            max_ord = cp if max_ord is None else max(max_ord, cp)
    return classify_phred_bounds(min_ord, max_ord), min_ord, max_ord


def _open_fastq_stream(path: str | Path) -> TextIO:
    p = Path(path)
    with p.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, mode="rt", encoding="ascii", errors="replace")
    return p.open(mode="r", encoding="ascii", errors="replace")


def audit_fastq_stream(
    stream: TextIO,
    *,
    policy: FastqQcPolicy | None = None,
    source_name: str = "<stream>",
) -> AuditReport:
    """Stream-audit a FASTQ text stream for structural integrity, Phred encoding, and Q30 thresholds."""
    cfg = policy or FastqQcPolicy()
    if cfg.expected_gc_range is not None:
        gc_lo, gc_hi = cfg.expected_gc_range
        if gc_lo < 0.0 or gc_hi > 1.0 or gc_lo > gc_hi:
            raise ValueError(f"Invalid expected_gc_range: {cfg.expected_gc_range!r}")

    findings: list[Finding] = []
    allowed_bases = _STRICT_DNA if cfg.strict_acgtn else _IUPAC_DNA
    adapter_motifs = tuple(m.strip().upper() for m in cfg.adapter_sequences if m and m.strip())
    adapter_hits: dict[str, int] = dict.fromkeys(adapter_motifs, 0)

    read_count = 0
    total_bases = 0
    gc_bases = 0
    n_bases = 0
    adapter_contaminated_reads = 0
    gc_mean = 0.0
    gc_m2 = 0.0
    min_read_len: int | None = None
    max_read_len: int | None = None
    min_ord: int | None = None
    max_ord: int | None = None

    # A 128-bin ASCII histogram lets Q20/Q30/mean-Phred be computed after encoding
    # resolution in one streaming pass without retaining read quality strings.
    ascii_hist = [0] * 128
    non_ascii_count = 0

    seen_ids: set[str] = set()
    duplicate_id_count = 0
    read_id_tracking_capped = False
    invalid_base_reads = 0
    short_read_count = 0
    structural_errors = 0

    while True:
        h_line = stream.readline()
        if not h_line:
            break
        # Handle blank/whitespace-only lines at record boundaries:
        # trailing blank lines before EOF are benign; stray blank lines mid-file fail closed.
        if not h_line.strip():
            next_non_blank = ""
            while True:
                peek = stream.readline()
                if not peek:
                    break
                if peek.strip():
                    next_non_blank = peek
                    break
            if not next_non_blank:
                break
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_STRAY_BLANK_LINE",
                    severity=Severity.FAIL,
                    message=f"Stray blank line detected before read index {read_count}.",
                    field="record_index",
                    observed=read_count,
                )
            )
            h_line = next_non_blank

        s_line = stream.readline()
        p_line = stream.readline()
        q_line = stream.readline()

        if not s_line or not p_line or not q_line:
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_TRUNCATED_RECORD",
                    severity=Severity.FAIL,
                    message=f"Truncated 4-line FASTQ record at read index {read_count}.",
                    field="record_index",
                    observed=read_count,
                )
            )
            break

        header = h_line.rstrip("\r\n")
        seq = s_line.rstrip("\r\n")
        plus = p_line.rstrip("\r\n")
        qual = q_line.rstrip("\r\n")

        if not header.startswith("@") or len(header) < 2 or not header[1:].strip():
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_INVALID_HEADER",
                    severity=Severity.FAIL,
                    message=f"Read {read_count}: line 1 must start with '@' followed by a non-empty ID.",
                    field="header",
                    observed=header[:64],
                )
            )
            continue

        read_id = header[1:].split()[0]
        if cfg.disallow_duplicate_read_ids and cfg.max_tracked_read_ids > 0:
            if read_id in seen_ids:
                duplicate_id_count += 1
            elif len(seen_ids) < cfg.max_tracked_read_ids:
                seen_ids.add(read_id)
            else:
                read_id_tracking_capped = True

        if not plus.startswith("+"):
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_INVALID_PLUS_LINE",
                    severity=Severity.FAIL,
                    message=f"Read {read_count} ({read_id}): line 3 must start with '+'.",
                    field="plus_line",
                    observed=plus[:64],
                )
            )
            continue

        plus_rest = plus[1:].strip()
        if plus_rest and plus_rest != header[1:] and plus_rest.split()[0] != read_id:
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_PLUS_HEADER_MISMATCH",
                    severity=Severity.FAIL,
                    message=(
                        f"Read {read_count} ({read_id}): optional identifier on '+' line does not match '@' header."
                    ),
                    field="plus_line",
                    expected=read_id,
                    observed=plus_rest[:64],
                )
            )

        if not seq:
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_EMPTY_SEQUENCE",
                    severity=Severity.FAIL,
                    message=f"Read {read_count} ({read_id}): sequence line is empty.",
                    field="sequence",
                )
            )
            continue

        if len(seq) != len(qual):
            structural_errors += 1
            findings.append(
                Finding(
                    code="FASTQ_SEQ_QUAL_LENGTH_MISMATCH",
                    severity=Severity.FAIL,
                    message=(
                        f"Read {read_count} ({read_id}): sequence length ({len(seq)}) != "
                        f"quality length ({len(qual)})."
                    ),
                    field="quality",
                    expected=len(seq),
                    observed=len(qual),
                )
            )
            continue

        if any(ch not in allowed_bases for ch in seq):
            invalid_base_reads += 1

        read_count += 1
        rlen = len(seq)
        total_bases += rlen
        min_read_len = rlen if min_read_len is None else min(min_read_len, rlen)
        max_read_len = rlen if max_read_len is None else max(max_read_len, rlen)
        if rlen < cfg.min_read_length:
            short_read_count += 1

        seq_upper = seq.upper()
        read_gc_bases = seq_upper.count("G") + seq_upper.count("C")
        gc_bases += read_gc_bases
        n_bases += seq_upper.count("N")

        read_gc = read_gc_bases / rlen
        delta = read_gc - gc_mean
        gc_mean += delta / read_count
        gc_m2 += delta * (read_gc - gc_mean)

        if adapter_motifs:
            hit_any = False
            for motif in adapter_motifs:
                if motif in seq_upper:
                    adapter_hits[motif] += 1
                    hit_any = True
            if hit_any:
                adapter_contaminated_reads += 1

        for ch in qual:
            codepoint = ord(ch)
            min_ord = codepoint if min_ord is None else min(min_ord, codepoint)
            max_ord = codepoint if max_ord is None else max(max_ord, codepoint)
            if codepoint >= 128:
                non_ascii_count += 1
            else:
                ascii_hist[codepoint] += 1

    if read_count == 0 and structural_errors == 0:
        findings.append(
            Finding(
                code="FASTQ_EMPTY_FILE",
                severity=Severity.FAIL,
                message="FASTQ input contains zero valid reads.",
                field="reads",
                observed=0,
            )
        )

    if duplicate_id_count > 0:
        findings.append(
            Finding(
                code="FASTQ_DUPLICATE_READ_IDS",
                severity=Severity.FAIL,
                message=f"Detected {duplicate_id_count} duplicate read identifier(s).",
                field="read_id",
                expected=0,
                observed=duplicate_id_count,
            )
        )

    if read_id_tracking_capped:
        findings.append(
            Finding(
                code="FASTQ_READ_ID_TRACKING_CAPPED",
                severity=Severity.WARN,
                message=(
                    f"Duplicate read-ID tracking reached memory cap ({cfg.max_tracked_read_ids}); "
                    "subsequent unique IDs were not retained in RAM."
                ),
                field="max_tracked_read_ids",
                expected=cfg.max_tracked_read_ids,
                observed=read_count,
            )
        )

    if invalid_base_reads > 0:
        findings.append(
            Finding(
                code="FASTQ_INVALID_BASE",
                severity=Severity.FAIL,
                message=f"Detected invalid nucleotide characters in {invalid_base_reads} read(s).",
                field="sequence",
                expected="ACGTN" if cfg.strict_acgtn else "IUPAC DNA",
                observed=invalid_base_reads,
            )
        )

    if short_read_count > 0:
        findings.append(
            Finding(
                code="FASTQ_READ_TOO_SHORT",
                severity=Severity.FAIL,
                message=(
                    f"{short_read_count} read(s) fell below minimum length threshold ({cfg.min_read_length} bp)."
                ),
                field="read_length",
                expected=f">= {cfg.min_read_length}",
                observed=min_read_len,
            )
        )

    if non_ascii_count > 0:
        findings.append(
            Finding(
                code="FASTQ_NON_PRINTABLE_QUAL",
                severity=Severity.FAIL,
                message=f"Detected {non_ascii_count} non-ASCII quality byte(s).",
                field="quality",
                expected="ASCII 33..126",
                observed=non_ascii_count,
            )
        )

    detected_encoding = classify_phred_bounds(min_ord, max_ord)
    resolved_offset: int | None = None

    if detected_encoding is PhredEncoding.INVALID_ASCII and non_ascii_count == 0:
        findings.append(
            Finding(
                code="FASTQ_NON_PRINTABLE_QUAL",
                severity=Severity.FAIL,
                message=f"Quality ASCII range [{min_ord}, {max_ord}] violates printable bounds [33, 126].",
                field="quality",
                expected="33..126",
                observed=f"{min_ord}..{max_ord}",
            )
        )
    elif detected_encoding is PhredEncoding.MIXED_OR_CORRUPT:
        findings.append(
            Finding(
                code="FASTQ_PHRED_MIXED_CONTAMINATION",
                severity=Severity.FAIL,
                message=(
                    f"Quality ASCII range [{min_ord}, {max_ord}] is inconsistent with any single "
                    "Phred standard (suspected mixed Phred+33/+64 contamination)."
                ),
                field="phred_encoding",
                observed=f"ASCII {min_ord}..{max_ord}",
            )
        )
    elif detected_encoding is PhredEncoding.AMBIGUOUS_33_OR_64:
        if cfg.expected_encoding == "auto":
            findings.append(
                Finding(
                    code="FASTQ_PHRED_AMBIGUOUS",
                    severity=Severity.FAIL,
                    message=(
                        "All quality scores fall in ASCII 59..74 (';'..'J'), which overlaps "
                        "Phred+33 (Q26..Q41) and Solexa/Phred+64 (Q-5..Q10). Supply explicit expected_encoding."
                    ),
                    field="phred_encoding",
                    observed=f"ASCII {min_ord}..{max_ord}",
                )
            )
        else:
            resolved_offset = 33 if cfg.expected_encoding == "phred33" else 64
            findings.append(
                Finding(
                    code="FASTQ_PHRED_AMBIGUOUS_RESOLVED_BY_POLICY",
                    severity=Severity.WARN if cfg.allow_ambiguous_when_expected_set else Severity.FAIL,
                    message=(
                        f"ASCII range [{min_ord}, {max_ord}] overlaps Phred+33 and Phred+64; "
                        f"evaluated under explicit policy '{cfg.expected_encoding}'."
                    ),
                    field="phred_encoding",
                    expected=cfg.expected_encoding,
                    observed=detected_encoding.value,
                )
            )
    elif detected_encoding in {PhredEncoding.PHRED_33, PhredEncoding.PHRED_33_EXTENDED}:
        resolved_offset = 33
        if cfg.expected_encoding == "phred64":
            findings.append(
                Finding(
                    code="FASTQ_PHRED_ENCODING_MISMATCH",
                    severity=Severity.FAIL,
                    message="Observed Phred+33 quality scores contradict expected Phred+64 policy.",
                    field="phred_encoding",
                    expected="phred64",
                    observed=detected_encoding.value,
                )
            )
    elif detected_encoding in {PhredEncoding.PHRED_64, PhredEncoding.SOLEXA_64}:
        resolved_offset = 64
        if cfg.expected_encoding == "phred33":
            findings.append(
                Finding(
                    code="FASTQ_PHRED_ENCODING_MISMATCH",
                    severity=Severity.FAIL,
                    message=(
                        f"Observed legacy {detected_encoding.value} quality encoding contradicts "
                        "expected Phred+33 policy (Phred+64 vs Phred+33 offset mismatch)."
                    ),
                    field="phred_encoding",
                    expected="phred33",
                    observed=detected_encoding.value,
                )
            )

    q20_bases = 0
    q30_bases = 0
    phred_sum = 0
    q20_ratio: float | None = None
    q30_ratio: float | None = None
    mean_phred: float | None = None

    if resolved_offset is not None and total_bases > 0 and non_ascii_count == 0:
        for ascii_val, count in enumerate(ascii_hist):
            if count == 0:
                continue
            q_score = ascii_val - resolved_offset
            phred_sum += q_score * count
            if q_score >= 20:
                q20_bases += count
            if q_score >= 30:
                q30_bases += count
        q20_ratio = q20_bases / total_bases
        q30_ratio = q30_bases / total_bases
        mean_phred = phred_sum / total_bases

        if q30_ratio < cfg.min_q30_ratio:
            findings.append(
                Finding(
                    code="FASTQ_Q30_BELOW_THRESHOLD",
                    severity=Severity.FAIL,
                    message=(
                        f"Q30 base fraction ({q30_ratio:.4f}) is below threshold "
                        f"({cfg.min_q30_ratio:.4f})."
                    ),
                    field="q30_ratio",
                    expected=f">= {cfg.min_q30_ratio}",
                    observed=round(q30_ratio, 6),
                )
            )
        if q20_ratio < cfg.min_q20_ratio:
            findings.append(
                Finding(
                    code="FASTQ_Q20_BELOW_THRESHOLD",
                    severity=Severity.FAIL,
                    message=(
                        f"Q20 base fraction ({q20_ratio:.4f}) is below threshold "
                        f"({cfg.min_q20_ratio:.4f})."
                    ),
                    field="q20_ratio",
                    expected=f">= {cfg.min_q20_ratio}",
                    observed=round(q20_ratio, 6),
                )
            )

    n_ratio = (n_bases / total_bases) if total_bases > 0 else 0.0
    gc_ratio = (gc_bases / total_bases) if total_bases > 0 else 0.0
    adapter_read_ratio = (adapter_contaminated_reads / read_count) if read_count > 0 else 0.0
    read_gc_std = math.sqrt(gc_m2 / read_count) if read_count > 0 else 0.0
    gc_shift_from_expected: float | None = None

    if n_ratio > cfg.max_n_ratio:
        findings.append(
            Finding(
                code="FASTQ_N_RATE_EXCEEDED",
                severity=Severity.FAIL,
                message=f"Ambiguous N-base fraction ({n_ratio:.4f}) exceeds policy limit ({cfg.max_n_ratio:.4f}).",
                field="n_ratio",
                expected=f"<= {cfg.max_n_ratio}",
                observed=round(n_ratio, 6),
            )
        )

    if cfg.max_adapter_read_ratio is not None and read_count > 0 and adapter_read_ratio > cfg.max_adapter_read_ratio:
        findings.append(
            Finding(
                code="FASTQ_ADAPTER_CONTAMINATION",
                severity=Severity.FAIL,
                message=(
                    f"Adapter-containing read fraction ({adapter_read_ratio:.4f}) exceeds limit "
                    f"({cfg.max_adapter_read_ratio:.4f})."
                ),
                field="adapter_read_ratio",
                expected=f"<= {cfg.max_adapter_read_ratio}",
                observed=round(adapter_read_ratio, 6),
            )
        )

    if cfg.expected_gc_range is not None and total_bases > 0:
        gc_lo, gc_hi = cfg.expected_gc_range
        gc_shift_from_expected = gc_ratio - ((gc_lo + gc_hi) / 2.0)
        if gc_ratio < gc_lo or gc_ratio > gc_hi:
            findings.append(
                Finding(
                    code="FASTQ_GC_BIAS_OUT_OF_RANGE",
                    severity=Severity.FAIL,
                    message=(
                        f"GC fraction ({gc_ratio:.4f}) is outside expected bounds "
                        f"[{gc_lo:.4f}, {gc_hi:.4f}]."
                    ),
                    field="gc_ratio",
                    expected=f"[{gc_lo}, {gc_hi}]",
                    observed=round(gc_ratio, 6),
                )
            )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="fastq.qc",
        findings=tuple(findings),
        summary={
            "source": source_name,
            "reads": read_count,
            "total_bases": total_bases,
            "min_read_length": min_read_len,
            "max_read_length": max_read_len,
            "detected_encoding": detected_encoding.value,
            "resolved_phred_offset": resolved_offset,
            "ascii_min": min_ord,
            "ascii_max": max_ord,
            "q20_bases": q20_bases,
            "q30_bases": q30_bases,
            "q20_ratio": round(q20_ratio, 6) if q20_ratio is not None else None,
            "q30_ratio": round(q30_ratio, 6) if q30_ratio is not None else None,
            "mean_phred": round(mean_phred, 4) if mean_phred is not None else None,
            "gc_ratio": round(gc_ratio, 6),
            "mean_read_gc": round(gc_mean, 6) if read_count > 0 else None,
            "read_gc_std": round(read_gc_std, 6) if read_count > 0 else None,
            "gc_shift_from_expected": round(gc_shift_from_expected, 6) if gc_shift_from_expected is not None else None,
            "adapter_contaminated_reads": adapter_contaminated_reads,
            "adapter_read_ratio": round(adapter_read_ratio, 6),
            "adapter_hits_by_motif": {k: v for k, v in adapter_hits.items() if v > 0},
            "n_ratio": round(n_ratio, 6),
            "tracked_read_ids": len(seen_ids),
            "read_id_tracking_capped": read_id_tracking_capped,
        },
    )


def audit_fastq_text(text: str, *, policy: FastqQcPolicy | None = None) -> AuditReport:
    """Audit an in-memory FASTQ string."""
    return audit_fastq_stream(io.StringIO(text), policy=policy, source_name="<memory>")


def audit_fastq_file(path: str | Path, *, policy: FastqQcPolicy | None = None) -> AuditReport:
    """Stream-audit a plain .fastq or gzip-compressed .fastq.gz file."""
    p = Path(path)
    with _open_fastq_stream(p) as fh:
        return audit_fastq_stream(fh, policy=policy, source_name=p.name)
