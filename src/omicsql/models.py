"""Core data models and canonical JSON serialization for omicsql."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from dataclasses import field as dc_field
from enum import Enum
from typing import Any


class Severity(str, Enum):
    PASS = "PASS"
    WARN = "WARN"
    FAIL = "FAIL"


@dataclass(frozen=True, slots=True)
class Finding:
    code: str
    severity: Severity
    message: str
    field: str | None = None
    expected: Any = None
    observed: Any = None
    details: dict[str, Any] = dc_field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "code": self.code,
            "severity": self.severity.value,
            "message": self.message,
        }
        if self.field is not None:
            payload["field"] = self.field
        if self.expected is not None:
            payload["expected"] = self.expected
        if self.observed is not None:
            payload["observed"] = self.observed
        if self.details:
            payload["details"] = self.details
        return payload


@dataclass(frozen=True, slots=True)
class AuditReport:
    ok: bool
    module: str
    findings: tuple[Finding, ...] = ()
    summary: dict[str, Any] = dc_field(default_factory=dict)

    @property
    def error_codes(self) -> tuple[str, ...]:
        return tuple(f.code for f in self.findings if f.severity is Severity.FAIL)

    @property
    def warning_codes(self) -> tuple[str, ...]:
        return tuple(f.code for f in self.findings if f.severity is Severity.WARN)

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "ok": self.ok,
                "module": self.module,
                "error_codes": list(self.error_codes),
                "warning_codes": list(self.warning_codes),
                "findings": [f.to_dict() for f in self.findings],
                "summary": self.summary,
            }
        )

    def to_canonical_json(self) -> str:
        return json.dumps(
            self.to_dict(),
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        )


def _sanitize_json(value: Any) -> Any:
    if isinstance(value, str):
        try:
            value.encode("utf-8")
            return value
        except UnicodeEncodeError:
            return value.encode("utf-8", "backslashreplace").decode("utf-8")
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"Non-finite float in report: {value!r}")
        return round(value, 12)
    if isinstance(value, dict):
        return {_sanitize_json(str(k)): _sanitize_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_sanitize_json(v) for v in value]
    if isinstance(value, Enum):
        return _sanitize_json(value.value)
    return value


def normalize_chrom(chrom: str, *, style: str = "ucsc") -> str:
    """Normalize primary human contig names between UCSC ('chr1', 'chrM') and Ensembl ('1', 'MT')."""
    raw = chrom.strip()
    if not raw:
        raise ValueError("Chromosome name must be non-empty")
    if style == "strict":
        return raw

    lower = raw.lower()
    if lower in {"m", "mt", "chrm", "chrmt"}:
        return "chrM" if style == "ucsc" else "MT"

    core = raw[3:] if lower.startswith("chr") else raw
    core_upper = core.upper()
    if core_upper in {"X", "Y"} or (core.isdigit() and 1 <= int(core) <= 22):
        canonical_core = core_upper if core_upper in {"X", "Y"} else str(int(core))
        if style == "ucsc":
            return f"chr{canonical_core}"
        if style == "ensembl":
            return canonical_core
        raise ValueError(f"Unsupported contig style: {style!r}")

    # Non-canonical alt/decoy contigs (e.g. chr1_KI270706v1_random) are preserved verbatim.
    return raw
