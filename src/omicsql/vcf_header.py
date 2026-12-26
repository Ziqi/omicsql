"""VCF 4.2 / 4.3 / 4.5 meta-header parser and INFO percent-escape decoder."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

# VCF v4.3 section 1.2 single-pass percent-encoding escape table for INFO string values
_VCF_PERCENT_ESCAPES: dict[str, str] = {
    "3A": ":",
    "3B": ";",
    "3D": "=",
    "25": "%",
    "2C": ",",
    "0D": "\r",
    "0A": "\n",
    "09": "\t",
}
_VCF_PERCENT_RE = re.compile(r"%(3[AaBbDd]|25|2[Cc]|0[9AaDd])")


def decode_vcf_info_string(raw: str) -> str:
    """Single-pass VCF v4.3 section 1.2 percent-escape decoder (prevents double-unescaping %253B)."""
    if "%" not in raw:
        return raw
    return _VCF_PERCENT_RE.sub(lambda m: _VCF_PERCENT_ESCAPES[m.group(1).upper()], raw)


@dataclass(frozen=True, slots=True)
class VcfFieldSpec:
    """Structured definition from ##INFO=<...> or ##FORMAT=<...>."""

    category: str  # "INFO" | "FORMAT" | "FILTER" | "contig"
    id: str
    number: str | None = None
    type: str | None = None
    description: str | None = None
    extras: dict[str, str] = field(default_factory=dict)
    raw: str = ""


@dataclass(frozen=True, slots=True)
class VcfHeader:
    """Parsed VCF file header metadata and sample columns."""

    fileformat: str | None
    info_specs: dict[str, VcfFieldSpec]
    format_specs: dict[str, VcfFieldSpec]
    filter_specs: dict[str, VcfFieldSpec]
    contig_specs: dict[str, VcfFieldSpec]
    other_meta: tuple[tuple[str, str], ...]
    samples: tuple[str, ...]
    meta_rows: tuple[dict[str, str | None], ...]


def parse_structured_kv(inner: str) -> dict[str, str]:
    """Parse VCF header angle-bracket key=value pairs respecting quoted commas and backslash escapes."""
    result: dict[str, str] = {}
    n = len(inner)
    i = 0

    while i < n:
        while i < n and inner[i] in " ,\t":
            i += 1
        if i >= n:
            break

        key_start = i
        while i < n and inner[i] != "=":
            i += 1
        if i >= n:
            break
        key = inner[key_start:i].strip()
        i += 1

        if i < n and inner[i] == '"':
            i += 1
            chars: list[str] = []
            while i < n:
                ch = inner[i]
                if ch == "\\" and i + 1 < n:
                    chars.append(inner[i + 1])
                    i += 2
                elif ch == '"':
                    i += 1
                    break
                else:
                    chars.append(ch)
                    i += 1
            val = "".join(chars)
            while i < n and inner[i] != ",":
                i += 1
            if i < n and inner[i] == ",":
                i += 1
        else:
            val_start = i
            while i < n and inner[i] != ",":
                i += 1
            val = inner[val_start:i].strip()
            if i < n and inner[i] == ",":
                i += 1

        if key:
            result[key] = val

    return result


def parse_vcf_header_lines(lines: list[str]) -> VcfHeader:
    """Parse collected ## meta-information lines and the #CHROM column header line."""
    fileformat: str | None = None
    info_specs: dict[str, VcfFieldSpec] = {}
    format_specs: dict[str, VcfFieldSpec] = {}
    filter_specs: dict[str, VcfFieldSpec] = {}
    contig_specs: dict[str, VcfFieldSpec] = {}
    other_meta: list[tuple[str, str]] = []
    meta_rows: list[dict[str, str | None]] = []
    samples: tuple[str, ...] = ()

    for raw_line in lines:
        line = raw_line.rstrip("\r\n")
        if line.startswith("##"):
            body = line[2:]
            if "=" not in body:
                other_meta.append((body, ""))
                meta_rows.append(
                    {
                        "category": body,
                        "id": None,
                        "number": None,
                        "type": None,
                        "description": None,
                        "raw": line,
                    }
                )
                continue
            key, val = body.split("=", 1)
            if key == "fileformat":
                fileformat = val.strip()
                meta_rows.append(
                    {
                        "category": "fileformat",
                        "id": fileformat,
                        "number": None,
                        "type": None,
                        "description": None,
                        "raw": line,
                    }
                )
            elif key in {"INFO", "FORMAT", "FILTER", "contig"} and val.startswith("<") and val.endswith(">"):
                kv = parse_structured_kv(val[1:-1])
                spec_id = kv.get("ID", "")
                extras = {k: v for k, v in kv.items() if k not in {"ID", "Number", "Type", "Description"}}
                spec = VcfFieldSpec(
                    category=key,
                    id=spec_id,
                    number=kv.get("Number"),
                    type=kv.get("Type"),
                    description=kv.get("Description"),
                    extras=extras,
                    raw=line,
                )
                if key == "INFO" and spec_id:
                    info_specs[spec_id] = spec
                elif key == "FORMAT" and spec_id:
                    format_specs[spec_id] = spec
                elif key == "FILTER" and spec_id:
                    filter_specs[spec_id] = spec
                elif key == "contig" and spec_id:
                    contig_specs[spec_id] = spec
                meta_rows.append(
                    {
                        "category": key,
                        "id": spec.id or None,
                        "number": spec.number,
                        "type": spec.type,
                        "description": spec.description,
                        "raw": line,
                    }
                )
            else:
                other_meta.append((key, val))
                meta_rows.append(
                    {
                        "category": key,
                        "id": None,
                        "number": None,
                        "type": None,
                        "description": val,
                        "raw": line,
                    }
                )
        elif line.startswith("#CHROM"):
            cols = line[1:].split("\t")
            if len(cols) < 8:
                raise ValueError(f"VCF header must contain at least 8 standard columns, got {len(cols)}: {cols}")
            if len(cols) > 9:
                samples = tuple(cols[9:])

    if fileformat is None:
        raise ValueError("Missing mandatory '##fileformat=VCFv...' meta-information line.")

    return VcfHeader(
        fileformat=fileformat,
        info_specs=info_specs,
        format_specs=format_specs,
        filter_specs=filter_specs,
        contig_specs=contig_specs,
        other_meta=tuple(other_meta),
        samples=samples,
        meta_rows=tuple(meta_rows),
    )
