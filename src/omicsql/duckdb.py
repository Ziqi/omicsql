"""Optional streaming VCF / VCF.GZ reader for DuckDB via PyArrow RecordBatchReader.

Requires the `[duckdb]` extra: ``pip install "omicsql[duckdb]"``.
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterator
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, TextIO

from omicsql.vcf_header import (
    VcfFieldSpec,
    VcfHeader,
    decode_vcf_info_string,
    parse_vcf_header_lines,
)

if TYPE_CHECKING:
    import duckdb
    import pyarrow as pa

STANDARD_VECTOR_SIZE = 2048

# Allowlist for view_name prevents SQL identifier injection in register_vcf().
_VALID_VIEW_NAME_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]{0,127}")
_RESERVED_TMP_VIEW = "__omicsql_stream_tmp"


def _require_pyarrow() -> Any:
    try:
        import pyarrow as pa
    except ImportError as exc:
        raise ImportError(
            "PyArrow is required for omicsql Arrow/DuckDB streaming. "
            'Install optional dependencies with: pip install "omicsql[duckdb]"'
        ) from exc
    return pa


def _require_duckdb_and_pyarrow() -> tuple[Any, Any]:
    try:
        import duckdb
        import pyarrow as pa
    except ImportError as exc:
        raise ImportError(
            "DuckDB and PyArrow are required for the omicsql VCF SQL scanner. "
            'Install optional dependencies with: pip install "omicsql[duckdb]"'
        ) from exc
    return duckdb, pa


def _validate_view_name(view_name: str) -> str:
    if not isinstance(view_name, str) or not _VALID_VIEW_NAME_RE.fullmatch(view_name):
        raise ValueError(
            f"Invalid SQL identifier for view_name: {view_name!r}. "
            "Must match ^[A-Za-z_][A-Za-z0-9_]{0,127}$."
        )
    if view_name == _RESERVED_TMP_VIEW:
        raise ValueError(f"view_name {view_name!r} is reserved for internal streaming.")
    return view_name


def _open_vcf_text(path: str | Path) -> TextIO:
    p = Path(path)
    with p.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(p, mode="rt", encoding="utf-8")
    return p.open(mode="r", encoding="utf-8")


def _arrow_type_for_spec(pa_mod: Any, spec: VcfFieldSpec) -> tuple[Any, bool]:
    """Map VCF ##INFO / ##FORMAT (Type, Number) to exact Arrow type and is_list flag."""
    vtype = (spec.type or "String").lower()
    number = (spec.number or "1").strip()

    if vtype == "flag":
        return pa_mod.bool_(), False

    if vtype == "integer":
        scalar = pa_mod.int64()
    elif vtype == "float":
        scalar = pa_mod.float64()
    else:
        scalar = pa_mod.string()

    if number == "1":
        return scalar, False
    return pa_mod.list_(scalar), True


def _cast_scalar(raw: str, vtype: str, *, decode_info_escapes: bool = False) -> Any:
    if raw == "." or raw == "":
        return None
    if vtype == "integer":
        return int(raw)
    if vtype == "float":
        return float(raw)
    return decode_vcf_info_string(raw) if decode_info_escapes else raw


def _parse_typed_value(
    raw: str | None,
    spec: VcfFieldSpec,
    is_list: bool,
    *,
    decode_info_escapes: bool = False,
) -> Any:
    vtype = (spec.type or "String").lower()
    if vtype == "flag":
        return raw is not None
    if raw is None or raw == ".":
        return None
    if is_list:
        return [
            _cast_scalar(item, vtype, decode_info_escapes=decode_info_escapes)
            for item in raw.split(",")
        ]
    return _cast_scalar(raw, vtype, decode_info_escapes=decode_info_escapes)


def _read_header_only(path: str | Path) -> VcfHeader:
    header_lines: list[str] = []
    with _open_vcf_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                header_lines.append(line)
                if line.startswith("#CHROM"):
                    break
            else:
                break
    return parse_vcf_header_lines(header_lines)


def build_arrow_schema(
    header: VcfHeader,
    *,
    info_mode: Literal["typed_struct", "map"] = "typed_struct",
    format_mode: Literal["typed_struct", "map"] = "typed_struct",
) -> tuple[pa.Schema, dict[str, tuple[VcfFieldSpec, bool]], dict[str, tuple[VcfFieldSpec, bool]]]:
    """Derive an Arrow schema from parsed VCF header definitions."""
    pa = _require_pyarrow()
    info_plan: dict[str, tuple[VcfFieldSpec, bool]] = {}
    format_plan: dict[str, tuple[VcfFieldSpec, bool]] = {}

    if info_mode == "typed_struct" and header.info_specs:
        info_fields: list[tuple[str, Any]] = []
        for fid, spec in header.info_specs.items():
            atype, is_list = _arrow_type_for_spec(pa, spec)
            info_fields.append((fid, atype))
            info_plan[fid] = (spec, is_list)
        info_type: Any = pa.struct(info_fields)
    else:
        info_type = pa.map_(pa.string(), pa.string())

    if format_mode == "typed_struct" and header.format_specs and header.samples:
        fmt_fields: list[tuple[str, Any]] = []
        for fid, spec in header.format_specs.items():
            atype, is_list = _arrow_type_for_spec(pa, spec)
            fmt_fields.append((fid, atype))
            format_plan[fid] = (spec, is_list)
        sample_val_type: Any = pa.struct(fmt_fields)
    else:
        sample_val_type = pa.map_(pa.string(), pa.string())

    schema = pa.schema(
        [
            ("chrom", pa.string()),
            ("pos", pa.int64()),
            ("id", pa.string()),
            ("ref", pa.string()),
            ("alt", pa.string()),
            ("alt_alleles", pa.list_(pa.string())),
            ("qual", pa.float64()),
            ("filter", pa.string()),
            ("filters", pa.list_(pa.string())),
            ("info", info_type),
            ("info_extra", pa.map_(pa.string(), pa.string())),
            ("format_keys", pa.list_(pa.string())),
            ("samples", pa.map_(pa.string(), sample_val_type)),
        ]
    )
    return schema, info_plan, format_plan


def iter_vcf_record_batches(
    path: str | Path,
    *,
    batch_size: int = STANDARD_VECTOR_SIZE,
    info_mode: Literal["typed_struct", "map"] = "typed_struct",
    format_mode: Literal["typed_struct", "map"] = "typed_struct",
) -> tuple[pa.Schema, Iterator[pa.RecordBatch]]:
    """Stream a plain .vcf or gzip/BGZF .vcf.gz file as fixed-size Arrow RecordBatches."""
    pa = _require_pyarrow()
    header = _read_header_only(path)
    schema, info_plan, format_plan = build_arrow_schema(
        header, info_mode=info_mode, format_mode=format_mode
    )
    use_typed_info = info_mode == "typed_struct" and bool(info_plan)
    use_typed_format = format_mode == "typed_struct" and bool(format_plan) and bool(header.samples)
    sample_names = header.samples

    def _batch_generator() -> Iterator[Any]:
        chroms: list[str] = []
        positions: list[int] = []
        ids: list[str | None] = []
        refs: list[str] = []
        alts: list[str | None] = []
        alt_alleles_col: list[list[str] | None] = []
        quals: list[float | None] = []
        filters_raw: list[str | None] = []
        filters_list: list[list[str] | None] = []
        infos: list[Any] = []
        info_extras: list[list[tuple[str, str]]] = []
        format_keys_col: list[list[str] | None] = []
        samples_col: list[list[tuple[str, Any]] | None] = []

        def _flush() -> Any:
            batch = pa.RecordBatch.from_pydict(
                {
                    "chrom": chroms,
                    "pos": positions,
                    "id": ids,
                    "ref": refs,
                    "alt": alts,
                    "alt_alleles": alt_alleles_col,
                    "qual": quals,
                    "filter": filters_raw,
                    "filters": filters_list,
                    "info": infos,
                    "info_extra": info_extras,
                    "format_keys": format_keys_col,
                    "samples": samples_col,
                },
                schema=schema,
            )
            chroms.clear()
            positions.clear()
            ids.clear()
            refs.clear()
            alts.clear()
            alt_alleles_col.clear()
            quals.clear()
            filters_raw.clear()
            filters_list.clear()
            infos.clear()
            info_extras.clear()
            format_keys_col.clear()
            samples_col.clear()
            return batch

        with _open_vcf_text(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                stripped = line.rstrip("\r\n")
                if not stripped:
                    continue
                cols = stripped.split("\t")
                if len(cols) < 8:
                    raise ValueError(f"Malformed VCF data row (< 8 columns): {stripped[:120]!r}")

                chrom = cols[0]
                pos = int(cols[1])
                vid = None if cols[2] == "." else cols[2]
                ref = cols[3]
                alt_raw = None if cols[4] == "." else cols[4]
                alt_list = None if alt_raw is None else alt_raw.split(",")
                qual = None if cols[5] == "." else float(cols[5])
                flt_raw = None if cols[6] == "." else cols[6]
                flt_list = None if flt_raw is None else flt_raw.split(";")
                info_str = cols[7]

                # Sentinel None distinguishes bare Flag keys from explicit empty values (K=).
                raw_info_kv: dict[str, str | None] = {}
                if info_str and info_str != ".":
                    for token in info_str.split(";"):
                        if not token:
                            continue
                        if "=" in token:
                            k, v = token.split("=", 1)
                            raw_info_kv[k] = v
                        else:
                            raw_info_kv[token] = None

                extra_pairs: list[tuple[str, str]] = []
                if use_typed_info:
                    typed_info: dict[str, Any] = {}
                    for fid, (spec, is_list) in info_plan.items():
                        has_key = fid in raw_info_kv
                        raw_v = "" if (has_key and raw_info_kv[fid] is None) else raw_info_kv.get(fid)
                        typed_info[fid] = _parse_typed_value(
                            raw_v, spec, is_list, decode_info_escapes=True
                        )
                    for k, v in raw_info_kv.items():
                        if k not in info_plan:
                            val_decoded = "true" if v is None else decode_vcf_info_string(v)
                            extra_pairs.append((k, val_decoded))
                    infos.append(typed_info)
                else:
                    infos.append(
                        [
                            (k, "true" if v is None else decode_vcf_info_string(v))
                            for k, v in raw_info_kv.items()
                        ]
                    )
                info_extras.append(extra_pairs)

                if len(cols) >= 10 and sample_names:
                    fmt_keys = cols[8].split(":")
                    format_keys_col.append(fmt_keys)
                    sample_entries: list[tuple[str, Any]] = []
                    for s_idx, s_name in enumerate(sample_names):
                        col_idx = 9 + s_idx
                        s_raw = cols[col_idx] if col_idx < len(cols) else "."
                        if s_raw == ".":
                            raw_sample_kv: dict[str, str] = {}
                        else:
                            vals = s_raw.split(":")
                            raw_sample_kv = {
                                fmt_keys[i]: vals[i] for i in range(min(len(fmt_keys), len(vals)))
                            }
                        if use_typed_format:
                            typed_sample = {
                                fid: _parse_typed_value(raw_sample_kv.get(fid), spec, is_list)
                                for fid, (spec, is_list) in format_plan.items()
                            }
                            sample_entries.append((s_name, typed_sample))
                        else:
                            sample_entries.append((s_name, list(raw_sample_kv.items())))
                    samples_col.append(sample_entries)
                else:
                    format_keys_col.append(None)
                    samples_col.append(None)

                chroms.append(chrom)
                positions.append(pos)
                ids.append(vid)
                refs.append(ref)
                alts.append(alt_raw)
                alt_alleles_col.append(alt_list)
                quals.append(qual)
                filters_raw.append(flt_raw)
                filters_list.append(flt_list)

                if len(chroms) >= batch_size:
                    yield _flush()

        if chroms:
            yield _flush()

    return schema, _batch_generator()


def read_vcf_header(
    path: str | Path,
    *,
    con: duckdb.DuckDBPyConnection | None = None,
) -> duckdb.DuckDBPyRelation:
    """Expose VCF meta-information header rows as a DuckDB relation."""
    duckdb, pa = _require_duckdb_and_pyarrow()
    header = _read_header_only(path)
    meta_schema = pa.schema(
        [
            ("category", pa.string()),
            ("id", pa.string()),
            ("number", pa.string()),
            ("type", pa.string()),
            ("description", pa.string()),
            ("raw", pa.string()),
        ]
    )
    table = pa.Table.from_pylist(list(header.meta_rows), schema=meta_schema)
    conn = con or duckdb.default_connection()
    return conn.from_arrow(table)


def read_vcf(
    path: str | Path,
    *,
    con: duckdb.DuckDBPyConnection | None = None,
    batch_size: int = STANDARD_VECTOR_SIZE,
    info_mode: Literal["typed_struct", "map"] = "typed_struct",
    format_mode: Literal["typed_struct", "map"] = "typed_struct",
) -> duckdb.DuckDBPyRelation:
    """Stream a VCF or VCF.GZ file directly into a DuckDB relation via Arrow RecordBatchReader."""
    duckdb, pa = _require_duckdb_and_pyarrow()
    schema, batches = iter_vcf_record_batches(
        path,
        batch_size=batch_size,
        info_mode=info_mode,
        format_mode=format_mode,
    )
    reader = pa.RecordBatchReader.from_batches(schema, batches)
    conn = con or duckdb.default_connection()
    return conn.from_arrow(reader)


def register_vcf(
    con: duckdb.DuckDBPyConnection,
    path: str | Path,
    *,
    view_name: str = "vcf",
    batch_size: int = STANDARD_VECTOR_SIZE,
    info_mode: Literal["typed_struct", "map"] = "typed_struct",
    format_mode: Literal["typed_struct", "map"] = "typed_struct",
    materialize: bool = True,
) -> duckdb.DuckDBPyRelation:
    """Register a VCF / VCF.GZ file into a DuckDB connection under `view_name` for repeated SQL queries.

    When `materialize=True` (default), loads streamed batches into a temporary in-memory DuckDB table
    so the view can be queried multiple times (Arrow RecordBatchReaders are single-pass streams).
    """
    safe_view = _validate_view_name(view_name)
    rel = read_vcf(
        path,
        con=con,
        batch_size=batch_size,
        info_mode=info_mode,
        format_mode=format_mode,
    )
    if materialize:
        con.register(_RESERVED_TMP_VIEW, rel)
        try:
            con.execute(
                f'CREATE OR REPLACE TEMP TABLE "{safe_view}" AS SELECT * FROM "{_RESERVED_TMP_VIEW}"'
            )
        finally:
            con.unregister(_RESERVED_TMP_VIEW)
        return con.table(safe_view)
    con.register(safe_view, rel)
    return rel


__all__ = [
    "STANDARD_VECTOR_SIZE",
    "build_arrow_schema",
    "iter_vcf_record_batches",
    "read_vcf",
    "read_vcf_header",
    "register_vcf",
]
