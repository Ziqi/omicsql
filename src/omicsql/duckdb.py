"""Optional streaming VCF / VCF.GZ reader for DuckDB via PyArrow RecordBatchReader.

Requires the `[duckdb]` extra: ``pip install "omicsql[duckdb]"``.
"""

from __future__ import annotations

import gzip
import re
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal, TextIO

from omicsql.models import AuditReport, Finding, Severity, normalize_chrom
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


def _sql_quote(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def _sql_norm_chrom(col_expr: str) -> str:
    """SQL expression matching omicsql.models.normalize_chrom(..., style='ucsc')."""
    return (
        "CASE "
        f"WHEN lower(trim({col_expr})) IN ('m','mt','chrm','chrmt') THEN 'chrM' "
        f"WHEN regexp_matches(lower(trim({col_expr})), '^(chr)?(x|y)$') "
        f"THEN 'chr' || upper(regexp_replace(lower(trim({col_expr})), '^chr', '')) "
        f"WHEN regexp_matches(lower(trim({col_expr})), '^(chr)?0*([1-9]|1[0-9]|2[0-2])$') "
        f"THEN 'chr' || CAST(CAST(regexp_replace(lower(trim({col_expr})), '^chr', '') AS INTEGER) AS VARCHAR) "
        f"ELSE trim({col_expr}) END"
    )


def _load_bed_intervals(
    bed_source: str | Path | Iterable[tuple[str, int, int] | tuple[str, int, int, str]],
) -> list[tuple[str, int, int, str]]:
    """Load 0-based half-open BED intervals with optional 4th-column locus name."""
    raw_rows: list[tuple[str, int, int, str]] = []
    if isinstance(bed_source, (str, Path)):
        p = Path(bed_source)
        with p.open("rb") as raw:
            is_gz = raw.read(2) == b"\x1f\x8b"
        opener = gzip.open if is_gz else open
        with opener(p, mode="rt", encoding="utf-8") as fh:
            for line_no, line in enumerate(fh, 1):
                stripped = line.strip()
                if (
                    not stripped
                    or stripped.startswith("#")
                    or stripped.startswith("track ")
                    or stripped.startswith("browser ")
                ):
                    continue
                cols = stripped.split("\t")
                if len(cols) < 3:
                    cols = stripped.split()
                if len(cols) < 3:
                    raise ValueError(f"Malformed BED line {line_no}: {stripped[:100]!r}")
                chrom = normalize_chrom(cols[0], style="ucsc")
                start = int(cols[1])
                end = int(cols[2])
                if start < 0 or end <= start:
                    raise ValueError(f"Invalid BED interval at line {line_no}: {chrom}:{start}-{end}")
                label = cols[3] if len(cols) >= 4 and cols[3] else f"{chrom}:{start}-{end}"
                raw_rows.append((chrom, start, end, label))
    else:
        for item in bed_source:
            chrom = normalize_chrom(item[0], style="ucsc")
            start = int(item[1])
            end = int(item[2])
            if start < 0 or end <= start:
                raise ValueError(f"Invalid BED interval: {chrom}:{start}-{end}")
            label = str(item[3]) if len(item) >= 4 and item[3] else f"{chrom}:{start}-{end}"
            raw_rows.append((chrom, start, end, label))
    return raw_rows


def _merge_bed_intervals(intervals: list[tuple[str, int, int, str]]) -> list[tuple[str, int, int]]:
    """Merge overlapping or adjacent BED intervals per chromosome for exact territory sizing."""
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end, _ in intervals:
        by_chrom.setdefault(chrom, []).append((start, end))

    merged: list[tuple[str, int, int]] = []
    for chrom in sorted(by_chrom):
        spans = sorted(by_chrom[chrom])
        cur_s, cur_e = spans[0]
        for s, e in spans[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                merged.append((chrom, cur_s, cur_e))
                cur_s, cur_e = s, e
        merged.append((chrom, cur_s, cur_e))
    return merged


def compute_tmb(
    vcf_path: str | Path,
    capture_bed: str | Path | Iterable[tuple[str, int, int] | tuple[str, int, int, str]],
    *,
    con: duckdb.DuckDBPyConnection | None = None,
    sample: str | None = None,
    normal_sample: str | None = None,
    min_depth: int = 100,
    min_alt_reads: int = 5,
    min_vaf: float = 0.05,
    max_fisher_strand: float = 60.0,
    max_sor: float = 3.0,
    min_alt_reads_per_strand: int = 1,
    require_pass: bool = True,
    max_normal_alt_reads: int = 2,
    max_normal_vaf: float = 0.02,
    include_consequences: tuple[str, ...] | None = None,
    exclude_info_flags: tuple[str, ...] = ("GERMLINE", "PON", "CHIP"),
    min_capture_mb: float = 0.1,
    high_tmb_threshold: float = 10.0,
) -> AuditReport:
    """Compute exome/panel capture Tumor Mutational Burden (mut/Mb) via DuckDB SQL."""
    duckdb, pa = _require_duckdb_and_pyarrow()
    findings: list[Finding] = []

    raw_intervals = _load_bed_intervals(capture_bed)
    if not raw_intervals:
        findings.append(
            Finding(
                code="TMB_EMPTY_CAPTURE_BED",
                severity=Severity.FAIL,
                message="Capture BED contains zero valid intervals.",
                field="capture_bed",
                observed=0,
            )
        )
        return AuditReport(ok=False, module="duckdb.tmb", findings=tuple(findings))

    merged_bed = _merge_bed_intervals(raw_intervals)
    capture_bp = sum(e - s for _, s, e in merged_bed)
    capture_mb = capture_bp / 1_000_000.0
    if capture_mb < min_capture_mb:
        findings.append(
            Finding(
                code="TMB_SMALL_CAPTURE_TERRITORY",
                severity=Severity.WARN,
                message=(
                    f"Merged capture territory ({capture_mb:.4f} Mb) is below recommended minimum "
                    f"({min_capture_mb:.4f} Mb); TMB variance may be elevated."
                ),
                field="capture_mb",
                expected=f">= {min_capture_mb}",
                observed=round(capture_mb, 6),
            )
        )

    header = _read_header_only(vcf_path)
    tumor_sample: str | None = None
    if header.samples:
        if sample is not None:
            if sample not in header.samples:
                raise ValueError(f"Sample {sample!r} not found in VCF header: {header.samples}")
            tumor_sample = sample
        else:
            tumor_sample = header.samples[0]
    elif sample is not None:
        raise ValueError(f"Requested sample {sample!r}, but VCF has no sample columns.")

    if normal_sample is not None:
        if normal_sample not in header.samples:
            raise ValueError(f"Normal sample {normal_sample!r} not found in VCF header: {header.samples}")
        if normal_sample == tumor_sample:
            raise ValueError("normal_sample must differ from tumor sample.")

    owned_conn = con is None
    conn = duckdb.connect() if owned_conn else con
    v_tbl = "__omicsql_tmb_vcf"
    b_tbl = "__omicsql_tmb_bed"

    try:
        register_vcf(conn, vcf_path, view_name=v_tbl, materialize=True)
        bed_table = pa.table(
            {
                "chrom_norm": [c for c, _, _ in merged_bed],
                "bed_start": [s for _, s, _ in merged_bed],
                "bed_end": [e for _, _, e in merged_bed],
            },
            schema=pa.schema(
                [("chrom_norm", pa.string()), ("bed_start", pa.int64()), ("bed_end", pa.int64())]
            ),
        )
        conn.register(b_tbl, bed_table)

        has_fmt_dp = tumor_sample is not None and "DP" in header.format_specs
        has_fmt_ad = tumor_sample is not None and "AD" in header.format_specs
        has_fmt_sb = tumor_sample is not None and "SB" in header.format_specs
        has_info_dp = "DP" in header.info_specs
        has_info_ad = "AD" in header.info_specs
        has_info_af = "AF" in header.info_specs
        has_info_fs = "FS" in header.info_specs
        has_info_sor = "SOR" in header.info_specs
        has_info_sb = "SB" in header.info_specs
        has_info_csq = "CSQ" in header.info_specs

        t_q = _sql_quote(tumor_sample) if tumor_sample is not None else ""
        n_q = _sql_quote(normal_sample) if normal_sample is not None else ""

        dp_expr = (
            f"v.samples[{t_q}].DP"
            if has_fmt_dp
            else ("v.info.DP" if has_info_dp else "CAST(NULL AS BIGINT)")
        )
        ref_r_expr = (
            f"v.samples[{t_q}].AD[1]"
            if has_fmt_ad
            else ("v.info.AD[1]" if has_info_ad else "CAST(NULL AS BIGINT)")
        )
        alt_r_expr = (
            f"v.samples[{t_q}].AD[2]"
            if has_fmt_ad
            else ("v.info.AD[2]" if has_info_ad else "CAST(NULL AS BIGINT)")
        )
        af_fallback = (
            "v.info.AF[1]"
            if (has_info_af and header.info_specs["AF"].number != "1")
            else ("v.info.AF" if has_info_af else "CAST(NULL AS DOUBLE)")
        )
        vaf_expr = (
            f"CASE WHEN ({ref_r_expr}) IS NOT NULL AND ({alt_r_expr}) IS NOT NULL "
            f"AND (({ref_r_expr}) + ({alt_r_expr})) > 0 "
            f"THEN CAST({alt_r_expr} AS DOUBLE) / CAST(({ref_r_expr}) + ({alt_r_expr}) AS DOUBLE) "
            f"ELSE CAST({af_fallback} AS DOUBLE) END"
        )
        fs_expr = "CAST(v.info.FS AS DOUBLE)" if has_info_fs else "CAST(NULL AS DOUBLE)"
        info_sor_expr = "CAST(v.info.SOR AS DOUBLE)" if has_info_sor else "CAST(NULL AS DOUBLE)"
        sb_expr = (
            f"v.samples[{t_q}].SB"
            if has_fmt_sb
            else ("v.info.SB" if has_info_sb else "CAST(NULL AS BIGINT[])")
        )
        sb_sor_expr = (
            f"CASE WHEN ({sb_expr}) IS NOT NULL AND len({sb_expr}) >= 4 THEN "
            f"ln(((({sb_expr})[1] + 1.0) * (({sb_expr})[4] + 1.0)) / "
            f"((({sb_expr})[2] + 1.0) * (({sb_expr})[3] + 1.0)) "
            f"+ ((({sb_expr})[2] + 1.0) * (({sb_expr})[3] + 1.0)) / "
            f"((({sb_expr})[1] + 1.0) * (({sb_expr})[4] + 1.0))) "
            f"+ ln(least(({sb_expr})[1] + 1.0, ({sb_expr})[2] + 1.0) / "
            f"greatest(({sb_expr})[1] + 1.0, ({sb_expr})[2] + 1.0)) "
            f"- ln(least(({sb_expr})[3] + 1.0, ({sb_expr})[4] + 1.0) / "
            f"greatest(({sb_expr})[3] + 1.0, ({sb_expr})[4] + 1.0)) "
            "ELSE NULL END"
        )
        eff_sor_expr = (
            f"CASE WHEN ({info_sor_expr}) IS NOT NULL AND ({sb_sor_expr}) IS NOT NULL "
            f"THEN greatest({info_sor_expr}, {sb_sor_expr}) "
            f"ELSE coalesce({sb_sor_expr}, {info_sor_expr}) END"
        )
        strand_ok_expr = (
            f"(({sb_expr}) IS NULL OR len({sb_expr}) < 4 "
            f"OR (({sb_expr})[3] >= {min_alt_reads_per_strand} AND ({sb_expr})[4] >= {min_alt_reads_per_strand}))"
        )

        excl_clauses: list[str] = []
        for flag_name in exclude_info_flags:
            spec = header.info_specs.get(flag_name)
            if spec is not None and (spec.type or "").lower() == "flag":
                excl_clauses.append(f"coalesce(v.info.{flag_name}, FALSE)")
        if "ORIGIN" in header.info_specs:
            excl_clauses.append("upper(coalesce(v.info.ORIGIN, '')) IN ('GERMLINE', 'CHIP', 'PON')")
        if normal_sample is not None and has_fmt_ad:
            n_ref = f"v.samples[{n_q}].AD[1]"
            n_alt = f"v.samples[{n_q}].AD[2]"
            n_vaf = (
                f"CASE WHEN ({n_ref}) IS NOT NULL AND ({n_alt}) IS NOT NULL AND (({n_ref}) + ({n_alt})) > 0 "
                f"THEN CAST({n_alt} AS DOUBLE) / CAST(({n_ref}) + ({n_alt}) AS DOUBLE) ELSE 0.0 END"
            )
            excl_clauses.append(
                f"(coalesce({n_alt}, 0) > {max_normal_alt_reads} OR ({n_vaf}) >= {max_normal_vaf})"
            )
        is_excluded_expr = " OR ".join(excl_clauses) if excl_clauses else "FALSE"

        if include_consequences and has_info_csq:
            csq_list = ", ".join(_sql_quote(c.lower()) for c in include_consequences)
            csq_ok_expr = f"lower(coalesce(v.info.CSQ, '')) IN ({csq_list})"
        else:
            csq_ok_expr = "TRUE"

        pass_expr = "coalesce(v.filter, '.') IN ('PASS', '.')" if require_pass else "TRUE"
        chrom_norm_sql = _sql_norm_chrom("v.chrom")

        sql = f"""
        WITH base AS (
            SELECT
                {chrom_norm_sql} AS chrom_norm,
                v.pos,
                v.ref,
                v.alt,
                ({pass_expr}) AS filter_ok,
                (v.alt IS NOT NULL AND left(v.alt, 1) <> '<' AND v.alt <> '*') AS concrete_ok,
                ({dp_expr}) AS dp,
                ({alt_r_expr}) AS alt_reads,
                ({vaf_expr}) AS vaf,
                ({fs_expr}) AS fs,
                ({eff_sor_expr}) AS sor,
                ({strand_ok_expr}) AS strand_ok,
                ({is_excluded_expr}) AS is_excluded,
                ({csq_ok_expr}) AS csq_ok
            FROM "{v_tbl}" v
        ),
        in_cap AS (
            SELECT DISTINCT b_row.chrom_norm, b_row.pos, b_row.ref, b_row.alt,
                   b_row.filter_ok, b_row.concrete_ok, b_row.dp, b_row.alt_reads,
                   b_row.vaf, b_row.fs, b_row.sor, b_row.strand_ok, b_row.is_excluded, b_row.csq_ok
            FROM base b_row
            INNER JOIN "{b_tbl}" cap
              ON b_row.chrom_norm = cap.chrom_norm
             AND b_row.pos > cap.bed_start
             AND b_row.pos <= cap.bed_end
        ),
        scored AS (
            SELECT *,
                   (
                       filter_ok
                       AND concrete_ok
                       AND (dp IS NULL OR dp >= {min_depth})
                       AND (alt_reads IS NULL OR alt_reads >= {min_alt_reads})
                       AND (vaf IS NULL OR vaf >= {min_vaf})
                       AND (fs IS NULL OR fs <= {max_fisher_strand})
                       AND (sor IS NULL OR sor <= {max_sor})
                       AND strand_ok
                   ) AS qc_ok
            FROM in_cap
        )
        SELECT
            (SELECT COUNT(*) FROM base) AS total_scanned,
            COUNT(*) AS in_capture,
            SUM(CASE WHEN NOT qc_ok THEN 1 ELSE 0 END) AS failed_qc,
            SUM(CASE WHEN qc_ok AND is_excluded THEN 1 ELSE 0 END) AS excluded_germline_or_chip,
            SUM(CASE WHEN qc_ok AND NOT is_excluded AND csq_ok THEN 1 ELSE 0 END) AS qualifying_mutations
        FROM scored
        """
        rows = conn.sql(sql).fetchall()
        row = rows[0]
        total_scanned = int(row[0] or 0)
        in_capture = int(row[1] or 0)
        failed_qc = int(row[2] or 0)
        excluded_germline_or_chip = int(row[3] or 0)
        qualifying = int(row[4] or 0)
    finally:
        if owned_conn:
            conn.close()
        else:
            conn.execute(f'DROP TABLE IF EXISTS "{v_tbl}"')
            conn.unregister(b_tbl)

    tmb = qualifying / capture_mb
    classification = "TMB-High" if tmb >= high_tmb_threshold else "TMB-Low"
    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="duckdb.tmb",
        findings=tuple(findings),
        summary={
            "source": Path(vcf_path).name,
            "sample": tumor_sample,
            "normal_sample": normal_sample,
            "capture_bp": capture_bp,
            "capture_mb": round(capture_mb, 6),
            "total_variants_scanned": total_scanned,
            "in_capture_variants": in_capture,
            "failed_qc_variants": failed_qc,
            "excluded_germline_or_chip_variants": excluded_germline_or_chip,
            "qualifying_mutations": qualifying,
            "tmb_mut_per_mb": round(tmb, 4),
            "high_tmb_threshold": high_tmb_threshold,
            "classification": classification,
        },
    )


def _compute_msi_from_arrow_table(
    conn: duckdb.DuckDBPyConnection,
    table_name: str,
    *,
    has_normal: bool,
    min_loci: int,
    min_locus_depth: int,
    entropy_unstable_threshold: float,
    jensen_shannon_threshold: float,
    msi_high_fraction: float,
    msi_low_fraction: float,
    source_name: str,
) -> AuditReport:
    if has_normal:
        sql = f"""
        WITH agg AS (
            SELECT
                locus_id,
                allele_length,
                SUM(read_count)::DOUBLE AS t_cnt,
                SUM(normal_read_count)::DOUBLE AS n_cnt
            FROM "{table_name}"
            GROUP BY locus_id, allele_length
        ),
        totals AS (
            SELECT
                locus_id,
                SUM(t_cnt) AS t_tot,
                SUM(n_cnt) AS n_tot
            FROM agg
            GROUP BY locus_id
        ),
        probs AS (
            SELECT
                a.locus_id,
                t.t_tot,
                t.n_tot,
                CASE WHEN t.t_tot > 0 THEN a.t_cnt / t.t_tot ELSE 0.0 END AS p_t,
                CASE WHEN t.n_tot > 0 THEN a.n_cnt / t.n_tot ELSE 0.0 END AS p_n
            FROM agg a
            INNER JOIN totals t ON a.locus_id = t.locus_id
        ),
        metrics AS (
            SELECT
                locus_id,
                CAST(MAX(t_tot) AS BIGINT) AS tumor_depth,
                CAST(MAX(n_tot) AS BIGINT) AS normal_depth,
                -SUM(CASE WHEN p_t > 0 THEN p_t * (ln(p_t) / ln(2.0)) ELSE 0.0 END) AS entropy_bits,
                0.5 * SUM(
                    CASE WHEN p_t > 0 THEN p_t * (ln(p_t / (0.5 * (p_t + p_n))) / ln(2.0)) ELSE 0.0 END
                    + CASE WHEN p_n > 0 THEN p_n * (ln(p_n / (0.5 * (p_t + p_n))) / ln(2.0)) ELSE 0.0 END
                ) AS jsd_bits
            FROM probs
            WHERE t_tot >= {min_locus_depth} AND n_tot >= {min_locus_depth}
            GROUP BY locus_id
        )
        SELECT locus_id, tumor_depth, normal_depth, entropy_bits, jsd_bits
        FROM metrics
        ORDER BY locus_id
        """
    else:
        sql = f"""
        WITH agg AS (
            SELECT
                locus_id,
                allele_length,
                SUM(read_count)::DOUBLE AS t_cnt
            FROM "{table_name}"
            GROUP BY locus_id, allele_length
        ),
        totals AS (
            SELECT locus_id, SUM(t_cnt) AS t_tot
            FROM agg
            GROUP BY locus_id
        ),
        probs AS (
            SELECT
                a.locus_id,
                t.t_tot,
                CASE WHEN t.t_tot > 0 THEN a.t_cnt / t.t_tot ELSE 0.0 END AS p_t
            FROM agg a
            INNER JOIN totals t ON a.locus_id = t.locus_id
        ),
        metrics AS (
            SELECT
                locus_id,
                CAST(MAX(t_tot) AS BIGINT) AS tumor_depth,
                CAST(NULL AS BIGINT) AS normal_depth,
                -SUM(CASE WHEN p_t > 0 THEN p_t * (ln(p_t) / ln(2.0)) ELSE 0.0 END) AS entropy_bits,
                CAST(NULL AS DOUBLE) AS jsd_bits
            FROM probs
            WHERE t_tot >= {min_locus_depth}
            GROUP BY locus_id
        )
        SELECT locus_id, tumor_depth, normal_depth, entropy_bits, jsd_bits
        FROM metrics
        ORDER BY locus_id
        """

    rows = conn.sql(sql).fetchall()
    per_locus: list[dict[str, Any]] = []
    unstable_count = 0
    entropy_vals: list[float] = []
    jsd_vals: list[float] = []

    for locus_id, t_depth, n_depth, entropy_bits, jsd_bits in rows:
        ent = max(0.0, float(entropy_bits))
        jsd = max(0.0, float(jsd_bits)) if jsd_bits is not None else None
        if jsd is not None:
            is_unstable = ent >= entropy_unstable_threshold and jsd >= jensen_shannon_threshold
            jsd_vals.append(jsd)
        else:
            is_unstable = ent >= entropy_unstable_threshold
        entropy_vals.append(ent)
        if is_unstable:
            unstable_count += 1
        per_locus.append(
            {
                "locus_id": str(locus_id),
                "tumor_depth": int(t_depth),
                "normal_depth": int(n_depth) if n_depth is not None else None,
                "shannon_entropy_bits": round(ent, 6),
                "jsd_bits": round(jsd, 6) if jsd is not None else None,
                "unstable": is_unstable,
            }
        )

    evaluable = len(per_locus)
    findings: list[Finding] = []
    if evaluable < min_loci:
        findings.append(
            Finding(
                code="MSI_INSUFFICIENT_EVALUABLE_LOCI",
                severity=Severity.FAIL,
                message=(
                    f"Only {evaluable} microsatellite loci met minimum depth ({min_locus_depth}); "
                    f"at least {min_loci} evaluable loci are required."
                ),
                field="evaluable_loci",
                expected=f">= {min_loci}",
                observed=evaluable,
            )
        )
        status = "INDETERMINATE"
        msi_score: float | None = None
    else:
        msi_score = unstable_count / evaluable
        if msi_score >= msi_high_fraction:
            status = "MSI-H"
        elif msi_score >= msi_low_fraction:
            status = "MSI-L"
        else:
            status = "MSS"

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="duckdb.msi",
        findings=tuple(findings),
        summary={
            "source": source_name,
            "paired_normal": has_normal,
            "evaluable_loci": evaluable,
            "unstable_loci": unstable_count,
            "msi_score": round(msi_score, 6) if msi_score is not None else None,
            "status": status,
            "mean_entropy_bits": round(sum(entropy_vals) / len(entropy_vals), 6) if entropy_vals else None,
            "mean_jsd_bits": round(sum(jsd_vals) / len(jsd_vals), 6) if jsd_vals else None,
            "entropy_unstable_threshold": entropy_unstable_threshold,
            "jensen_shannon_threshold": jensen_shannon_threshold if has_normal else None,
            "per_locus": per_locus,
        },
    )


def compute_msi_from_length_table(
    rows: Iterable[dict[str, Any]],
    *,
    con: duckdb.DuckDBPyConnection | None = None,
    min_loci: int = 5,
    min_locus_depth: int = 20,
    entropy_unstable_threshold: float = 1.5,
    jensen_shannon_threshold: float = 0.15,
    msi_high_fraction: float = 0.30,
    msi_low_fraction: float = 0.10,
    source_name: str = "<length_table>",
) -> AuditReport:
    """Compute microsatellite Shannon entropy (bits) and optional paired JSD in DuckDB."""
    duckdb, pa = _require_duckdb_and_pyarrow()
    materialized = list(rows)
    if not materialized:
        return AuditReport(
            ok=False,
            module="duckdb.msi",
            findings=(
                Finding(
                    code="MSI_INSUFFICIENT_EVALUABLE_LOCI",
                    severity=Severity.FAIL,
                    message="Microsatellite repeat-length table is empty.",
                    field="evaluable_loci",
                    expected=f">= {min_loci}",
                    observed=0,
                ),
            ),
            summary={"source": source_name, "evaluable_loci": 0, "status": "INDETERMINATE"},
        )

    has_normal = any(r.get("normal_read_count") is not None for r in materialized)
    cols: dict[str, list[Any]] = {
        "locus_id": [str(r["locus_id"]) for r in materialized],
        "allele_length": [int(r["allele_length"]) for r in materialized],
        "read_count": [int(r["read_count"]) for r in materialized],
    }
    fields: list[tuple[str, Any]] = [
        ("locus_id", pa.string()),
        ("allele_length", pa.int64()),
        ("read_count", pa.int64()),
    ]
    if has_normal:
        cols["normal_read_count"] = [int(r.get("normal_read_count") or 0) for r in materialized]
        fields.append(("normal_read_count", pa.int64()))

    tbl = pa.table(cols, schema=pa.schema(fields))
    owned_conn = con is None
    conn = duckdb.connect() if owned_conn else con
    tbl_name = "__omicsql_msi_lengths"
    try:
        conn.register(tbl_name, tbl)
        return _compute_msi_from_arrow_table(
            conn,
            tbl_name,
            has_normal=has_normal,
            min_loci=min_loci,
            min_locus_depth=min_locus_depth,
            entropy_unstable_threshold=entropy_unstable_threshold,
            jensen_shannon_threshold=jensen_shannon_threshold,
            msi_high_fraction=msi_high_fraction,
            msi_low_fraction=msi_low_fraction,
            source_name=source_name,
        )
    finally:
        if owned_conn:
            conn.close()
        else:
            conn.unregister(tbl_name)


def compute_msi_from_vcf(
    vcf_path: str | Path,
    *,
    loci_bed: str | Path | Iterable[tuple[str, int, int] | tuple[str, int, int, str]] | None = None,
    con: duckdb.DuckDBPyConnection | None = None,
    sample: str | None = None,
    normal_sample: str | None = None,
    min_loci: int = 5,
    min_locus_depth: int = 20,
    entropy_unstable_threshold: float = 1.5,
    jensen_shannon_threshold: float = 0.15,
    msi_high_fraction: float = 0.30,
    msi_low_fraction: float = 0.10,
) -> AuditReport:
    """Compute microsatellite Shannon-entropy MSI score directly from a VCF/VCF.GZ in DuckDB."""
    duckdb, pa = _require_duckdb_and_pyarrow()
    header = _read_header_only(vcf_path)
    tumor_sample: str | None = None
    if header.samples:
        if sample is not None:
            if sample not in header.samples:
                raise ValueError(f"Sample {sample!r} not found in VCF header: {header.samples}")
            tumor_sample = sample
        else:
            tumor_sample = header.samples[0]
    elif sample is not None:
        raise ValueError(f"Requested sample {sample!r}, but VCF has no sample columns.")

    if normal_sample is not None:
        if normal_sample not in header.samples:
            raise ValueError(f"Normal sample {normal_sample!r} not found in VCF header: {header.samples}")
        if normal_sample == tumor_sample:
            raise ValueError("normal_sample must differ from tumor sample.")

    owned_conn = con is None
    conn = duckdb.connect() if owned_conn else con
    v_tbl = "__omicsql_msi_vcf"
    b_tbl = "__omicsql_msi_bed"
    has_bed = loci_bed is not None

    try:
        register_vcf(conn, vcf_path, view_name=v_tbl, materialize=True)
        bed_join_sql = ""
        locus_id_sql = (
            "coalesce(v.info.MS_LOCUS, v.chrom || ':' || CAST(v.pos AS VARCHAR))"
            if "MS_LOCUS" in header.info_specs
            else "v.chrom || ':' || CAST(v.pos AS VARCHAR)"
        )
        if has_bed and loci_bed is not None:
            intervals = _load_bed_intervals(loci_bed)
            bed_tbl = pa.table(
                {
                    "chrom_norm": [c for c, _, _, _ in intervals],
                    "bed_start": [s for _, s, _, _ in intervals],
                    "bed_end": [e for _, _, e, _ in intervals],
                    "locus_id": [lbl for _, _, _, lbl in intervals],
                },
                schema=pa.schema(
                    [
                        ("chrom_norm", pa.string()),
                        ("bed_start", pa.int64()),
                        ("bed_end", pa.int64()),
                        ("locus_id", pa.string()),
                    ]
                ),
            )
            conn.register(b_tbl, bed_tbl)
            bed_join_sql = (
                f'INNER JOIN "{b_tbl}" b '
                f"ON {_sql_norm_chrom('v.chrom')} = b.chrom_norm "
                "AND v.pos > b.bed_start AND v.pos <= b.bed_end"
            )
            locus_id_sql = "b.locus_id"

        has_fmt_msl = tumor_sample is not None and "MSL" in header.format_specs
        has_info_msl = "MSL" in header.info_specs
        has_fmt_ad = tumor_sample is not None and "AD" in header.format_specs
        has_info_ad = "AD" in header.info_specs

        t_q = _sql_quote(tumor_sample) if tumor_sample is not None else ""
        n_q = _sql_quote(normal_sample) if normal_sample is not None else ""

        t_msl_expr = (
            f"v.samples[{t_q}].MSL"
            if has_fmt_msl
            else ("v.info.MSL" if has_info_msl else "CAST(NULL AS VARCHAR)")
        )
        n_msl_expr = (
            f"v.samples[{n_q}].MSL"
            if (normal_sample is not None and has_fmt_msl)
            else "CAST(NULL AS VARCHAR)"
        )
        t_ad_expr = (
            f"v.samples[{t_q}].AD"
            if has_fmt_ad
            else ("v.info.AD" if has_info_ad else "CAST(NULL AS BIGINT[])")
        )
        n_ad_expr = (
            f"v.samples[{n_q}].AD"
            if (normal_sample is not None and has_fmt_ad)
            else "CAST(NULL AS BIGINT[])"
        )

        rows = conn.sql(
            f"""
            SELECT {locus_id_sql} AS locus_id, v.ref, v.alt_alleles,
                   {t_msl_expr} AS t_msl, {n_msl_expr} AS n_msl,
                   {t_ad_expr} AS t_ad, {n_ad_expr} AS n_ad
            FROM "{v_tbl}" v
            {bed_join_sql}
            """
        ).fetchall()
    finally:
        if owned_conn:
            conn.close()
        else:
            conn.execute(f'DROP TABLE IF EXISTS "{v_tbl}"')
            if has_bed:
                conn.unregister(b_tbl)

    length_rows: list[dict[str, Any]] = []
    use_normal = normal_sample is not None

    def _parse_msl(raw: Any) -> dict[int, int]:
        counts: dict[int, int] = {}
        if not raw:
            return counts
        tokens = raw if isinstance(raw, list) else str(raw).split(",")
        for tok in tokens:
            part = str(tok).strip()
            if "=" in part:
                k_s, v_s = part.split("=", 1)
            elif ":" in part:
                k_s, v_s = part.split(":", 1)
            else:
                continue
            counts[int(k_s)] = counts.get(int(k_s), 0) + int(v_s)
        return counts

    for locus_id, ref, alt_alleles, t_msl, n_msl, t_ad, n_ad in rows:
        t_hist = _parse_msl(t_msl)
        n_hist = _parse_msl(n_msl) if use_normal else {}
        if t_hist:
            all_lens = sorted(set(t_hist) | set(n_hist))
            for alen in all_lens:
                entry: dict[str, Any] = {
                    "locus_id": str(locus_id),
                    "allele_length": alen,
                    "read_count": t_hist.get(alen, 0),
                }
                if use_normal:
                    entry["normal_read_count"] = n_hist.get(alen, 0)
                length_rows.append(entry)
            continue

        if t_ad is None:
            continue
        alleles = [ref] + list(alt_alleles or [])
        ref_len = len(ref)
        for idx, allele in enumerate(alleles):
            if idx >= len(t_ad) or t_ad[idx] is None:
                continue
            shift = len(allele) - ref_len
            entry = {
                "locus_id": str(locus_id),
                "allele_length": shift,
                "read_count": int(t_ad[idx]),
            }
            if use_normal:
                n_cnt = (
                    int(n_ad[idx])
                    if (n_ad is not None and idx < len(n_ad) and n_ad[idx] is not None)
                    else 0
                )
                entry["normal_read_count"] = n_cnt
            length_rows.append(entry)

    return compute_msi_from_length_table(
        length_rows,
        con=con,
        min_loci=min_loci,
        min_locus_depth=min_locus_depth,
        entropy_unstable_threshold=entropy_unstable_threshold,
        jensen_shannon_threshold=jensen_shannon_threshold,
        msi_high_fraction=msi_high_fraction,
        msi_low_fraction=msi_low_fraction,
        source_name=Path(vcf_path).name,
    )


def compute_msi(
    source: str | Path | Iterable[dict[str, Any]],
    *,
    loci_bed: str | Path | Iterable[tuple[str, int, int] | tuple[str, int, int, str]] | None = None,
    con: duckdb.DuckDBPyConnection | None = None,
    sample: str | None = None,
    normal_sample: str | None = None,
    min_loci: int = 5,
    min_locus_depth: int = 20,
    entropy_unstable_threshold: float = 1.5,
    jensen_shannon_threshold: float = 0.15,
    msi_high_fraction: float = 0.30,
    msi_low_fraction: float = 0.10,
) -> AuditReport:
    """Compute microsatellite instability (MSI) via Shannon entropy in DuckDB."""
    if isinstance(source, (str, Path)):
        return compute_msi_from_vcf(
            source,
            loci_bed=loci_bed,
            con=con,
            sample=sample,
            normal_sample=normal_sample,
            min_loci=min_loci,
            min_locus_depth=min_locus_depth,
            entropy_unstable_threshold=entropy_unstable_threshold,
            jensen_shannon_threshold=jensen_shannon_threshold,
            msi_high_fraction=msi_high_fraction,
            msi_low_fraction=msi_low_fraction,
        )
    return compute_msi_from_length_table(
        source,
        con=con,
        min_loci=min_loci,
        min_locus_depth=min_locus_depth,
        entropy_unstable_threshold=entropy_unstable_threshold,
        jensen_shannon_threshold=jensen_shannon_threshold,
        msi_high_fraction=msi_high_fraction,
        msi_low_fraction=msi_low_fraction,
    )


__all__ = [
    "STANDARD_VECTOR_SIZE",
    "build_arrow_schema",
    "compute_msi",
    "compute_msi_from_length_table",
    "compute_msi_from_vcf",
    "compute_tmb",
    "iter_vcf_record_batches",
    "read_vcf",
    "read_vcf_header",
    "register_vcf",
]
