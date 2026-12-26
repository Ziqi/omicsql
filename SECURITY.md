# Security Policy

## Supported Versions

| Version | Supported |
| ------- | --------- |
| `0.2.x` | Yes       |
| `< 0.2` | No        |

## Security Properties

- Core package has no third-party runtime dependencies (`dependencies = []`).
- No network access, telemetry, or external API calls.
- Malformed intervals, HGVS syntax, build mismatches, VCF headers/rows, and FASTQ framing errors return failing reports instead of passing silently.
- `omicsql.duckdb.register_vcf()` enforces an identifier allowlist (`^[A-Za-z_][A-Za-z0-9_]{0,127}$`) on `view_name`.
- FASTQ duplicate read-ID tracking is capped by `FastqQcPolicy.max_tracked_read_ids` (default `5,000,000`), and Arrow VCF streaming keeps batch memory bounded by `batch_size`.

## Reporting a Vulnerability

Report suspected vulnerabilities privately via GitHub Security Advisories:

- https://github.com/Ziqi/omicsql/security/advisories/new

Include a minimal synthetic reproduction (do not attach real patient data), the `omicsql` version, and expected vs. observed output.

- Initial acknowledgement: within 72 hours
- Triage: within 7 calendar days
- Disclosure: patch release with regression test prior to public advisory
