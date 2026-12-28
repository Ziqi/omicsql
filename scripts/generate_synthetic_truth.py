#!/usr/bin/env python3
"""Generate a zero-PHI paired FASTQ + VCF + BED + mini-ref synthetic truth benchmark suite."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from omicsql.synthetic import generate_synthetic_truth_suite


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate zero-PHI synthetic NGS truth standard.")
    parser.add_argument("--out-dir", required=True, help="Output directory for synthetic truth suite")
    parser.add_argument("--seed", type=int, default=20261228, help="Deterministic PRNG seed")
    args = parser.parse_args()

    manifest = generate_synthetic_truth_suite(Path(args.out_dir), seed=args.seed)
    print(
        json.dumps(
            {
                "ok": True,
                "out_dir": str(Path(args.out_dir)),
                "seed": args.seed,
                "tumor_read_pairs": manifest["tumor_read_pairs"],
                "normal_wbc_read_pairs": manifest["normal_wbc_read_pairs"],
                "expected_benchmarks": manifest["expected_benchmarks"],
                "file_count": len(manifest["files_sha256"]),
            },
            indent=2,
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
