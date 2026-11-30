#!/usr/bin/env python3
"""
Aggregate Snakemake benchmark files for the KaryoScope assembly pipeline.

Collects runtime, memory, and I/O metrics for the two main assembly rules:
  - get_featureIDs_assembly
  - smooth_features_assembly

Produces:
  1. A long-format combined TSV of every benchmark file found.
  2. A wide-format per-(sample, hap, rule) summary TSV.
  3. Printed summary stats suitable for copying into manuscript prose.

Usage:
  python aggregate_assembly_benchmarks.py \
      --results-dir /tgen_labs/barthel/projects/KaryoScope/results \
      --database KS_human_CHM13_v2 \
      --output results/assembly_benchmarks.combined.tsv \
      --summary results/assembly_benchmarks.summary.tsv

Snakemake benchmark columns (standard):
  s          wall-clock seconds
  h:m:s      formatted wall-clock
  max_rss    max Resident Set Size (MiB)
  max_vms    max Virtual Memory Size (MiB)
  max_uss    max Unique Set Size (MiB)
  max_pss    max Proportional Set Size (MiB)
  io_in      bytes read (MiB)
  io_out     bytes written (MiB)
  mean_load  mean CPU load over wall-clock
  cpu_time   total CPU-seconds across threads
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd


# ---------------------------------------------------------------------------
# Configuration: samples and haplotypes to include.
# Add more samples here as the manuscript grows (or pass --samples on CLI).
# ---------------------------------------------------------------------------
DEFAULT_SAMPLES: dict[str, list[str]] = {
    "CHM13": ["hap1"],
    "HG002": ["hap1", "hap2"],
}

# Six featuresets (haplotype removed in KS_human_CHM13_v2)
FEATURESETS: list[str] = [
    "chromosome",
    "region",
    "subtelomeric",
    "acrocentric",
    "repeat",
    "gene",
]

# Benchmark columns we care about (numeric)
NUMERIC_COLS: list[str] = [
    "s",
    "max_rss",
    "max_vms",
    "max_uss",
    "max_pss",
    "io_in",
    "io_out",
    "mean_load",
    "cpu_time",
]


def parse_benchmark(filepath: Path) -> dict | None:
    """Read a Snakemake benchmark TSV and return numeric columns as a dict.

    If the file has multiple rows (from ``benchmark: repeat(..., N)``),
    the mean across repeats is returned.
    """
    try:
        df = pd.read_csv(filepath, sep="\t")
    except Exception as exc:
        print(f"[warn] could not read {filepath}: {exc}", file=sys.stderr)
        return None

    if df.empty:
        print(f"[warn] empty benchmark file: {filepath}", file=sys.stderr)
        return None

    usable = [c for c in NUMERIC_COLS if c in df.columns]
    if len(df) > 1:
        return df[usable].mean().to_dict()
    return df.iloc[0][usable].to_dict()


def collect_benchmarks(
    results_dir: Path,
    database: str,
    samples: dict[str, list[str]],
    featuresets: list[str],
) -> pd.DataFrame:
    """Walk expected benchmark paths and build a long-format DataFrame."""
    records: list[dict] = []
    misses: list[Path] = []

    for sample, haps in samples.items():
        for hap in haps:
            # --- get_featureIDs_assembly (one benchmark per sample/hap) ---
            feat_bench = (
                results_dir
                / sample / "assembly" / hap / "features" / database
                / f"{sample}.{hap}.{database}.benchmark.tsv"
            )
            if feat_bench.exists():
                data = parse_benchmark(feat_bench)
                if data is not None:
                    records.append({
                        **data,
                        "sample": sample,
                        "hap": hap,
                        "database": database,
                        "rule": "get_featureIDs_assembly",
                        "featureset": pd.NA,
                        "file": str(feat_bench),
                    })
            else:
                misses.append(feat_bench)

            # --- smooth_features_assembly (one benchmark per featureset) ---
            for fs in featuresets:
                smooth_bench = (
                    results_dir
                    / sample / "assembly" / hap / "KaryoScope" / database
                    / f"{sample}.{hap}.{database}.{fs}.smooth_features_assembly.benchmark.tsv"
                )
                if smooth_bench.exists():
                    data = parse_benchmark(smooth_bench)
                    if data is not None:
                        records.append({
                            **data,
                            "sample": sample,
                            "hap": hap,
                            "database": database,
                            "rule": "smooth_features_assembly",
                            "featureset": fs,
                            "file": str(smooth_bench),
                        })
                else:
                    misses.append(smooth_bench)

    if misses:
        print(f"[info] {len(misses)} expected benchmark file(s) not found:",
              file=sys.stderr)
        for p in misses:
            print(f"  [miss] {p}", file=sys.stderr)

    if not records:
        print(
            "[error] no benchmark files were found. "
            "Check --results-dir and --database.",
            file=sys.stderr,
        )
        sys.exit(1)

    df = pd.DataFrame.from_records(records)

    # Derived, human-readable units
    df["runtime_min"] = df["s"] / 60.0
    df["runtime_hr"] = df["s"] / 3600.0
    df["max_rss_gb"] = df["max_rss"] / 1024.0  # MiB -> GiB
    df["max_pss_gb"] = df["max_pss"] / 1024.0

    # Put identifier columns first for readability
    id_cols = ["sample", "hap", "database", "rule", "featureset"]
    other_cols = [c for c in df.columns if c not in id_cols + ["file"]]
    df = df[id_cols + other_cols + ["file"]]

    return df


def make_summary(df: pd.DataFrame) -> pd.DataFrame:
    """Per-(sample, hap, rule) summary.

    For ``smooth_features_assembly`` the pipeline launches one job per
    featureset. On a cluster these run in parallel, so we report both the
    per-job peak (max wall time, peak RSS) and the sum across featuresets
    (approximates serial wall-clock through the DAG).
    """
    rows: list[dict] = []
    for (sample, hap, rule), grp in df.groupby(
        ["sample", "hap", "rule"], dropna=False
    ):
        rows.append({
            "sample": sample,
            "hap": hap,
            "rule": rule,
            "n_jobs": len(grp),
            "runtime_min_max": grp["runtime_min"].max(),
            "runtime_min_mean": grp["runtime_min"].mean(),
            "runtime_min_sum": grp["runtime_min"].sum(),
            "max_rss_gb_peak": grp["max_rss_gb"].max(),
            "max_rss_gb_mean": grp["max_rss_gb"].mean(),
            "cpu_time_min_sum": grp["cpu_time"].sum() / 60.0,
            "mean_load_mean": grp["mean_load"].mean(),
        })
    return (
        pd.DataFrame(rows)
        .sort_values(["rule", "sample", "hap"])
        .reset_index(drop=True)
    )


def print_overview(df: pd.DataFrame, summary: pd.DataFrame) -> None:
    """Print a quick overview suitable for copying into manuscript prose."""
    bar = "=" * 78
    print(f"\n{bar}")
    print("KaryoScope assembly pipeline benchmark overview")
    print(bar)
    print(f"Total benchmark files parsed: {len(df)}")
    samp_haps = sorted(
        df[["sample", "hap"]].drop_duplicates()
        .apply(lambda r: f"{r['sample']}.{r['hap']}", axis=1)
    )
    print("Samples/haps: " + ", ".join(samp_haps))
    print()

    for rule in ["get_featureIDs_assembly", "smooth_features_assembly"]:
        sub = df[df["rule"] == rule]
        if sub.empty:
            print(f"[{rule}] no records")
            continue
        print(f"[{rule}]  n={len(sub)}")
        print(
            f"  wall-clock (min):  "
            f"min={sub['runtime_min'].min():.2f}, "
            f"median={sub['runtime_min'].median():.2f}, "
            f"mean={sub['runtime_min'].mean():.2f}, "
            f"max={sub['runtime_min'].max():.2f}"
        )
        print(
            f"  max_rss (GiB):     "
            f"min={sub['max_rss_gb'].min():.2f}, "
            f"median={sub['max_rss_gb'].median():.2f}, "
            f"mean={sub['max_rss_gb'].mean():.2f}, "
            f"max={sub['max_rss_gb'].max():.2f}"
        )
        print(
            f"  cpu_time (min):    "
            f"min={sub['cpu_time'].min()/60:.2f}, "
            f"median={sub['cpu_time'].median()/60:.2f}, "
            f"mean={sub['cpu_time'].mean()/60:.2f}, "
            f"max={sub['cpu_time'].max()/60:.2f}"
        )
        print()

    print("Per-sample summary:")
    with pd.option_context(
        "display.max_rows", None,
        "display.max_columns", None,
        "display.width", 200,
        "display.float_format", lambda x: f"{x:.2f}",
    ):
        print(summary.to_string(index=False))
    print(bar + "\n")


def parse_samples_arg(values: list[str] | None) -> dict[str, list[str]]:
    """Parse ``--samples CHM13:hap1 HG002:hap1,hap2`` into a dict."""
    if not values:
        return DEFAULT_SAMPLES
    out: dict[str, list[str]] = {}
    for v in values:
        if ":" not in v:
            raise argparse.ArgumentTypeError(
                f"--samples entry must be SAMPLE:hap[,hap...]; got '{v}'"
            )
        sample, haps = v.split(":", 1)
        out[sample] = [h.strip() for h in haps.split(",") if h.strip()]
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--results-dir", required=True, type=Path,
        help="Path to the Snakemake 'results/' directory.",
    )
    parser.add_argument(
        "--database", default="KS_human_CHM13_v2",
        help="Database name (default: KS_human_CHM13_v2).",
    )
    parser.add_argument(
        "--output", required=True, type=Path,
        help="Output TSV of all combined benchmark rows (long format).",
    )
    parser.add_argument(
        "--summary", type=Path, default=None,
        help="Optional output TSV of per-(sample, hap, rule) summary stats.",
    )
    parser.add_argument(
        "--samples", nargs="+", default=None,
        help=(
            "Override samples to include. Format: SAMPLE:hap1,hap2 "
            "(e.g. --samples CHM13:hap1 HG002:hap1,hap2). "
            "Default: CHM13:hap1 HG002:hap1,hap2."
        ),
    )
    parser.add_argument(
        "--featuresets", nargs="+", default=FEATURESETS,
        help=f"Featuresets for smooth_features_assembly. Default: {FEATURESETS}",
    )
    args = parser.parse_args()

    samples = parse_samples_arg(args.samples)

    df = collect_benchmarks(
        results_dir=args.results_dir,
        database=args.database,
        samples=samples,
        featuresets=args.featuresets,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, sep="\t", index=False)
    print(f"[ok] wrote {len(df)} rows -> {args.output}")

    summary = make_summary(df)
    if args.summary is not None:
        args.summary.parent.mkdir(parents=True, exist_ok=True)
        summary.to_csv(args.summary, sep="\t", index=False)
        print(f"[ok] wrote summary -> {args.summary}")

    print_overview(df, summary)


if __name__ == "__main__":
    main()
