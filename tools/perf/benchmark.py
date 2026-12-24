"""Publication-grade cross-platform benchmark suite for `seedmatch` and `SeedMatchR`.

Measures:
1. Cold-process import latency (`import seedmatch`) across repeats.
2. `seed_match_report` wall time (median, IQR, min, max), thread scaling (1, 2, 4, ..., all),
   peak resident memory, and SHA-256 parity across Python and optional R `SeedMatchR`.
3. Single-threaded `full_search` grid breakdown (`indels=off` and `indels=on`, mm0..mm4).
4. Library-scale candidate siRNA tiling throughput (`count_matches` + `seed_match_report`).
5. Operational v2.0 analysis modules (`wobble_bulge_matches`, `compensatory_sites`, `e_value_null`,
   `kmer_counts`/`kmer_gene_counts`, `ecdf_test`, `benchmark_predictions`).

Usage (run from repository root):
    uv run python tools/perf/benchmark.py run \\
        --refs-dir ~/Development/refs/seedmatch \\
        --builds rnor7 hg38 \\
        --repeats 5 \\
        --tiling-guides 100 \\
        --out-dir tmp/bench

    python3 tools/perf/benchmark.py summarize tmp/bench/*/benchmark.json
"""

from __future__ import annotations

import argparse
import dataclasses
import datetime as dt
import hashlib
import json
import os
import platform
import re
import resource
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from importlib.metadata import version as pkg_version
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from collections.abc import Callable

    import pandas as pd

    from seedmatch import Guide, SequenceSet

GUIDE = "UUAUAGAGCAAGAACACUGUUUU"
RAT_DE_TABLE = Path("tests/data/DESEQ2_results.tsv")
BENCH_R_SCRIPT = Path("tools/perf/benchmark.R")
_MIN_IQR_SAMPLES = 4
_MEMINFO_MIN_FIELDS = 2
_SYNTHETIC_L2FC_CUT = -0.75


def _peak_mib() -> float:
    """Return peak resident set size of the current process in MiB.

    On Linux, `ru_maxrss` inherits the parent's high-water mark across `fork()` until the child's
    RSS exceeds it; `VmHWM` in `/proc/self/status` tracks only the post-`execve` address space.
    """
    status = Path("/proc/self/status")
    if sys.platform.startswith("linux") and status.is_file():
        for line in status.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("VmHWM:"):
                parts = line.split()
                if len(parts) >= _MEMINFO_MIN_FIELDS and parts[1].isdigit():
                    return int(parts[1]) / 2**10
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 2**20 if sys.platform == "darwin" else peak / 2**10


def _stats(values: list[float]) -> dict[str, float]:
    ordered = sorted(values)
    n = len(ordered)
    q1 = ordered[n // 4] if n >= _MIN_IQR_SAMPLES else ordered[0]
    q3 = ordered[(3 * n) // 4] if n >= _MIN_IQR_SAMPLES else ordered[-1]
    return {
        "median": float(statistics.median(ordered)),
        "iqr": float(q3 - q1),
        "min": ordered[0],
        "max": ordered[-1],
        "mean": float(statistics.fmean(ordered)),
    }


def _run_tool(name: str, args: list[str]) -> str:
    exe = shutil.which(name)
    if exe is None:
        return ""
    out = subprocess.run([exe, *args], capture_output=True, text=True, check=False)  # noqa: S603
    return out.stdout.strip() if out.returncode == 0 else ""


def _cpu_model() -> str:
    if sys.platform == "darwin":
        brand = _run_tool("sysctl", ["-n", "machdep.cpu.brand_string"])
        if brand:
            return brand
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.lower().startswith(("model name", "hardware")):
                _, _, value = line.partition(":")
                if value.strip():
                    return value.strip()
    return platform.processor() or platform.machine()


def _total_ram_gib() -> float | None:
    if sys.platform == "darwin":
        raw = _run_tool("sysctl", ["-n", "hw.memsize"])
        if raw.isdigit():
            return int(raw) / 2**30
    meminfo = Path("/proc/meminfo")
    if meminfo.is_file():
        for line in meminfo.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("MemTotal:"):
                parts = line.split()
                if len(parts) >= _MEMINFO_MIN_FIELDS and parts[1].isdigit():
                    return int(parts[1]) / 2**20
    return None


def _machine_info() -> dict[str, Any]:
    from seedmatch._pool import pool_width  # noqa: PLC0415

    load_avg: list[float] | None = None
    if hasattr(os, "getloadavg"):
        load_avg = [round(v, 2) for v in os.getloadavg()]
    ram = _total_ram_gib()
    return {
        "timestamp_utc": dt.datetime.now(dt.UTC).isoformat(timespec="seconds"),
        "git_sha": _run_tool("git", ["rev-parse", "HEAD"]),
        "os": platform.system(),
        "os_release": platform.release(),
        "machine": platform.machine(),
        "cpu_model": _cpu_model(),
        "cpu_count": os.cpu_count(),
        "usable_cpus": pool_width(None),
        "ram_gib": round(ram, 2) if ram is not None else None,
        "load_avg": load_avg,
        "python": sys.version.split()[0],
        "rustc": _run_tool("rustc", ["--version"]),
        "packages": {name: pkg_version(name) for name in ("seedmatch", "numpy", "pandas", "scipy")},
    }


def _cold_import_times(repeats: int) -> dict[str, Any]:
    code = (
        "import time; t0 = time.perf_counter(); import seedmatch; "
        "print(f'{time.perf_counter() - t0:.6f}')"
    )
    samples = []
    for _ in range(repeats):
        out = subprocess.run(  # noqa: S603
            [sys.executable, "-c", code], capture_output=True, text=True, check=True
        )
        samples.append(float(out.stdout.strip()))
    return {"samples": samples, **_stats(samples)}


def _extract_utr3_fasta(ref_dir: Path, out_fasta: Path) -> tuple[SequenceSet, float]:
    from seedmatch import FeatureType, Reference, read_fasta, write_fasta  # noqa: PLC0415

    t0 = time.perf_counter()
    with Reference.from_directory(ref_dir) as ref:
        utr3 = ref.sequences(FeatureType.UTR3)
    extract_s = time.perf_counter() - t0
    if len(set(utr3.gene_ids)) != len(utr3):
        msg = f"{ref_dir}: a gene has more than one canonical 3' UTR"
        raise SystemExit(msg)
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(dataclasses.replace(utr3, ids=utr3.gene_ids), out_fasta)
    return read_fasta(out_fasta), extract_s


def _make_de_table(build: str, sequences: SequenceSet, out_tsv: Path) -> pd.DataFrame:
    import numpy as np  # noqa: PLC0415
    import pandas as pd  # noqa: PLC0415

    from seedmatch import Guide, Seed, count_matches  # noqa: PLC0415

    if build.startswith("rnor") and RAT_DE_TABLE.is_file():
        de = pd.read_csv(RAT_DE_TABLE, sep="\t")
        shutil.copy(RAT_DE_TABLE, out_tsv)
        return de
    rng = np.random.default_rng(20261129)
    genes = list(dict.fromkeys(sequences.gene_ids))
    n = len(genes)
    counts = count_matches(Guide(GUIDE).target(Seed.MER7M8), sequences)
    by_gene = pd.Series(counts, index=sequences.gene_ids).groupby(level=0).max()
    seed_counts = np.array([int(by_gene.get(g, 0)) for g in genes], dtype=np.int64)
    l2fc = rng.normal(0.0, 0.5, size=n) - 0.35 * (seed_counts > 0)
    padj = np.where(
        l2fc < _SYNTHETIC_L2FC_CUT,
        rng.uniform(1e-6, 0.05, size=n),
        rng.uniform(0.05, 1.0, size=n),
    )
    de = pd.DataFrame(
        {
            "gene_id": genes,
            "baseMean": rng.uniform(50.0, 5000.0, size=n),
            "log2FoldChange": l2fc,
            "lfcSE": rng.uniform(0.05, 0.3, size=n),
            "stat": l2fc / 0.15,
            "pvalue": padj / 2.0,
            "padj": padj,
            "symbol": genes,
        }
    )
    de.to_csv(out_tsv, sep="\t", index=False)
    return de


def _worker_schedule(max_workers: int) -> list[int]:
    schedule = [w for w in (1, 2, 4, 8, 12, 16) if w < max_workers]
    if max_workers not in schedule:
        schedule.append(max_workers)
    return schedule


def _run_python_report_subprocess(
    fasta: Path, de_path: Path, workers: int, repeats: int
) -> dict[str, Any]:
    """Run in a fresh process so peak RSS reflects this worker count cleanly."""
    script = f"""
import hashlib, json, resource, sys, time
from pathlib import Path
import pandas as pd
from seedmatch import Guide, read_fasta, report_html, seed_match_report

def peak_mib():
    status = Path("/proc/self/status")
    if sys.platform.startswith("linux") and status.is_file():
        for line in status.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("VmHWM:"):
                parts = line.split()
                if len(parts) >= 2 and parts[1].isdigit():
                    return int(parts[1]) / 2**10
    p = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return p / 2**20 if sys.platform == "darwin" else p / 2**10

seqs = read_fasta({str(fasta)!r})
de = pd.read_csv({str(de_path)!r}, sep="\\t")
guide = Guide({GUIDE!r})
rss_before = peak_mib()

t0 = time.perf_counter()
res = seed_match_report(de, seqs, guide, workers={workers})
first_s = time.perf_counter() - t0

times = []
for _ in range({repeats}):
    t0 = time.perf_counter()
    res = seed_match_report(de, seqs, guide, workers={workers})
    times.append(time.perf_counter() - t0)

t_html = time.perf_counter()
report_html(res, guide)
html_s = time.perf_counter() - t_html
rss_peak = peak_mib()

report_sha = hashlib.sha256(res.report.to_csv(sep="\\t", index=False).encode()).hexdigest()
matches_sha = hashlib.sha256(res.matches.to_csv(sep="\\t", index=False).encode()).hexdigest()
summary = res.report.set_index("category")
in_silico = float(summary.loc["In silico predictions", "Total"])
off_target = float(summary.loc["Off-target predictions", "Total"])
print(json.dumps({{
    "workers": {workers},
    "first_call_seconds": first_s,
    "repeat_seconds": times,
    "html_seconds": html_s,
    "rss_before_mib": rss_before,
    "rss_peak_mib": rss_peak,
    "rss_delta_mib": rss_peak - rss_before,
    "in_silico_total": in_silico,
    "off_target_total": off_target,
    "report_sha256": report_sha,
    "matches_sha256": matches_sha,
}}))
"""
    out = subprocess.run(  # noqa: S603
        [sys.executable, "-c", script], capture_output=True, text=True, check=True
    )
    data: dict[str, Any] = json.loads(out.stdout)
    data.update(_stats(data["repeat_seconds"]))
    return data


def _parse_time_peak_mib(stderr_text: str) -> float | None:
    if sys.platform == "darwin":
        match = re.search(r"(\d+)\s+maximum resident set size", stderr_text)
        return int(match.group(1)) / 2**20 if match else None
    match = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", stderr_text)
    return int(match.group(1)) / 2**10 if match else None


def _run_r_report(
    fasta: Path, de_path: Path, repeats: int, r_lib: Path | None
) -> dict[str, Any] | None:
    rscript = shutil.which("Rscript")
    if rscript is None:
        return None
    time_bin = "/usr/bin/time"
    time_flag = "-l" if sys.platform == "darwin" else "-v"
    env = os.environ | {
        "BENCH_FASTA": str(fasta),
        "BENCH_DE": str(de_path),
        "BENCH_REPEATS": str(repeats),
        "BENCH_GUIDE": GUIDE,
    }
    if r_lib is not None:
        env["R_LIBS_USER"] = str(r_lib.resolve())
    elif Path("tools/golden/.rlib").is_dir():
        env["R_LIBS_USER"] = str(Path("tools/golden/.rlib").resolve())

    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tmp:
        json_path = Path(tmp.name)
    env["BENCH_JSON"] = str(json_path)
    cmd = (
        [time_bin, time_flag, rscript, "--vanilla", str(BENCH_R_SCRIPT)]
        if Path(time_bin).is_file()
        else [rscript, "--vanilla", str(BENCH_R_SCRIPT)]
    )
    try:
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)  # noqa: S603
        if proc.returncode != 0:
            return {"error": proc.stderr.strip()[-1000:]}
        data: dict[str, Any] = json.loads(json_path.read_text(encoding="utf-8"))
        peak = _parse_time_peak_mib(proc.stderr)
        if peak is not None:
            data["rss_peak_mib"] = peak
        return data
    finally:
        json_path.unlink(missing_ok=True)


def _benchmark_grid(sequences: SequenceSet, repeats: int) -> dict[str, Any]:
    from seedmatch import Guide  # noqa: PLC0415
    from seedmatch.report.grid import FullSearchOptions, _searches  # noqa: PLC0415
    from seedmatch.search import count_matches, match_ranges  # noqa: PLC0415

    guide = Guide(GUIDE)
    grids: dict[str, Any] = {}
    for indels in (False, True):
        key = "indels_on" if indels else "indels_off"
        options = FullSearchOptions(indels=indels)
        rows = []
        total_median = 0.0
        for search in _searches(guide, options):
            count_matches(search.target, sequences, search.options)
            samples = []
            for _ in range(repeats):
                t0 = time.perf_counter()
                count_matches(search.target, sequences, search.options)
                samples.append(time.perf_counter() - t0)
            index, starts, ends = match_ranges(search.target, sequences, search.options)
            digest = hashlib.sha256(index.tobytes() + starts.tobytes() + ends.tobytes()).hexdigest()
            summary = _stats(samples)
            total_median += summary["median"]
            rows.append({"search": search.name, **summary, "ranges_sha256": digest})
        grids[key] = {"total_median_seconds": total_median, "searches": rows}
    return grids


def _synthetic_guides(count: int) -> list[Guide]:
    """Generate deterministic 23-nt candidate guides tiled across a synthetic target mRNA."""
    import numpy as np  # noqa: PLC0415

    from seedmatch import Guide  # noqa: PLC0415

    rng = np.random.default_rng(20261129)
    alphabet = np.array(list("ACGU"))
    mrna = "".join(rng.choice(alphabet, size=count + 22).tolist())
    return [Guide(mrna[i : i + 23]) for i in range(count)]


def _benchmark_tiling(
    sequences: SequenceSet, de: pd.DataFrame, max_guides: int, workers: int
) -> dict[str, Any]:
    from seedmatch import SearchOptions, Seed, count_matches, seed_match_report  # noqa: PLC0415
    from seedmatch._pool import map_in_pool  # noqa: PLC0415

    guides = _synthetic_guides(max_guides)
    checkpoints = [n for n in (1, 10, 100, 1000) if n <= max_guides]
    if max_guides not in checkpoints:
        checkpoints.append(max_guides)

    mm1_opts = SearchOptions(max_mismatch=1)

    def _scan_one(guide: Guide) -> tuple[int, int]:
        target = guide.target(Seed.MER7M8)
        c0 = int((count_matches(target, sequences) > 0).sum())
        c1 = int((count_matches(target, sequences, mm1_opts) > 0).sum())
        return c0, c1

    seed_results_1t = []
    t0 = time.perf_counter()
    done = 0
    for n in checkpoints:
        for guide in guides[done:n]:
            _scan_one(guide)
        elapsed = time.perf_counter() - t0
        seed_results_1t.append({"guides": n, "seconds": elapsed, "guides_per_second": n / elapsed})
        done = n

    seed_results_mt = []
    for n in checkpoints:
        t0 = time.perf_counter()
        list(map_in_pool(_scan_one, guides[:n], workers))
        elapsed = time.perf_counter() - t0
        seed_results_mt.append({"guides": n, "seconds": elapsed, "guides_per_second": n / elapsed})

    report_n = min(max_guides, 50)
    report_guides = guides[:report_n]
    t0 = time.perf_counter()
    for guide in report_guides:
        seed_match_report(de, sequences, guide, workers=workers)
    report_elapsed = time.perf_counter() - t0
    return {
        "workers": workers,
        "mer7m8_mm0_mm1_tiling": seed_results_1t,
        "mer7m8_mm0_mm1_tiling_1t": seed_results_1t,
        "mer7m8_mm0_mm1_tiling_mt": seed_results_mt,
        "full_report_tiling": {
            "guides": report_n,
            "seconds": report_elapsed,
            "seconds_per_guide": report_elapsed / report_n,
            "projected_1000_guides_seconds": (report_elapsed / report_n) * 1000,
        },
    }


def _benchmark_modules(
    sequences: SequenceSet, de: pd.DataFrame, repeats: int, workers: int
) -> dict[str, Any]:
    import pandas as pd  # noqa: PLC0415

    from seedmatch import (  # noqa: PLC0415
        Alternative,
        EcdfTest,
        Guide,
        Seed,
        benchmark_predictions,
        compensatory_sites,
        count_matches,
        e_value_null,
        ecdf_test,
        kmer_counts,
        kmer_gene_counts,
        wobble_bulge_matches,
    )

    guide = Guide(GUIDE)
    target = guide.target(Seed.MER7M8)
    de_annotated = de.copy()
    counts = count_matches(target, sequences)
    by_gene = pd.Series(counts, index=sequences.gene_ids).groupby(level=0).max()
    de_annotated["mer7m8"] = [int(by_gene.get(g, 0)) for g in de_annotated["gene_id"]]
    seed_genes = de_annotated.loc[de_annotated["mer7m8"] >= 1, "gene_id"]
    bg_genes = de_annotated.loc[de_annotated["mer7m8"] == 0, "gene_id"]

    def time_fn(fn: Callable[[], object], n: int) -> dict[str, float]:
        fn()
        samples = []
        for _ in range(n):
            t0 = time.perf_counter()
            fn()
            samples.append(time.perf_counter() - t0)
        return _stats(samples)

    results: dict[str, Any] = {}
    results["wobble_bulge_matches"] = time_fn(
        lambda: wobble_bulge_matches(guide, sequences, workers=workers), repeats
    )
    results["compensatory_sites"] = time_fn(
        lambda: compensatory_sites(guide, sequences, workers=workers), repeats
    )
    results["e_value_null_100"] = time_fn(
        lambda: e_value_null(guide, sequences, rng=1, n_random=100, workers=workers),
        min(repeats, 3),
    )
    results["kmer_counts_k7_and_gene_counts"] = time_fn(
        lambda: kmer_gene_counts(kmer_counts(sequences, k=7)), repeats
    )
    results["ecdf_ks"] = time_fn(
        lambda: ecdf_test(
            de_annotated,
            target=seed_genes,
            background=bg_genes,
            test=EcdfTest.KS,
            alternative=Alternative.GREATER,
        ),
        repeats,
    )
    results["ecdf_wasserstein"] = time_fn(
        lambda: ecdf_test(
            de_annotated, target=seed_genes, background=bg_genes, test=EcdfTest.WASSERSTEIN
        ),
        repeats,
    )
    results["ecdf_dts_2000"] = time_fn(
        lambda: ecdf_test(
            de_annotated, target=seed_genes, background=bg_genes, test=EcdfTest.DTS, rng=1
        ),
        min(repeats, 3),
    )
    results["benchmark_predictions"] = time_fn(
        lambda: benchmark_predictions(de_annotated, column="mer7m8"), repeats
    )
    results["peak_rss_mib"] = _peak_mib()
    return results


def _render_markdown(payload: dict[str, Any]) -> str:
    m = payload["machine"]
    sw_line = (
        f"- **Software:** Python {m['python']}, seedmatch {m['packages']['seedmatch']}, "
        f"numpy {m['packages']['numpy']}, pandas {m['packages']['pandas']}, "
        f"scipy {m['packages']['scipy']}, {m['rustc']}"
    )
    cold_line = (
        f"- **Cold `import seedmatch`:** median {payload['cold_import']['median']:.3f} s "
        f"(IQR {payload['cold_import']['iqr']:.3f} s)"
    )
    lines = [
        f"# seedmatch Benchmark Report ({m['os']} {m['machine']})",
        "",
        f"- **Date (UTC):** {m['timestamp_utc']}",
        f"- **Commit:** `{m['git_sha'][:12]}`",
        f"- **CPU:** {m['cpu_model']} ({m['usable_cpus']} usable / {m['cpu_count']} logical CPUs)",
        f"- **RAM:** {m['ram_gib']} GiB | **Load avg:** {m['load_avg']}",
        sw_line,
        cold_line,
        "",
    ]
    report_header = (
        "| Implementation | Workers | Median (s) | IQR (s) | First call (s) "
        "| Peak RSS (MiB) | Speedup vs R | In silico Total |"
    )
    for build, data in payload["builds"].items():
        build_heading = (
            f"## Build: `{build}` "
            f"({data['n_sequences']:,} sequences, {data['total_bases']:,} bases)"
        )
        lines += [
            build_heading,
            "",
            f"- `Reference.sequences(UTR3)` extraction: {data['extract_utr3_seconds']:.3f} s",
            "",
            "### `seed_match_report` Scaling & R Parity",
            "",
            report_header,
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
        r_data = data.get("r_report")
        r_median = (
            r_data["median_seconds"]
            if isinstance(r_data, dict) and "median_seconds" in r_data
            else None
        )
        for row in data["python_report"]:
            sp = f"{r_median / row['median']:.1f}x" if r_median else "-"
            lines.append(
                f"| seedmatch (Python+Rust) | {row['workers']} | {row['median']:.3f} | "
                f"{row['iqr']:.3f} | {row['first_call_seconds']:.3f} | "
                f"{row['rss_peak_mib']:.1f} | {sp} | {row['in_silico_total']:.0f} |"
            )
        if isinstance(r_data, dict) and "median_seconds" in r_data:
            r_peak = r_data.get("rss_peak_mib") or r_data.get("rss_after_mib")
            r_peak_str = f"{r_peak:.1f}" if r_peak is not None else "-"
            lines.append(
                f"| SeedMatchR (R {r_data['r_version']}) | 1 | {r_data['median_seconds']:.3f} | "
                f"{r_data['iqr_seconds']:.3f} | {r_data['first_call_seconds']:.3f} | "
                f"{r_peak_str} | 1.0x | {r_data['in_silico_total']:.0f} |"
            )
        elif isinstance(r_data, dict) and "error" in r_data:
            lines.append(f"\n> R benchmark failed: `{r_data['error'][:200]}`")

        tiling = data["tiling"]
        rt = tiling["full_report_tiling"]
        tiling_line = (
            f"- Full `seed_match_report` ({rt['guides']} guides, {tiling['workers']} workers): "
            f"**{rt['seconds']:.2f} s** ({rt['seconds_per_guide']:.3f} s/guide; "
            f"projected 1,000 guides: **{rt['projected_1000_guides_seconds']:.1f} s**)"
        )
        lines += [
            "",
            "### High-Throughput Candidate Library Tiling",
            "",
            tiling_line,
            "",
            "| Guides (`mer7m8` mm0 + mm1) | Total (s) | Guides / s |",
            "|---:|---:|---:|",
        ]
        for row in tiling["mer7m8_mm0_mm1_tiling"]:
            line = f"| {row['guides']:,} | {row['seconds']:.3f} | {row['guides_per_second']:.1f} |"
            lines.append(line)

        lines += [
            "",
            "### `full_search` Grid Totals (1 thread, median sum)",
            "",
            f"- `indels=off`: **{data['grid']['indels_off']['total_median_seconds']:.3f} s**",
            f"- `indels=on`: **{data['grid']['indels_on']['total_median_seconds']:.3f} s**",
            "",
            "### Operational v2.0 Analysis Modules",
            "",
            "| Module | Median (s) | IQR (s) |",
            "|---|---:|---:|",
        ]
        for name, stats in data["modules"].items():
            if isinstance(stats, dict) and "median" in stats:
                lines.append(f"| `{name}` | {stats['median']:.4f} | {stats['iqr']:.4f} |")
        lines.append("")
    return "\n".join(lines)


def _cmd_run(args: argparse.Namespace) -> None:
    from seedmatch._pool import pool_width  # noqa: PLC0415

    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    max_workers = pool_width(None)
    workers_list = _worker_schedule(max_workers)
    payload: dict[str, Any] = {
        "machine": _machine_info(),
        "repeats": args.repeats,
        "cold_import": _cold_import_times(args.repeats),
        "builds": {},
    }

    for build in args.builds:
        ref_dir = args.refs_dir / build
        fasta = out_dir / f"{build}_utr3.fa"
        de_path = out_dir / f"{build}_de.tsv"
        sequences, extract_s = _extract_utr3_fasta(ref_dir, fasta)
        de = _make_de_table(build, sequences, de_path)

        py_reports = [
            _run_python_report_subprocess(fasta, de_path, w, args.repeats) for w in workers_list
        ]
        shas = {row["report_sha256"] for row in py_reports}
        if len(shas) != 1:
            msg = f"{build}: report SHA-256 differs across worker counts: {shas}"
            raise SystemExit(msg)

        r_report = (
            _run_r_report(fasta, de_path, args.repeats, args.r_lib) if args.include_r else None
        )
        grid = _benchmark_grid(sequences, args.repeats)
        tiling = _benchmark_tiling(sequences, de, args.tiling_guides, max_workers)
        modules = _benchmark_modules(sequences, de, args.repeats, max_workers)

        payload["builds"][build] = {
            "n_sequences": len(sequences),
            "total_bases": int(sequences.lengths().sum()),
            "extract_utr3_seconds": extract_s,
            "python_report": py_reports,
            "r_report": r_report,
            "grid": grid,
            "tiling": tiling,
            "modules": modules,
        }

    json_file = out_dir / "benchmark.json"
    md_file = out_dir / "benchmark.md"
    json_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    md_text = _render_markdown(payload)
    md_file.write_text(md_text + "\n", encoding="utf-8")
    print(md_text)
    print(f"Wrote {json_file} and {md_file}")


def _cmd_summarize(args: argparse.Namespace) -> None:
    header = (
        "| Platform | CPU (usable) | Build | seedmatch 1T (s) | seedmatch AllT (s) "
        "| R SeedMatchR (s) | Speedup (1T / AllT) | Peak RSS Py / R (MiB) "
        "| 1,000-guide proj (s) |"
    )
    lines = [
        "# Cross-Platform seedmatch Benchmark Summary",
        "",
        header,
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for path in args.files:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        m = data["machine"]
        plat = f"{m['os']} {m['machine']}"
        cpu = f"{m['cpu_model'][:28]} ({m['usable_cpus']})"
        for build, b in data["builds"].items():
            py_1t = next(r for r in b["python_report"] if r["workers"] == 1)
            py_all = b["python_report"][-1]
            r = b.get("r_report")
            r_med = r["median_seconds"] if isinstance(r, dict) and "median_seconds" in r else None
            r_str = f"{r_med:.2f}" if r_med else "-"
            sp_str = (
                f"{r_med / py_1t['median']:.1f}x / {r_med / py_all['median']:.1f}x"
                if r_med
                else "-"
            )
            r_rss = r.get("rss_peak_mib") or r.get("rss_after_mib") if isinstance(r, dict) else None
            rss_str = (
                f"{py_all['rss_peak_mib']:.0f} / {r_rss:.0f}"
                if r_rss is not None
                else f"{py_all['rss_peak_mib']:.0f} / -"
            )
            proj = b["tiling"]["full_report_tiling"]["projected_1000_guides_seconds"]
            lines.append(
                f"| {plat} | {cpu} | `{build}` | {py_1t['median']:.2f} | {py_all['median']:.2f} | "
                f"{r_str} | {sp_str} | {rss_str} | {proj:.0f} |"
            )
    text = "\n".join(lines) + "\n"
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    print(text)


def main() -> None:
    parser = argparse.ArgumentParser(description="Publication-grade benchmark suite for seedmatch.")
    sub = parser.add_subparsers(dest="command", required=True)

    run_p = sub.add_parser("run", help="run benchmarks on local references")
    run_p.add_argument(
        "--refs-dir", type=Path, required=True, help="directory with <build>/ subdirs"
    )
    run_p.add_argument("--builds", nargs="+", default=["rnor7"], help="reference build keys")
    run_p.add_argument("--repeats", type=int, default=5, help="timed repeats after warmup")
    run_p.add_argument("--tiling-guides", type=int, default=100, help="guides for tiling benchmark")
    run_p.add_argument("--include-r", action="store_true", help="also time R SeedMatchR")
    run_p.add_argument(
        "--r-lib", type=Path, default=None, help="R library path containing SeedMatchR"
    )
    run_p.add_argument("--out-dir", type=Path, default=Path("tmp/bench"), help="output directory")

    sum_p = sub.add_parser("summarize", help="combine platform benchmark.json files into one table")
    sum_p.add_argument("files", nargs="+", type=Path, help="benchmark.json paths")
    sum_p.add_argument("--out", type=Path, default=None, help="optional Markdown output path")

    args = parser.parse_args()
    if args.command == "run":
        _cmd_run(args)
    else:
        _cmd_summarize(args)


if __name__ == "__main__":
    main()
