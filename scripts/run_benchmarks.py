#!/usr/bin/env python3
import argparse
import csv
import os
import re
import statistics
import subprocess
import sys
from pathlib import Path


TOTAL_RE = re.compile(r"TOTAL\s*:\s*([0-9eE+\-.]+)\s*s")
CONTACT_RE = re.compile(r"compute_particle_contacts\s*:\s*([0-9eE+\-.]+)\s*s")
METRICS_RE = re.compile(
    r"CONTACT_METRICS\s*:\s*method=(\w+)\s+"
    r"candidates=(\d+)\s+particle_contacts=(\d+)\s+wall_contacts=(\d+)\s+"
    r"checks=(\d+)\s+max_force_diff=([0-9eE+\-.]+)"
)


def parse_int_list(raw: str):
    return [int(v.strip()) for v in raw.split(",") if v.strip()]


def run_command(cmd, cwd):
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"Command failed ({result.returncode}): {' '.join(cmd)}\n"
            f"stdout:\n{result.stdout}\n"
            f"stderr:\n{result.stderr}"
        )
    return result.stdout


def extract_total_seconds(output: str) -> float:
    match = TOTAL_RE.search(output)
    if not match:
        raise ValueError("Could not parse TOTAL runtime from solver output")
    return float(match.group(1))


def extract_contact_seconds(output: str) -> float:
    match = CONTACT_RE.search(output)
    if not match:
        raise ValueError("Could not parse contact-stage runtime from solver output")
    return float(match.group(1))


def extract_contact_metrics(output: str):
    match = METRICS_RE.search(output)
    if not match:
        raise ValueError("Could not parse CONTACT_METRICS from solver output")
    return {
        "method": match.group(1),
        "candidate_pairs": int(match.group(2)),
        "particle_contacts": int(match.group(3)),
        "wall_contacts": int(match.group(4)),
        "checks": int(match.group(5)),
        "max_force_diff": float(match.group(6)),
    }


def median_metrics(cmd, cwd: Path, repeats: int):
    total_runs = []
    contact_runs = []
    candidate_runs = []
    particle_contact_runs = []
    wall_contact_runs = []
    for _ in range(repeats):
        out = run_command(cmd, cwd)
        total_runs.append(extract_total_seconds(out))
        contact_runs.append(extract_contact_seconds(out))
        m = extract_contact_metrics(out)
        candidate_runs.append(m["candidate_pairs"])
        particle_contact_runs.append(m["particle_contacts"])
        wall_contact_runs.append(m["wall_contacts"])

    return {
        "runtime_s": statistics.median(total_runs),
        "contact_runtime_s": statistics.median(contact_runs),
        "candidate_pairs": int(statistics.median(candidate_runs)),
        "particle_contacts": int(statistics.median(particle_contact_runs)),
        "wall_contacts": int(statistics.median(wall_contact_runs)),
    }


def main():
    parser = argparse.ArgumentParser(description="Run DEM scaling benchmarks for multiple N and thread counts")
    parser.add_argument("--project_root", default=".")
    parser.add_argument("--Ns", default="200,1000,5000", help="Comma-separated particle counts")
    parser.add_argument("--threads", default="1,2,4,8", help="Comma-separated thread counts")
    parser.add_argument("--repeats", type=int, default=3, help="Runs per configuration; median is reported")
    parser.add_argument("--dt", type=float, default=1e-5)
    parser.add_argument("--t_end", type=float, default=0.01)
    parser.add_argument("--output_freq", type=int, default=100)
    parser.add_argument("--chunk", type=int, default=16)
    parser.add_argument("--outdir", default="results/benchmarks")
    parser.add_argument("--methods", default="bruteforce,grid", help="Comma-separated contact search methods")
    parser.add_argument("--make_plots", action="store_true")
    args = parser.parse_args()

    root = Path(args.project_root).resolve()
    outdir = (root / args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    Ns = parse_int_list(args.Ns)
    threads = parse_int_list(args.threads)
    methods = [v.strip() for v in args.methods.split(",") if v.strip()]
    if 1 not in threads:
        threads = sorted(set([1] + threads))
    else:
        threads = sorted(set(threads))

    dem_serial = root / "build" / "dem_serial"
    dem_parallel = root / "build" / "dem_parallel"
    if not dem_serial.exists() or not dem_parallel.exists():
        raise FileNotFoundError("Required binaries missing. Build with: make serial parallel")

    summary_rows = []

    for N in Ns:
        print(f"[bench] N={N}")
        per_n_rows = []
        serial_baseline = {}

        for method in methods:
            serial_out = outdir / f"N{N}_{method}_serial"
            serial_cmd = [
                str(dem_serial),
                "--contact_search",
                method,
                "--N",
                str(N),
                "--dt",
                str(args.dt),
                "--t_end",
                str(args.t_end),
                "--output_freq",
                str(args.output_freq),
                "--outdir",
                str(serial_out),
            ]
            serial_metrics = median_metrics(serial_cmd, root, args.repeats)
            serial_baseline[method] = serial_metrics["runtime_s"]

            for p in threads:
                par_out = outdir / f"N{N}_{method}_p{p}"
                par_cmd = [
                    str(dem_parallel),
                    "--parallel",
                    "--threads",
                    str(p),
                    "--chunk",
                    str(args.chunk),
                    "--contact_search",
                    method,
                    "--N",
                    str(N),
                    "--dt",
                    str(args.dt),
                    "--t_end",
                    str(args.t_end),
                    "--output_freq",
                    str(args.output_freq),
                    "--outdir",
                    str(par_out),
                ]
                par_metrics = median_metrics(par_cmd, root, args.repeats)
                tp = par_metrics["runtime_s"]
                t1 = serial_baseline[method]
                speedup = t1 / tp if tp > 0 else 0.0
                efficiency = speedup / p if p > 0 else 0.0
                row = {
                    "N": N,
                    "method": method,
                    "threads": p,
                    "runtime_s": tp,
                    "contact_runtime_s": par_metrics["contact_runtime_s"],
                    "candidate_pairs": par_metrics["candidate_pairs"],
                    "particle_contacts": par_metrics["particle_contacts"],
                    "wall_contacts": par_metrics["wall_contacts"],
                    "speedup": speedup,
                    "efficiency": efficiency,
                    "T1_serial_s": t1,
                }
                per_n_rows.append(row)
                summary_rows.append(row)
                print(
                    f"  method={method:<10s} p={p:<2d} T={tp:.6f}s  Tc={par_metrics['contact_runtime_s']:.6f}s  candidates={par_metrics['candidate_pairs']}"
                )

        per_n_csv = outdir / f"scaling_N{N}.csv"
        with per_n_csv.open("w", newline="") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=[
                    "N",
                    "method",
                    "threads",
                    "runtime_s",
                    "contact_runtime_s",
                    "candidate_pairs",
                    "particle_contacts",
                    "wall_contacts",
                    "speedup",
                    "efficiency",
                    "T1_serial_s",
                ],
            )
            writer.writeheader()
            for row in per_n_rows:
                writer.writerow(row)

        if args.make_plots:
            plot_script = root / "scripts" / "plot_scaling.py"
            if plot_script.exists():
                out_speedup = outdir / f"speedup_N{N}.png"
                out_eff = outdir / f"efficiency_N{N}.png"
                plot_cmd = [
                    sys.executable,
                    str(plot_script),
                    "--csv",
                    str(per_n_csv),
                    "--out_speedup",
                    str(out_speedup),
                    "--out_eff",
                    str(out_eff),
                ]
                run_command(plot_cmd, root)

    summary_csv = outdir / "runtime_summary.csv"
    with summary_csv.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "N",
                "method",
                "threads",
                "runtime_s",
                "contact_runtime_s",
                "candidate_pairs",
                "particle_contacts",
                "wall_contacts",
                "speedup",
                "efficiency",
                "T1_serial_s",
            ],
        )
        writer.writeheader()
        for row in summary_rows:
            writer.writerow(row)

    print(f"\n[bench] Wrote summary: {summary_csv}")
    print("[bench] Done")


if __name__ == "__main__":
    main()
