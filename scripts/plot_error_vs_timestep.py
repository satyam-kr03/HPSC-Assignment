import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def parse_case(text: str):
    if ":" not in text:
        raise ValueError(f"Invalid --case '{text}'. Expected format dt:path/to/file.csv")
    dt_raw, path_raw = text.split(":", 1)
    return float(dt_raw), Path(path_raw)


def read_trajectory_from_snapshots(snapshot_glob: str, particle_id: int) -> pd.DataFrame:
    rows = []
    for path in sorted(Path().glob(snapshot_glob)):
        df = pd.read_csv(path)
        particle_rows = df[df["id"] == particle_id]
        if particle_rows.empty:
            continue
        row = particle_rows.iloc[0]
        rows.append({"step": float(row["step"]), "time": float(row["time"]), "z": float(row["z"])})

    if not rows:
        raise ValueError(
            "No snapshot rows found for selected particle. "
            "Check that snapshot_step_*.csv files exist and contain the selected particle id."
        )

    return pd.DataFrame(rows).sort_values(["time", "step"]).reset_index(drop=True)


def compute_error(csv_path: Path, z0: float | None, g: float, mode: str) -> float:
    df = pd.read_csv(csv_path)
    if "time" not in df.columns or "z" not in df.columns:
        snapshots_glob = str(csv_path.parent / "snapshot_step_*.csv")
        df = read_trajectory_from_snapshots(snapshots_glob, particle_id=0)

    t = df["time"].to_numpy()
    z_num = df["z"].to_numpy()
    t_rel = t - t[0]
    z0_eff = float(z_num[0]) if z0 is None else z0
    z_ana = z0_eff - 0.5 * g * t_rel**2
    err = np.abs(z_num - z_ana)

    if mode == "final":
        return float(err[-1])
    return float(np.max(err))


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot free-fall error vs timestep")
    parser.add_argument(
        "--case",
        action="append",
        required=True,
        help="One case in format dt:path/to/freefall.csv ; provide multiple --case entries",
    )
    parser.add_argument(
        "--z0",
        type=float,
        default=None,
        help="Initial z position used in analytical solution. If omitted, uses each case's first recorded z.",
    )
    parser.add_argument("--g", type=float, default=9.81, help="Gravity magnitude")
    parser.add_argument(
        "--mode",
        choices=["final", "max"],
        default="final",
        help="Error metric: final time error or maximum error over the trajectory",
    )
    parser.add_argument("--out", default="results/error_vs_timestep.png")
    args = parser.parse_args()

    pairs = [parse_case(c) for c in args.case]
    pairs.sort(key=lambda x: x[0])

    dts = []
    errors = []
    for dt, path in pairs:
        if not path.exists():
            raise FileNotFoundError(f"Missing input file: {path}")
        dts.append(dt)
        errors.append(compute_error(path, args.z0, args.g, args.mode))

    dts = np.array(dts)
    errors = np.array(errors)

    plt.figure(figsize=(6, 4))
    plt.loglog(dts, errors, "o-", label="measured error")

    ref = errors[0] * (dts / dts[0])
    plt.loglog(dts, ref, "k--", label="O(dt) reference")

    plt.xlabel("timestep, dt [s]")
    plt.ylabel("absolute error [m]")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(args.out, dpi=900)


if __name__ == "__main__":
    main()
