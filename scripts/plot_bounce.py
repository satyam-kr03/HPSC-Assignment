import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def read_z_timeseries(snapshot_glob: str, particle_id: int) -> pd.DataFrame:
    rows = []
    for path in sorted(Path().glob(snapshot_glob)):
        df = pd.read_csv(path)
        particle_rows = df[df["id"] == particle_id]
        if particle_rows.empty:
            continue
        row = particle_rows.iloc[0]
        rows.append({"step": float(row["step"]), "time": float(row["time"]), "z": float(row["z"])})

    if not rows:
        raise ValueError("No snapshot rows found for selected particle. Check --snapshots and --particle-id.")

    return pd.DataFrame(rows).sort_values(["time", "step"]).reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--snapshots", default="results/snapshot_step_*.csv")
    parser.add_argument("--particle-id", type=int, default=0)
    parser.add_argument("--out", default="results/bounce_height_vs_time.png")
    args = parser.parse_args()

    df = read_z_timeseries(args.snapshots, args.particle_id)

    plt.figure(figsize=(7, 4))
    plt.plot(df["time"], df["z"], "o-", ms=3)
    plt.xlabel("time [s]")
    plt.ylabel("height z [m]")
    plt.title("Bouncing particle height vs time")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.minorticks_on()
    plt.tight_layout()
    plt.savefig(args.out, dpi=900)


if __name__ == "__main__":
    main()
