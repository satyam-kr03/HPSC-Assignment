import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def read_trajectory_from_snapshots(snapshot_glob: str, particle_id: int) -> pd.DataFrame:
    rows = []
    for path in sorted(Path().glob(snapshot_glob)):
        df = pd.read_csv(path)
        particle_rows = df[df["id"] == particle_id]
        if particle_rows.empty:
            continue
        row = particle_rows.iloc[0]
        rows.append(
            {
                "step": float(row["step"]),
                "time": float(row["time"]),
                "x": float(row["x"]),
                "y": float(row["y"]),
                "z": float(row["z"]),
            }
        )

    if not rows:
        raise ValueError("No snapshot rows found for selected particle. Check --snapshots and --particle-id.")

    out = pd.DataFrame(rows).sort_values(["time", "step"]).reset_index(drop=True)

    if len(out) >= 2:
        jump_x = out["x"].diff().abs().max()
        jump_y = out["y"].diff().abs().max()
        if jump_x > 1e-3 or jump_y > 1e-3:
            raise ValueError(
                "Detected large x/y trajectory jumps across snapshots. "
                "This usually means snapshots from different runs are being mixed. "
                "Run the simulator into an isolated outdir and pass --snapshots "
                "for that directory (e.g., results/freefall_case/snapshot_step_*.csv)."
            )

    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--snapshots", default="results/snapshot_step_*.csv")
    parser.add_argument("--particle-id", type=int, default=0)
    parser.add_argument(
        "--z0",
        type=float,
        default=None,
        help="Initial z position for analytical freefall. If omitted, uses first recorded z.",
    )
    parser.add_argument("--vz0", type=float, default=0.0, help="Initial z velocity for analytical freefall")
    parser.add_argument("--g", type=float, default=9.81, help="Positive gravitational acceleration magnitude")
    parser.add_argument("--out_trajectory", default="results/freefall_trajectory.png")
    parser.add_argument("--out_compare", default="results/freefall_numerical_vs_analytical.png")
    parser.add_argument("--out_error", default="results/freefall_error_vs_time.png")
    args = parser.parse_args()

    traj = read_trajectory_from_snapshots(args.snapshots, args.particle_id)
    t = traj["time"]
    z_num = traj["z"]
    t_rel = t - float(t.iloc[0])
    z0 = float(z_num.iloc[0]) if args.z0 is None else args.z0
    z_ana = z0 + args.vz0 * t_rel - 0.5 * args.g * (t_rel ** 2)
    z_err = (z_num - z_ana).abs()

    plt.figure(figsize=(7, 4))
    plt.plot(t, traj["x"], label="x(t)")
    plt.plot(t, traj["y"], label="y(t)")
    plt.plot(t, traj["z"], label="z(t)")
    plt.xlabel("time [s]")
    plt.ylabel("position [m]")
    plt.title("Free-fall particle trajectory")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.minorticks_on()
    plt.legend()
    plt.tight_layout()
    plt.savefig(args.out_trajectory, dpi=900)

    plt.figure(figsize=(7, 4))
    plt.plot(t, z_num, "o-", ms=3, label="numerical z(t)")
    plt.plot(t, z_ana, "k--", label="analytical z(t)")
    plt.xlabel("time [s]")
    plt.ylabel("z [m]")
    plt.title("Free-fall: numerical vs analytical")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.minorticks_on()
    plt.legend()
    plt.tight_layout()
    plt.savefig(args.out_compare, dpi=900)

    plt.figure(figsize=(7, 4))
    plt.plot(t, z_err, "o-", ms=3)
    plt.yscale("log")
    plt.xlabel("time [s]")
    plt.ylabel("Absolute error [m]")
    plt.title("Free-fall absolute error vs time")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.tight_layout()
    plt.savefig(args.out_error, dpi=900)


if __name__ == "__main__":
    main()
