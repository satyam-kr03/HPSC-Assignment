import argparse

import matplotlib.pyplot as plt
import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", required=True, help="Snapshot CSV file, e.g. results/snapshot_step_100.csv")
    parser.add_argument("--plane", choices=["xy", "xz", "yz"], default="xz")
    parser.add_argument("--out", default="results/snapshot.png")
    parser.add_argument("--point-size", type=float, default=8.0)
    args = parser.parse_args()

    df = pd.read_csv(args.csv)
    axis_map = {"xy": ("x", "y"), "xz": ("x", "z"), "yz": ("y", "z")}
    ax1, ax2 = axis_map[args.plane]

    if ax1 not in df.columns or ax2 not in df.columns:
        raise ValueError(f"Input CSV must contain columns '{ax1}' and '{ax2}'")

    plt.figure(figsize=(6, 6))
    plt.scatter(df[ax1], df[ax2], s=args.point_size)
    plt.xlabel(f"{ax1} [m]")
    plt.ylabel(f"{ax2} [m]")
    plt.title(f"Particle configuration snapshot ({args.plane} plane)")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.minorticks_on()
    plt.gca().set_aspect("equal", adjustable="box")
    plt.tight_layout()
    plt.savefig(args.out, dpi=900)


if __name__ == "__main__":
    main()
import argparse

import matplotlib.pyplot as plt
import pandas as pd


def set_axes_equal(ax):
    x_limits = ax.get_xlim3d()
    y_limits = ax.get_ylim3d()
    z_limits = ax.get_zlim3d()

    x_range = abs(x_limits[1] - x_limits[0])
    y_range = abs(y_limits[1] - y_limits[0])
    z_range = abs(z_limits[1] - z_limits[0])
    max_range = max(x_range, y_range, z_range)

    x_mid = sum(x_limits) * 0.5
    y_mid = sum(y_limits) * 0.5
    z_mid = sum(z_limits) * 0.5

    half = 0.5 * max_range
    ax.set_xlim3d([x_mid - half, x_mid + half])
    ax.set_ylim3d([y_mid - half, y_mid + half])
    ax.set_zlim3d([z_mid - half, z_mid + half])


def main():
    parser = argparse.ArgumentParser(description="Plot 3D particle configuration from one snapshot CSV")
    parser.add_argument("--csv", required=True, help="Path to snapshot_step_*.csv")
    parser.add_argument("--out", default="results/snapshot.png")
    parser.add_argument("--size", type=float, default=12.0, help="Marker size")
    args = parser.parse_args()

    df = pd.read_csv(args.csv)
    required = {"x", "y", "z"}
    if not required.issubset(df.columns):
        raise ValueError(f"CSV must contain columns {required}")

    fig = plt.figure(figsize=(6, 5))
    ax = fig.add_subplot(111, projection="3d")
    ax.scatter(df["x"], df["y"], df["z"], s=args.size)

    ax.set_xlabel("x [m]")
    ax.set_ylabel("y [m]")
    ax.set_zlabel("z [m]")
    ax.set_title("Particle configuration snapshot")
    ax.grid(True)
    set_axes_equal(ax)
    plt.tight_layout()
    plt.savefig(args.out, dpi=900)


if __name__ == "__main__":
    main()
