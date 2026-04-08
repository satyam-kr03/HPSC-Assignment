import argparse
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", default="results/scaling.csv")
    parser.add_argument("--out_speedup", default="results/speedup.png")
    parser.add_argument("--out_eff", default="results/efficiency.png")
    args = parser.parse_args()

    df = pd.read_csv(args.csv).sort_values("threads")
    p = df["threads"]
    speedup = df["speedup"]
    eff = df["efficiency"]

    plt.style.use("bmh")
    plt.rcParams.update(
        {
            "figure.dpi": 120,
            "savefig.dpi": 400,
            "font.size": 12,
            "axes.titlesize": 13,
            "axes.labelsize": 12,
            "legend.fontsize": 11,
            "xtick.labelsize": 11,
            "ytick.labelsize": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

    n_label = ""
    if "N" in df.columns and not df["N"].empty:
        n_label = f" (N={int(df['N'].iloc[0])})"

    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    ax.plot(p, speedup, marker="o", linewidth=2.5, markersize=7, label="measured")
    ax.plot(p, p, "k--", linewidth=2.2, label="ideal")
    ax.set_title(f"Speedup vs Threads{n_label}")
    ax.set_xlabel("threads")
    ax.set_ylabel("speedup")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlim(left=min(p) - 0.15, right=max(p) + 0.15)
    ax.set_ylim(bottom=0)
    ax.minorticks_on()
    ax.grid(True, which="major", alpha=0.35)
    ax.grid(True, which="minor", alpha=0.2, linestyle=":")
    ax.legend(frameon=True, fancybox=True)
    fig.tight_layout()
    fig.savefig(args.out_speedup, dpi=900, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    ax.plot(p, eff, marker="o", linewidth=2.5, markersize=7, label="measured")
    ax.axhline(1.0, color="black", linestyle="--", linewidth=2.0, alpha=0.8, label="ideal")
    ax.set_title(f"Efficiency vs Threads{n_label}")
    ax.set_xlabel("threads")
    ax.set_ylabel("efficiency")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlim(left=min(p) - 0.15, right=max(p) + 0.15)
    ax.set_ylim(bottom=0, top=max(1.05, float(eff.max()) + 0.08))
    ax.minorticks_on()
    ax.grid(True, which="major", alpha=0.35)
    ax.grid(True, which="minor", alpha=0.2, linestyle=":")
    ax.legend(frameon=True, fancybox=True)
    fig.tight_layout()
    fig.savefig(args.out_eff, dpi=900, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
