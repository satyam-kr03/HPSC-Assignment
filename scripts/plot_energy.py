import argparse
import pandas as pd
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", default="results/timeseries.csv")
    parser.add_argument("--out", default="results/energy.png")
    args = parser.parse_args()

    df = pd.read_csv(args.csv)
    plt.figure(figsize=(6, 4))
    plt.plot(df["time"], df["kinetic_energy"], label="KE")
    plt.xlabel("time [s]")
    plt.ylabel("kinetic energy [J]")
    plt.grid(True, which="major", linestyle="--", alpha=0.5)
    plt.grid(True, which="minor", linestyle=":", alpha=0.3)
    plt.minorticks_on()
    plt.legend()
    plt.tight_layout()
    plt.savefig(args.out, dpi=900)


if __name__ == "__main__":
    main()
