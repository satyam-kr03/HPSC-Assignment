# HPSC 2026 Assignment 1 — 3D DEM Simulator

Instructions for Setup and Running

## Requirements

- C++ compiler with OpenMP support
- `make`
- Python 3 (optional, only for plotting)

## Build

```bash
make serial
make parallel
make tests
```

## Run

Serial:

```bash
./build/dem_serial --N 1000 --dt 1e-5 --t_end 0.02 --output_freq 200 --outdir results
```

Parallel:

```bash
./build/dem_parallel --parallel --threads 8 --N 5000 --dt 1e-5 --t_end 0.01 --outdir results
```

## Verify

```bash
make tests
```

## Output Files

- `results/timeseries.csv`
- `results/contact_profile.csv`
- `results/snapshot_step_*.csv`

## Optional Plotting

```bash
pip install pandas matplotlib
python scripts/plot_energy.py --csv results/timeseries.csv --out results/energy.png
```
