# EMU427 · 3D Bin Packing

**Muhammet Fazıl Kurt** · İrem Pınar · Ömer Can Kaynarca  
Heuristic Methods for Optimization · Fall 2026

We solve three-dimensional geometric bin packing on the **THPACK9** benchmark: place every box in as few identical bins as possible, without overlap.

## Methods

- **A0:** Geometric First-Fit Decreasing (FFD) baseline.
- **A1:** Simulated Annealing (SA) over item orders and rotation hints.
- **A2:** SA with bin-subset repacking of the best-so-far solution.

## Run

**Requires:** Python 3.10+; no external packages.

```bash
# Check installation and run quick tests
python --version
python -m unittest discover -s tests -v

# Run one benchmark instance with the tuned parameters
python run_single.py --case 11 --method A2 --seed 109

# Run the deterministic baseline
python run_single.py --case 11 --method A0
```

Use `py` instead of `python` on Windows if needed. Other options: `python run_single.py --help`.

New results are written to **`single_runs/`**, including a summary JSON, box-placement CSV and, for SA, a convergence-trace CSV. The program checks packing feasibility. **The original study results are never overwritten.**

## Data and results

- `thpack9.txt` — original benchmark instances.
- `results_extended/final/runs.csv` — **312 final runs** (44 A0, 134 A1, 134 A2).
- `results_extended/final/placements/` — 312 packing-coordinate CSV files.
- `results_extended/final/traces/` — 268 SA convergence traces.
- `results_extended/final/case_summary.csv` — per-case best, mean and standard deviation.
- `results_extended/tuning/`, `confirmation/`, `selected_parameters.json` — tuning evidence and tuned settings (all under `results_extended/`).
- `results_extended/manifest.json` — experiment environment and source-file hashes.

**Main 10 instances:** 04, 11, 12, 16, 22, 24, 30, 36, 40, 45 (**10 stochastic seeds each**). Another 34 eligible instances have **one seed each** and are descriptive only. Cases 18–20 are excluded because their rotation flags are missing.

**Final aggregate bin counts (sum of case means):** A0 = **743**, A1 = **704.6**, A2 = **702.1**.

## Files

| File | Purpose |
|---|---|
| `packing3d_tuned.py` | THPACK9 parser, geometric decoder, validator |
| `group_solver_tuned.py` | SA and subset-repacking algorithms |
| `run_single.py` | Single-instance reproduction |
| `run_extended.py` | Full benchmark runner (long-running; optional) |
| `tuning_config.json` | Parameter-search configuration |
| `tests/` | Regression tests |

The **original algorithm code and archived experiments are unchanged**. To reproduce the entire study in a separate folder (optional, computationally expensive):

```bash
python run_extended.py --out results_reproduction --workers 4
```

**Repository:** https://github.com/mfazilkurt-code/EMU427-3D-Bin-Packing
