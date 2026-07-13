# bic-retrieval-pipeline

A campaign driver for [ASAP](https://github.com/pcristof/asap) that runs
magnetic-field retrievals with **per-star spectral region filtering** and
**BIC-based selection of the number of magnetic components**, over any number
of stars, with resume support.

## What it does

The full campaign (`run_full_campaign.sh`) has three phases:

| Phase | What happens | Output |
|---|---|---|
| **A** | Full-grid retrieval per star: `magFields = 0..MAX_B` kG (1 kG steps), uniform filling factors. Runs the two-phase region-filter machinery (below). | `<star>/output_<star>_fullmag_v1/` |
| **B** | BIC collapse scan (`bic_scan.py`) on each Phase A result: iteratively drop the highest magnetic component, merge its filling factor down, re-evaluate lnL and BIC. | `bic_scan/{summary.csv, filling_factors.csv, bic_curve.pdf, spectra.fits}` inside each Phase A folder |
| **C** | BIC-optimal retrieval: set `magFields = 0..max_B(BIC-min)` with the matching filling factors, and re-run the retrieval from the pristine line list so region filtering is redone against the new magnetic grid. | `<star>/output_<star>_bic_optimal_v1/` |

The underlying runner (`run_with_region_filter_v2.sh`, used by Phases A
and C) is itself two-phase:

1. **Diagnostic**: a short MCMC run, then χ²/N is computed per line-list
   region; regions above a threshold (default 50) are commented out into a
   per-star `line_list_filtered.txt`.
2. **Full retrieval**: fixed-length MCMC, or convergence mode (batches of
   steps with an autocorrelation-based convergence check between batches).
   If the normalization factor moved by >20 % during the run, the retrieval
   is re-run once with the updated factor.

Each star's `config.ini` is backed up before any edit and restored
afterwards, including on failure or Ctrl-C.

## Requirements

* **ASAP** — a Python environment where `python` can import the `asap`
  package. The `dev` branch (mid-2026 or newer) is what this pipeline is
  tested against.
* Your own **model grid**, **observation templates**, and **line list** —
  this repo ships none of them.
* bash ≥ 4, Python ≥ 3.8 with numpy, astropy, matplotlib, h5py
  (all already required by ASAP).

## Setup

No installation. Clone the repo and activate your ASAP environment:

```bash
git clone https://github.com/Dionco/bic-retrieval-pipeline.git
conda activate asap   # or however you reach your ASAP python
```

### The star-directory contract

Point the scripts at a *retrievals directory* containing one folder per
star. Each star folder must contain a `config.ini` (a normal ASAP config)
whose `[PATHS]` section points at your data:

```
my_retrievals/
├── gl_410/
│   ├── config.ini          # [PATHS] pathtogrid, pathtodata, linelistfile, normfactorfile
│   └── normFactors.txt
├── ds_leo/
│   ├── config.ini
│   └── normFactors.txt
└── ...
```

Only subdirectories containing a `config.ini` are treated as stars, so a
`logs/` folder (created by the scripts) or stray directories are ignored.
The observation file is resolved by ASAP as `<pathtodata>/<star>.fits`
(or `<star>_templates.fits`), where `<star>` is the folder name.

## Usage

Every script answers `--help`. Start with a dry run:

```bash
bash run_full_campaign.sh --retrievals-dir ~/work/my_retrievals --dry-run
```

Run the full campaign (Phase A → B → C) on all stars:

```bash
bash run_full_campaign.sh --retrievals-dir ~/work/my_retrievals
```

Common variations:

```bash
# Which stars are done already? (also a good first command)
bash run_full_campaign.sh --retrievals-dir DIR --list-stars

# One star only, convergence-mode MCMC, custom batch size
bash run_full_campaign.sh --retrievals-dir DIR --star gl_410 -- \
    --phase2-mode convergence --batch-steps 5000

# Only the BIC scan + BIC-optimal retrieval (Phase A outputs already exist)
bash run_full_campaign.sh --retrievals-dir DIR --skip-phase-a

# A plain region-filtered retrieval, no BIC machinery at all
bash run_with_region_filter_v2.sh --retrievals-dir DIR --star gl_410

# Redo the BIC-optimal step for one star (after deleting its output folder)
bash run_bic_optimal.sh --retrievals-dir DIR --star gl_410
```

If you omit `--retrievals-dir`, the scripts look for `./06_retrievals` in
the current working directory.

Campaigns are **resumable**: re-launching skips stars whose Phase A output
exists and Phase B scans that already produced `summary.csv`. See
`--help` for the exact rules and how to force redos.

Options the driver doesn't recognise are forwarded to the underlying
runner (put them after `--` to be explicit): `--threshold`, `--diag-steps`,
`--batch-steps`, `--max-batches`, `--phase2-mode`.

## Files

| File | Role |
|---|---|
| `run_full_campaign.sh` | Three-phase campaign driver (start here) |
| `run_with_region_filter_v2.sh` | Two-phase filter+fit runner (Phases A and C) |
| `run_bic_optimal.sh` | Phase C wrapper: reads BIC scan, configures + runs v2 |
| `bic_scan.py` | Phase B: BIC collapse scan over a completed full run |
| `check_region_quality.py` | χ²/N per region after the diagnostic run; writes the filtered line list |
| `check_convergence.py` | Convergence check between MCMC batches (emcee / dynesty / UltraNest aware) |

## Logs

Campaign-level logs are written to `<retrievals-dir>/logs/`. Per-star ASAP
output goes to `asap_phase1.log` / `asap.log` inside each output folder;
Phase B writes `bic_scan/run.log` per star.
