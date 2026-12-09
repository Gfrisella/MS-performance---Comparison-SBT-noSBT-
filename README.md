# MS performance at the tracking stations — SBT vs no SBT

Muons and secondaries in the four downstream straw stations (DSST1–4) of SHiP, from FairShip full-physics simulations
of the TRY_2026 muon shield, with the decay vessel as a bare mylar balloon (no SBT) and with the full vessel + SBT.
Straw occupancy per station and per particle type, good tracks, and the charged secondaries at DSST1
(composition, production point, maps, spectra). **All rates in Hz per 4e13 PoT spill.**

Status (2026-12-09): no-SBT results complete; the full SBT production (4160 jobs) is running, the SBT section of the
deck is a one-file preview.

## Layout
| path | content |
|---|---|
| `presentation/` | bt_beamer deck, `main.tex` → `main.pdf` (`cd presentation && latexmk main.tex`, LuaLaTeX); figures from `../plots` |
| `plots/` | all figures (made by the scripts below) |
| `results/` | tables in markdown/json |
| `data/` | **processed histograms only** (small); raw data locations in [`data/README.md`](data/README.md) |
| `scripts/*.py` | plots/tables from `data/` (run from anywhere, Python 3 + numpy, matplotlib, scipy) |
| `scripts/make_histos/` | reduction raw → `data/` histograms (needs the raw files on the UZH farm) |
| `scripts/lxplus/` | FairShip-side extractors and condor setup run on lxplus |

## Reproduce
```
python3 scripts/unbiased.py          # occupancy DSST1-4 (no SBT): plots/unbiased_*.png, results/unbiased_table.md
python3 scripts/deck_plots.py        # layout, initial sample, DSST1 secondaries: plots/*.png, results/dsst1_secondaries_table.md
python3 scripts/sbt_test_compare.py  # SBT vs no SBT on one input file: plots/sbt_test_*.png, results/sbt_test_table.md
python3 scripts/analyse.py           # backup: SST1-filtered SBT sample vs no SBT: plots/straw_vs_y_*.png, station_summary.png
cd presentation && latexmk main.tex
```

## Framework and samples
- FairShip, branch `feat/vessel-balloon-only` (HEAD 78cc91ea), muon shield `TRY_2026`, helium vessel z = 33.27–83.27 m,
  DSST1/2/3/4 at z = 84.0 / 86.0 / 93.0 / 95.0 m, magnet 88.1–91.4 m, timing detector 96.1 m (FairShip frame).
- Input: 2018 FairShip muon background (67 files, 6.602e10 PoT, `--MuonBack`), 4160 jobs × 1e5 muons = 411,947,589 muons.
  Rate = Σ w_MCTrack × 411947589 / (n_files × 1e5) × 0.8.

| sample | vessel | options | status |
|---|---|---|---|
| `TRY_2026_EM_noSBT_full` | 0.35 mm mylar balloon only | `--MuonBack --shieldName TRY_2026 --balloonOnly` | done, main result |
| `TRY_2026_EM_SBT_test` | balloon + Al walls + LS SBT | `--MuonBack --shieldName TRY_2026` | 1 job, preview |
| `TRY_2026_EM_SBT_full` | balloon + Al walls + LS SBT | same as test | running (condor 21208171) |
| `TRY_2026_EM_SST1_origin` | balloon + Al walls + LS SBT | `--MuonBackSSTOnly --MuonBackFromOrigin` | biased (only events with a μ at SST1), backup |

## Definitions
- Straw hit = one (track, straw) pair per event (`strawtubesPoint`). Rate per straw = rate through one layer / active
  straws (301 or 316), mean of the 8 layers (4 views × 2). Charged classes: e±, π±, p, K±, other, μ± of the initial
  sample (|pdg| 13, process Transportation), secondary μ±; each also with p > 1 GeV/c. Neutral points apart.
- Good track = p > 1 GeV/c + crosses all 4 straw stations + FairShip timing-detector hit.

## Key numbers (no SBT, per 4e13)
- Per straw: DSST1 193 kHz (max 252), DSST2 122 kHz, DSST3 4.96 kHz, DSST4 5.25 kHz; 99.5 % soft e± (≈10 MeV/c).
- p > 1 GeV/c per straw: 236 / 196 / 134 / 158 Hz (p, π). Initial-sample μ ≈ 20 kHz per station (≈65 Hz per straw).
- Good tracks: 22.2 kHz = 5.3 kHz initial-sample μ + 16.9 kHz secondaries (MS7 7.1, cavern walls 5.5, cavern air 3.5).
- One-file SBT preview: per straw DSST1 167 → 35 kHz, DSST2 105 → 3.4 kHz; the e± from the cavern/shield are absorbed
  by the vessel walls + SBT (41 vs 611 MC e± at DSST1).

## Caveats
- Muon and hadron per-straw maxima are limited by MC statistics (weights 326 / 769 Hz); DSST4 initial-μ value is a fluctuation.
- Good tracks and production points come from a separate extraction at the DSST1 scoring plane (3086 of the 4160 files).
- The one-file SBT preview is dominated by a few heavy-weight muons: indicative only.

## Log
- 2026-12-08 straw job v2 (particle classes, spectra) on noSBT_full (condor 21202016) and SST1_origin (21202017).
- 2026-12-09 flags verified on all 4160 jobs of both samples: only SST1_origin is filtered. SBT test job 21207775 OK
  (4.3 h, 7723 events); full SBT production 21208171 submitted. e± origin check; full deck; GitHub repo.
