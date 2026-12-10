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

### 2026-12-10 — intermediate SBT_full look
- SBT_full at 10:05: 1012/4160 jobs done (all exit 0), 205 running, 2945 idle; ETA ~13 Dec.
- Straw v2 on the 1012 finished SBT_full files (cluster 21215868) and on the SAME 1012 job folders of noSBT_full (cluster 21215869), 50 jobs each, `scripts/lxplus/setup_condor_straw_v2_partial.sh` (TAG=partial1).
- Parts: `Output_data_condor/Analysis_TRY_2026_EM_{SBT,noSBT}_full/partial1/parts`, merged npz one level up.
- 14:35: after 4.5 h all 100 straw jobs still idle (own SBT production uses the user share); condor_prio -p 10 put them ahead of own idle production jobs. Watcher up to 10 h.
- 15:15 both clusters done (100/100 parts), merged → `data/partial1/straw_v2_{SBT,noSBT}_partial1.npz` (2.6 MB each).
  `scripts/sbt_partial_compare.py` → `results/sbt_partial_table.md`, `plots/sbt_partial_straw_vs_y.png`, `plots/sbt_partial_spectra.png`.
  Mean per straw, per 4e13, noSBT → SBT: DSST1 198 → 14.6 kHz (×0.07), DSST2 120 → 9.8 kHz (×0.08), DSST3 4.9 → 1.4 kHz (×0.29),
  DSST4 5.3 → 2.5 kHz (×0.47). e± drive it; hadrons p>1 ×0.55–0.66; matched noSBT subset reproduces the full noSBT (198 vs 198 kHz).
- 16:30 filter check (`scripts/lxplus/check_downstream_reach.py`, input chunk 0_100000_1, same 1e5 muons in each sample):
  | | SBT_full | old SST1-filtered | noSBT_full |
  |---|---|---|---|
  | events stored | 7661 | 822 | 4479 |
  | straw hit in DSST1 | 53 | 47 | 545 |
  | straw hits, none in DSST1 | 24 | 25 | 45 |
  | no straw hit at all | 7584 (99 %) | 750 | 3889 |
  | no detector point at all | 2732 (36 %) | 432 | 3854 |
  SBT_full keeps the 6800 events the SST1 filter removed (no straw hit, no point near DSST1) → no SST1 filter.
- 2026-12-10 old SST1-filtered SBT sample (TRY_2026_EM_SST1_origin) removed from the study: npz, analyse.py, its plots/table and the backup slide deleted. Raw files on EOS kept. Only noSBT_full and SBT_full are used.
