# data/ — processed histograms

Everything here is small, already-reduced histograms (rates in Hz per 4e13 PoT unless stated). The raw FairShip output
and the large track lists are NOT in the repository; their locations are listed below.

| file | content | made by | from (raw) |
|---|---|---|---|
| `straw_v2_noSBT.npz` | per-straw maps `[station 4, view 4, layer 2, straw 330]` per particle class (+ `_p1`, `_w2`), momentum spectra per station (`spec_*`, bins `pbins`); **raw Σw, multiply by 411947589/(n_files·1e5)·0.8** | `scripts/lxplus/Straw_rate_DSST_v2.py` (condor 21202016, 4160 files) | `/eos/user/g/gfrisell/MS/TRY_2026_EM_noSBT_full` (lxplus) |
| `straw_v2_SBT_SST1filtered.npz` | same, SBT sample with `--MuonBackSSTOnly` (biased, backup) | same (condor 21202017) | `/eos/user/g/gfrisell/MS/Simulation_Results/TRY_2026_EM_SST1_origin` |
| `sbt_test_1file/straw_v2_{SBT,noSBT}_test_file0.npz` | same, one input chunk (2018 file 0, muons 1–1e5), SBT vs no SBT; n_files = 1 | `Straw_rate_DSST_v2.py test` | `/eos/user/g/gfrisell/MS/TRY_2026_EM_SBT_test/0_100000_1`, `.../TRY_2026_EM_noSBT_full/0_100000_1` |
| `sbt_test_1file/eorigin_DSST1_{SBT,noSBT}_test_file0.npz` | start z, hit z and event weight (raw w) of every e± track crossing DSST1 | `scripts/lxplus/eorigin2.py` | same two files |
| `dsst1_secondaries_hist.npz` | DSST1 secondaries: tables origin × species for all / p>1 / good, initial μ, production-z and production-point maps, p–pT, x–y maps (5 cm), p spectra | `scripts/make_histos/make_dsst1_secondaries_hist.py` | see below |
| `input_sample_hist.npz` | initial muon sample: p at the start plane, pT at production, x–y, per weight class | `scripts/make_histos/make_input_sample_hist.py` | `/disk/lhcb_data/sqasim/reference-2018-fairship-506M/reference_2018.h5` (UZH farm, 33 GB) |

Raw inputs of `dsst1_secondaries_hist.npz` (UZH farm,
`/disk/gfs_lhcb/gfrise/Study_on_Veto_System/FairShip_TRY2026_EM_SST1/comparison_noSBT/`):
- `data/origin_sst_noSBT_merged.pkl` (1.0 GB): every track crossing the DSST1 scoring plane (z_FS 83.71 m, |x|<2, |y|<3),
  with production point/volume/material, TD hit; 3086 files of noSBT_full (lxplus condor 21080523, parts in `data/origin_parts`).
- `results/secondaries_good.npz`, `results/mu_sst_nst.npz`: number of straw stations crossed (field-map propagation).
- `data/sec_charged_DSST1.npz` (67 MB) and `data/input_mu_DSST1.npz`: charged secondaries and initial muons at DSST1, 4160 files.

FairShip output on EOS (lxplus): `/eos/user/g/gfrisell/MS/<sample>/<file>_<nevts>_<firstev>/sim_*.root` (+ `geo_*.root`,
`simRunCommand.txt`). Merged straw outputs also in
`/eos/user/g/gfrisell/Muon_Shield_Analyzer/Output_data_condor/Analysis_<sample>/straw_rate_DSST_v2.npz`.
