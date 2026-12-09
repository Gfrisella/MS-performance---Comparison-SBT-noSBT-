#!/usr/bin/env python3
"""Reduce the raw DSST1 track lists of FairShip TRY_2026_EM_noSBT_full to small histograms (run on the UZH farm, where
the raw files are; not needed to make the plots). All rates in Hz per 4e13 PoT spill; *_w2 = sum of squared rates.

Inputs (raw, not in the repo; see data/README.md):
  R/data/origin_sst_noSBT_merged.pkl  every track crossing the DSST1 scoring plane (z_FS 83.71, |x|<2, |y|<3),
                                      3086 files (origin extraction, cluster 21080523), with production point/volume/material
  R/results/secondaries_good.npz      n of straw stations crossed + timing-detector hit for the p>1 secondaries
  R/results/mu_sst_nst.npz            same for the initial-sample muons (p>1)
  R/data/sec_charged_DSST1.npz        charged secondaries at DSST1, 4160 files (x, y, p, pdg, w) -> x-y maps, spectra
  R/data/input_mu_DSST1.npz           initial-sample muons at DSST1, 4160 files
  (R = /disk/gfs_lhcb/gfrise/Study_on_Veto_System/FairShip_TRY2026_EM_SST1/comparison_noSBT)
Secondary = charged e, mu, pi, p, K, pz > 0, not the initial-sample muon (process != Transportation).
Good track = p > 1 GeV/c + crosses all 4 straw stations + FairShip timing-detector hit.
Output: data/dsst1_secondaries_hist.npz"""
import os
import pickle
import numpy as np

R = '/disk/gfs_lhcb/gfrise/Study_on_Veto_System/FairShip_TRY2026_EM_SST1/comparison_noSBT'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'dsst1_secondaries_hist.npz')
N_TOT, SP = 411947589, 0.8          # muons in the 2018 sample; 4e13 / 5e13
H = {}

# ---------------------------------------------------------------- origin sample (3086 files)
O = {k: np.asarray(v) for k, v in pickle.load(open(f'{R}/data/origin_sst_noSBT_merged.pkl', 'rb')).items()
     if k not in ('n_files', 'n_files_from_restarts', 'cluster')}
w = O['w'].astype(float) * N_TOT / (3086 * 1e5) * SP
a = np.abs(O['pdg'].astype(int))
P = np.stack([O['px'], O['py'], O['pz']], 1).astype(float); p = np.linalg.norm(P, axis=1); pt = np.hypot(P[:, 0], P[:, 1])
inmu = (O['proc'] == 'Transportation') & (a == 13) & (P[:, 2] > 0)
sec = (P[:, 2] > 0) & (O['proc'] != 'Transportation') & np.isin(a, [11, 13, 211, 2212, 321])
nst = np.full(len(w), -1, np.int8); td = O['td'].astype(bool)
G = np.load(f'{R}/results/secondaries_good.npz'); nst[G['idx']] = G['nst']
M = np.load(f'{R}/results/mu_sst_nst.npz'); nst[M['idx']] = M['nst']
good = (p > 1) & td & (nst == 4)
mat, vol = O['mat0'], O['vol0']
ORG = ['MS7', 'MS4-MS6', 'Cavern walls', 'Cavern air', 'Decay vessel', 'other']
org = np.full(len(w), 5, np.int8)
org[(mat == 'iron') & (vol == 'Magn7')] = 0; org[(mat == 'iron') & (vol != 'Magn7')] = 1
org[mat == 'Concrete'] = 2; org[mat == 'air'] = 3; org[np.isin(mat, ['helium', 'mylar_linerHe'])] = 4
SPEC = [11, 13, 211, 2212, 321]
CUTS = {'all': np.ones(len(w), bool), 'p1': p > 1, 'good': good}
for c, m in CUTS.items():
    T = np.zeros((len(ORG), len(SPEC))); T2 = np.zeros_like(T)
    for i in range(len(ORG)):
        for j, s in enumerate(SPEC):
            k = sec & m & (org == i) & (a == s)
            T[i, j] = w[k].sum(); T2[i, j] = (w[k] ** 2).sum()
    H[f'table_{c}'] = T; H[f'table_{c}_w2'] = T2
    k = inmu & m
    H[f'inmu_{c}'] = w[k].sum(); H[f'inmu_{c}_w2'] = (w[k] ** 2).sum(); H[f'inmu_{c}_mc'] = k.sum()
    H[f'table_{c}_mc'] = np.array([[(sec & m & (org == i) & (a == s)).sum() for s in SPEC] for i in range(len(ORG))])
H['origins'] = np.array(ORG); H['species'] = np.array(SPEC)
# production z per origin (p>1 and good), 1 m bins
zb = np.arange(0, 87, 1.0); H['z_bins'] = zb
z0 = O['z0'].astype(float)
for c in ('p1', 'good'):
    H[f'z0_{c}'] = np.array([np.histogram(z0[sec & CUTS[c] & (org == i)], zb, weights=w[sec & CUTS[c] & (org == i)])[0]
                             for i in range(len(ORG))])
# production point maps (p>1): z-x and z-y, 0.5 m bins
bz, bx, by = np.arange(0, 86.5, 0.5), np.arange(-6, 12.51, 0.5), np.arange(-4.5, 11.01, 0.5)
H['map_z'], H['map_x'], H['map_y'] = bz, bx, by
k = sec & (p > 1)
H['map_zx'] = np.array([np.histogram2d(z0[k & (org == i)], O['x0'][k & (org == i)].astype(float), [bz, bx], weights=w[k & (org == i)])[0] for i in range(len(ORG))])
H['map_zy'] = np.array([np.histogram2d(z0[k & (org == i)], O['y0'][k & (org == i)].astype(float), [bz, by], weights=w[k & (org == i)])[0] for i in range(len(ORG))])
# p - pT of the non-muon secondaries (all momenta)
bp, bt = np.logspace(-3, np.log10(50), 61), np.logspace(-4, 1, 61)
k = sec & (a != 13) & (pt > 0)
H['ppt_p'], H['ppt_pt'] = bp, bt
H['ppt'] = np.histogram2d(p[k], pt[k], [bp, bt], weights=w[k])[0]
del O

# ---------------------------------------------------------------- full sample (4160 files): x-y maps and spectra
for name, f in (('sec', 'sec_charged_DSST1.npz'), ('inmu', 'input_mu_DSST1.npz')):
    d = np.load(f'{R}/data/{f}')
    F = N_TOT / (int(d['n_files']) * 1e5) * SP
    x, y = d['x'].astype(float), d['y'].astype(float)
    pp = np.sqrt(d['px'].astype(float) ** 2 + d['py'].astype(float) ** 2 + d['pz'].astype(float) ** 2)
    ww = d['w'].astype(float) * F; pd = np.abs(d['pdg'].astype(int))
    m = (d['pz'] > 0) & (np.abs(x) < 2) & (np.abs(y) < 3)
    xe, ye = np.arange(-2, 2.001, 0.05), np.arange(-3, 3.001, 0.05)
    H['xy_x'], H['xy_y'] = xe, ye
    H[f'xy_{name}_all'] = np.histogram2d(x[m], y[m], [xe, ye], weights=ww[m])[0]
    H[f'xy_{name}_p1'] = np.histogram2d(x[m & (pp > 1)], y[m & (pp > 1)], [xe, ye], weights=ww[m & (pp > 1)])[0]
    H[f'xy_{name}_all_mc'] = m.sum()
    pb = np.logspace(-4, np.log10(500), 115); H['p_bins'] = pb
    if name == 'sec':
        for s in SPEC:
            k = m & (pd == s)
            H[f'p_sec_{s}'] = np.histogram(pp[k], pb, weights=ww[k])[0]
            H[f'p_sec_{s}_w2'] = np.histogram(pp[k], pb, weights=ww[k] ** 2)[0]
    else:
        H['p_inmu'] = np.histogram(pp[m], pb, weights=ww[m])[0]
        H['p_inmu_w2'] = np.histogram(pp[m], pb, weights=ww[m] ** 2)[0]
H['units'] = 'Hz per 4e13 PoT'
np.savez_compressed(OUT, **H)
print('saved', OUT, os.path.getsize(OUT) / 1e6, 'MB')
for c in CUTS:
    print(c, 'sec total', H[f'table_{c}'].sum() / 1e3, 'kHz', ' input mu', H[f'inmu_{c}'] / 1e3, 'kHz')
