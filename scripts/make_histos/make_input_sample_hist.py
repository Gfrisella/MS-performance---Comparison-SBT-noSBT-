#!/usr/bin/env python3
"""Histograms of the initial muon sample (2018 FairShip muon background, 67 files, 6.602e10 PoT), from the rebuilt
reference /disk/lhcb_data/sqasim/reference-2018-fairship-506M/reference_2018.h5 (506 M muons that reached the vetoPoint
plane behind the 2018 absorber with E > 10 GeV; see its README.txt). Weight `weight` = muons per 5e13 spill, x 0.8 -> 4e13.
Split by FairShip weight class (w_fairship): 768.75 minimum bias, 7.6875 dimuon/photon channels (boosted x100),
326.16 charm, rest (charm dimuon 3.26, beauty 9.37/0.0937, 1.0).
Output: data/input_sample_hist.npz (p at the vetoPoint plane; pT at production; x-y at the plane)."""
import os
import h5py
import numpy as np

SRC = '/disk/lhcb_data/sqasim/reference-2018-fairship-506M/reference_2018.h5'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'input_sample_hist.npz')
CL = [('minimum bias (w 768.75)', 768.75), ('dimuon/photon, boosted (w 7.6875)', 7.6875), ('charm (w 326.16)', 326.16)]
pb = np.logspace(1, np.log10(400), 61); tb = np.linspace(0, 6, 61); xb = np.linspace(-3, 3, 61)
H = {'p_bins': pb, 'pt_bins': tb, 'xy_bins': xb, 'classes': np.array([c[0] for c in CL] + ['other'])}
hp = np.zeros((4, 60)); hp2 = np.zeros((4, 60)); ht = np.zeros((4, 60)); n = np.zeros(4); s = np.zeros(4); hxy = np.zeros((60, 60))
with h5py.File(SRC, 'r') as f:
    N = f['weight'].shape[0]; C = 20_000_000
    for i0 in range(0, N, C):
        sl = slice(i0, min(N, i0 + C))
        wf = f['w_fairship'][sl]; w = f['weight'][sl].astype(np.float64) * 0.8
        p = f['p_plane'][sl]; pt = np.hypot(f['px'][sl], f['py'][sl])
        k = np.full(len(w), 3, np.int8)
        for j, (_, v) in enumerate(CL):
            k[np.isclose(wf, v, rtol=1e-4)] = j
        for j in range(4):
            m = k == j
            hp[j] += np.histogram(p[m], pb, weights=w[m])[0]; hp2[j] += np.histogram(p[m], pb, weights=w[m] ** 2)[0]
            ht[j] += np.histogram(pt[m], tb, weights=w[m])[0]; n[j] += m.sum(); s[j] += w[m].sum()
        hxy += np.histogram2d(f['x_plane'][sl], f['y_plane'][sl], [xb, xb], weights=w)[0]
        print(f'{sl.stop / N * 100:.0f} %', flush=True)
H.update(p=hp, p_w2=hp2, pt=ht, n_mc=n, rate=s, xy=hxy, units='Hz per 4e13 PoT', n_muons=N)
np.savez_compressed(OUT, **H)
for c, a, b in zip(H['classes'], n, s):
    print(f'{c:38s} {int(a):11d} MC  {b / 1e9:.3f} GHz')
print('total', s.sum() / 1e9, 'GHz per 4e13')
