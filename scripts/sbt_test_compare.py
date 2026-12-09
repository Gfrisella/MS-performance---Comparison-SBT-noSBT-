#!/usr/bin/env python3
"""SBT vs no-SBT on the SAME input chunk (2018 file 0, muons 1-100000), FairShip TRY_2026, full physics, no event filter.
  noSBT : TRY_2026_EM_noSBT_full/0_100000_1  (--balloonOnly: 0.35 mm mylar He balloon only)
  SBT   : TRY_2026_EM_SBT_test/0_100000_1    (Al walls + ribs + liquid-scintillator SBT around the same balloon)
Inputs (histograms, made on lxplus): data/sbt_test_1file/straw_v2_{SBT,noSBT}_test_file0.npz (Straw_rate_DSST_v2.py test)
and eorigin_DSST1_{SBT,noSBT}_test_file0.npz (eorigin2.py: start z of e+- tracks crossing DSST1).
One file only: rates dominated by a few heavy-weight muons (768.75, 326.16) -> indicative only. Per 4e13 PoT.
Outputs: plots/sbt_test_origin_z.png, plots/sbt_test_straw_vs_y.png, results/sbt_test_table.md"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
D = f'{H}/data/sbt_test_1file'
F = 411947589 / 1e5 * 0.8          # one file, per 4e13
NACT = np.array([301, 316, 316, 301])
S = {'noSBT': ('no SBT (mylar balloon only)', '#1f77b4'), 'SBT': ('with SBT (Al walls + LS)', '#d62728')}
fmt = lambda v: f'{v / 1e6:.3g} MHz' if v >= 1e6 else (f'{v / 1e3:.3g} kHz' if v >= 1e3 else f'{v:.3g} Hz')
CH = ['mu_in', 'e', 'mu_sec', 'pi', 'p', 'K', 'other']
R = {}
for s in S:
    d = np.load(f'{D}/straw_v2_{s}_test_file0.npz')
    r = {k: d[k] * F for k in CH + [c + '_p1' for c in CH]}
    r['all'] = sum(r[k] for k in CH)
    r['had_p1'] = r['pi_p1'] + r['p_p1'] + r['K_p1'] + r['other_p1']
    R[s] = r
per_straw = lambda r, k, st: (r[k][st].sum(axis=-1) / NACT[:, None]).mean()

rows = [('all', 'all charged'), ('e', 'e±'), ('had_p1', 'hadrons p>1 GeV/c'), ('mu_in', 'μ± initial sample')]
md = ['# SBT vs no SBT, same input chunk (1 file, indicative), mean rate per straw, per 4e13 PoT', '',
      '| class | sample | DSST1 | DSST2 | DSST3 | DSST4 |', '|---|---|---|---|---|---|']
for k, lab in rows:
    for s in S:
        md.append(f'| {lab} | {s} | ' + ' | '.join(fmt(per_straw(R[s], k, st)) for st in range(4)) + ' |')

# origin z of e+- reaching DSST1
E = [-1e9, 3218, 3327, 8327, 8400, 1e9]
NAMES = ['shield (z < 32.2 m)', '32.2-33.3 m', 'along vessel (33.3-83.3 m)', 'vessel end - DSST1 (83.3-84.0 m)', 'in DSST1 (> 84.0 m)']
O = {s: np.load(f'{D}/eorigin_DSST1_{s}_test_file0.npz') for s in S}
md += ['', '## Start z of the e± tracks crossing DSST1 (weighted fraction, MC tracks in brackets)', '',
       '| region | ' + ' | '.join(S) + ' |', '|---|---|---|']
fr = {}
for s in S:
    h, _ = np.histogram(O[s]['z_start'], E, weights=O[s]['w']); c, _ = np.histogram(O[s]['z_start'], E)
    fr[s] = (h / h.sum() * 100, c)
for i, n in enumerate(NAMES):
    md.append(f'| {n} | ' + ' | '.join(f'{fr[s][0][i]:.1f} % ({fr[s][1][i]})' for s in S) + ' |')
md += ['', '| e± crossing DSST1 (rate, one layer) | ' + ' | '.join(fmt(O[s]['w'].sum() * F) for s in S) + ' |']
open(f'{H}/results/sbt_test_table.md', 'w').write('\n'.join(md) + '\n')
print('\n'.join(md))

plt.rcParams.update({'font.size': 15})
fig, ax = plt.subplots(figsize=(13, 6.5))
bins = np.arange(0, 86, 1.0)
for s, (lab, c) in S.items():
    z = O[s]['z_start'] / 100
    ax.hist(z, bins, weights=O[s]['w'] * F, histtype='step', lw=2.2, color=c,
            label=f'{lab}: {fmt(O[s]["w"].sum() * F)} at DSST1, {len(z)} MC tracks')
ax.axvspan(2.14, 32.18, color='0.85', zorder=0); ax.text(17, 0.6, 'muon shield', transform=ax.get_xaxis_transform(), ha='center')
ax.axvspan(33.27, 83.27, color='#e8f1fa', zorder=0); ax.text(58, 0.6, 'decay vessel', transform=ax.get_xaxis_transform(), ha='center')
ax.axvline(84.0, color='k', ls='--', lw=1); ax.text(84.3, 0.9, 'DSST1', transform=ax.get_xaxis_transform(), rotation=90, va='top')
ax.set_yscale('log'); ax.set_xlim(0, 86)
ax.set_xlabel('start z of the $e^\\pm$ track (FairShip z) [m]'); ax.set_ylabel('rate at DSST1 per 1 m bin [Hz / 4e13]')
ax.set_title('Where the $e^\\pm$ crossing DSST1 are produced (same input file)', fontsize=15)
ax.legend(loc='upper left', fontsize=12.5)
fig.tight_layout(); fig.savefig(f'{H}/plots/sbt_test_origin_z.png', dpi=130)

s_ = np.arange(330); y = 3.01 - 0.02 * s_; act = (s_ >= 1) & (s_ <= 301)
fig, axs = plt.subplots(2, 2, figsize=(14, 9.5), sharex=True, sharey=True)
for st, ax in enumerate(axs.flat):
    for s, (lab, c) in S.items():
        for k, ls in (('all', '-'), ('had_p1', ':')):
            h = R[s][k][st][[0, 3]].reshape(4, -1).mean(axis=0)
            ax.stairs(np.where(act & (h > 0), h, np.nan)[::-1], np.append(y + 0.01, y[-1] - 0.01)[::-1], color=c, ls=ls,
                      lw=1.6, label=(lab + (', all charged' if k == 'all' else ', hadrons p>1')) if st == 0 else None)
    ax.text(0.03, 0.96, f'DSST{st + 1}: ' + ', '.join(f'{s} {fmt(per_straw(R[s], "all", st))}' for s in S) + ' /straw',
            transform=ax.transAxes, va='top', fontsize=12)
    ax.set_yscale('log'); ax.grid(alpha=0.3)
for ax in axs[1]: ax.set_xlabel('y of the straw [m]')
for ax in axs[:, 0]: ax.set_ylabel('rate per straw [Hz / 4e13]')
axs[0, 0].set_ylim(10, 3e6)
fig.legend(loc='lower center', ncol=2, fontsize=12, frameon=False); fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(f'{H}/plots/sbt_test_straw_vs_y.png', dpi=120)
