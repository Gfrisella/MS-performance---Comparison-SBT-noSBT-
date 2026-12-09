#!/usr/bin/env python3
"""Unbiased straw occupancy in DSST1-4 from FairShip TRY_2026_EM_noSBT_full (balloon-only vessel, full physics, no event
filter; 4160 files = 4.16e8 muons of the 2018 sample). Per 4e13 PoT spill. Input data/straw_v2_noSBT.npz.
Classes: e+-, pi+-, p, K+-/other, mu of the initial sample, secondary mu; each also p > 1 GeV/c; neutral (gamma, n) apart.
Outputs: plots/unbiased_straw_vs_y.png, plots/unbiased_spectra.png, results/unbiased_table.md"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
d = np.load(f'{H}/data/straw_v2_noSBT.npz')
F = 411947589 / (int(d['n_files']) * 1e5) * 0.8
NACT = np.array([301, 316, 316, 301])
fmt = lambda v: f'{v / 1e6:.3g} MHz' if v >= 1e6 else (f'{v / 1e3:.3g} kHz' if v >= 1e3 else f'{v:.3g} Hz')
CH = ['mu_in', 'e', 'mu_sec', 'pi', 'p', 'K', 'other']
R = {k: d[k] * F for k in d.files if k not in ('n_files', 'n_events', 'pbins') and not k.startswith('spec')}
R['all'] = sum(R[k] for k in CH); R['all_p1'] = sum(R[k + '_p1'] for k in CH)
R['Kother'] = R['K'] + R['other']; R['Kother_p1'] = R['K_p1'] + R['other_p1']
R['all_w2'] = sum(R[k + '_w2'] for k in CH) * F
for k in ('K', 'other'):
    pass


def st_rate(k, st):
    lay = R[k][st].sum(axis=-1)
    return lay.mean(), (lay / NACT[:, None]).mean(), (R[k][st] / 1).max()


ROWS = [('all', 'all charged'), ('e', 'e±'), ('pi', 'π±'), ('p', 'p'), ('Kother', 'K± + other'),
        ('mu_in', 'μ± initial sample'), ('mu_sec', 'μ± secondary'), ('neutral', 'neutral (γ, n), apart')]
md = ['# Unbiased straw occupancy (FairShip TRY_2026_EM_noSBT_full), per 4e13 PoT', '',
      'Station = rate through one straw layer (mean of 8 layers). Per straw = mean over the active straws.', '',
      '| class | DSST1 per straw | DSST2 | DSST3 | DSST4 | DSST1 p>1 per straw | DSST2 p>1 | DSST3 p>1 | DSST4 p>1 |',
      '|---|---|---|---|---|---|---|---|---|']
for k, lab in ROWS:
    a = [fmt(st_rate(k, st)[1]) for st in range(4)]
    b = [fmt(st_rate(k + '_p1', st)[1]) if k != 'neutral' else '–' for st in range(4)]
    md.append(f'| {lab} | ' + ' | '.join(a + b) + ' |')
md += ['', '| station totals (one layer) | DSST1 | DSST2 | DSST3 | DSST4 |', '|---|---|---|---|---|']
for k, lab in ROWS:
    md.append(f'| {lab} | ' + ' | '.join(fmt(st_rate(k, st)[0]) for st in range(4)) + ' |')
md += ['', '| max per straw (8 layers), all charged | ' + ' | '.join(fmt(st_rate('all', st)[2]) for st in range(4)) + ' |']
open(f'{H}/results/unbiased_table.md', 'w').write('\n'.join(md) + '\n')
print('\n'.join(md))

plt.rcParams.update({'font.size': 15})
s = np.arange(330); y = 3.01 - 0.02 * s; act = (s >= 1) & (s <= 301)
LINES = [('all', 'all charged', 'black', '-', 2.2), ('e', r'$e^\pm$', '#ff7f0e', '--', 1.5),
         ('had_p1', r'hadrons $p>1$ GeV/c', '#2ca02c', '-', 1.4), ('mu_in', r'$\mu^\pm$ initial sample', '#1f77b4', '-', 1.4),
         ('mu_sec', r'$\mu^\pm$ secondary', '#9467bd', '-', 1.2)]
R['had_p1'] = R['pi_p1'] + R['p_p1'] + R['Kother_p1']
fig, axs = plt.subplots(2, 2, figsize=(14, 9.5), sharex=True, sharey=True)
for st, ax in enumerate(axs.flat):
    for k, lab, c, ls, lw in LINES:
        h = R[k][st][[0, 3]].reshape(4, -1).mean(axis=0)
        ax.stairs(np.where(act & (h > 0), h, np.nan)[::-1], np.append(y + 0.01, y[-1] - 0.01)[::-1], color=c, ls=ls, lw=lw,
                  label=lab if st == 0 else None)
    ax.text(0.03, 0.96, f"DSST{st + 1}: all charged {fmt(st_rate('all', st)[1])}/straw (mean)", transform=ax.transAxes,
            va='top', fontsize=13, bbox=dict(fc='white', ec='none', alpha=0.85))
    ax.set_yscale('log'); ax.set_ylim(1, 3e6); ax.set_xlim(-3.1, 3.1); ax.grid(color='#e6e6e6', lw=0.8)
for ax in axs[1]: ax.set_xlabel('y [m]')
for ax in axs[:, 0]: ax.set_ylabel('Rate per straw [Hz]')
fig.legend(loc='upper center', ncol=5, frameon=False, fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(f'{H}/plots/unbiased_straw_vs_y.png', dpi=110); plt.close(fig)

pb = d['pbins']
SP = [('e', r'$e^\pm$', '#ff7f0e'), ('pi', r'$\pi^\pm$', '#d62728'), ('p', 'p', '#8c564b'),
      ('mu_in', r'$\mu^\pm$ initial', '#1f77b4'), ('mu_sec', r'$\mu^\pm$ secondary', '#9467bd'), ('K', r'K$^\pm$', '#e377c2')]
fig, axs = plt.subplots(2, 2, figsize=(14, 9.5), sharex=True, sharey=True)
for st, ax in enumerate(axs.flat):
    for k, lab, c in SP:
        h = d['spec_' + k][st] * F
        ax.stairs(np.where(h > 0, h, np.nan), pb, color=c, lw=1.6, label=f'{lab}' if st == 0 else None)
        if k in ('e', 'mu_in'):
            pass
    ax.text(0.03, 0.96, f'DSST{st + 1}', transform=ax.transAxes, va='top', fontsize=14, fontweight='bold')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1e-4, 1e3); ax.set_ylim(1, 1e7); ax.grid(color='#e6e6e6')
for ax in axs[1]: ax.set_xlabel('Momentum at the station [GeV/c]')
for ax in axs[:, 0]: ax.set_ylabel('Rate [Hz / bin] (15 bins/decade)')
fig.legend(loc='upper center', ncol=6, frameon=False, fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(f'{H}/plots/unbiased_spectra.png', dpi=110); plt.close(fig)
# medians per species / station for the slides
for st in range(4):
    print(f'DSST{st + 1} medians [GeV/c]: ' + ', '.join(
        f"{k} {pb[np.searchsorted(np.cumsum(d['spec_' + k][st]), d['spec_' + k][st].sum() / 2)]:.3g}"
        for k, _, _ in SP if d['spec_' + k][st].sum() > 0))
print('done')
