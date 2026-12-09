#!/usr/bin/env python3
"""Straw occupancy in DSST1-4, FairShip TRY_2026 full physics, with SBT (TRY_2026_EM_SST1_origin) vs without SBT
(TRY_2026_EM_noSBT_full, balloon-only vessel). Input data/straw_v2_noSBT.npz, data/straw_v2_SBT_SST1filtered.npz from Straw_rate_DSST_v2.py (lxplus,
condor 21202016 / 21202017, 4160 files each). Rates per 4e13 PoT spill (= 0.8 x the 5e13 normalisation of the
2018 muon weights).
Groups: e+- ; hadrons (pi, p, K, other charged) ; all muons (initial + secondary: the SBT sample was produced with
--MuonBackFromOrigin, its target muons are 'Primary particle emission', so the initial/secondary split only exists
without SBT) ; neutral points (gamma, n, ...), each with all momenta and p > 1 GeV/c at the hit.
Outputs: plots/*.png, results/table.md, results/table.json"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
os.makedirs(f'{H}/plots', exist_ok=True); os.makedirs(f'{H}/results', exist_ok=True)
N_TOT, TO_4E13 = 411947589, 0.8
SAMPLES = {'noSBT': 'all events, no SBT', 'SBT': 'SBT, only events with μ at SST1'}
COL = {'noSBT': '#1f77b4', 'SBT': '#d62728'}
NACT = np.array([301, 316, 316, 301])  # active straws per view

GROUPS = {
    'e': (['e'], ['e_p1'], r'$e^\pm$'),
    'had': (['pi', 'p', 'K', 'other'], ['pi_p1', 'p_p1', 'K_p1', 'other_p1'], r'hadrons ($\pi^\pm$, p, K$^\pm$)'),
    'mu': (['mu_in', 'mu_sec'], ['mu_in_p1', 'mu_sec_p1'], r'$\mu^\pm$ (all)'),
}

FILES = {'noSBT': 'noSBT', 'SBT': 'SBT_SST1filtered'}
D = {}
for s in SAMPLES:
    d = np.load(f'{H}/data/straw_v2_{FILES[s]}.npz')
    F = N_TOT / (int(d['n_files']) * 1e5) * TO_4E13
    G = {}
    for g, (a, b, _) in GROUPS.items():
        G[g] = sum(d[k] for k in a) * F
        G[g + '_w2'] = sum(d[k + '_w2'] for k in a) * F * F
        G[g + '_p1'] = sum(d[k] for k in b) * F
        G[g + '_p1_w2'] = sum(d[k + '_w2'] for k in b) * F * F
    G['neutral'] = d['neutral'] * F; G['neutral_w2'] = d['neutral_w2'] * F * F
    G['all'] = G['e'] + G['had'] + G['mu']
    G['all_w2'] = G['e_w2'] + G['had_w2'] + G['mu_w2']
    G['spec'] = {g: sum(d['spec_' + k] for k in a) * F for g, (a, _, _) in GROUPS.items()}
    G['spec']['neutral'] = d['spec_neutral'] * F
    G['spec_mu_in'] = d['spec_mu_in'] * F
    G['pbins'] = d['pbins']
    G['n_files'] = int(d['n_files'])
    D[s] = G


def station(G, k, st):
    """rate through one layer (mean over the 8 layers) and its stat. error; mean per straw = / active straws."""
    lay = G[k][st].sum(axis=-1)                       # (4 views, 2 layers)
    w2 = G[k + '_w2'][st].sum(axis=-1)
    n = NACT[:, None] * np.ones((1, 2))
    return lay.mean(), np.sqrt(w2.mean() / 8), (lay / n).mean()   # error: layers are not independent -> conservative


ROWS = [('all', 'all charged'), ('e', 'e±'), ('e_p1', 'e±, p>1'), ('had', 'hadrons'), ('had_p1', 'hadrons, p>1'),
        ('mu', 'μ± (all)'), ('mu_p1', 'μ±, p>1'), ('neutral', 'neutral (γ, n)')]
fmt = lambda v: f'{v / 1e6:.3g} MHz' if v >= 1e6 else (f'{v / 1e3:.3g} kHz' if v >= 1e3 else f'{v:.3g} Hz')
out, md = {}, ['# Straw occupancy, FairShip TRY_2026, with vs without SBT (per 4e13 PoT spill)', '',
               'Station = charged rate through one straw layer (mean of the 8 layers); per straw = station / active straws (301 or 316).', '']
for st in range(4):
    md += [f'## DSST{st + 1}', '', '| class | without SBT: station | per straw | with SBT: station | per straw | filtered / all |',
           '|---|---|---|---|---|---|']
    for k, lab in ROWS:
        r = {s: station(D[s], k, st) for s in SAMPLES}
        ratio = r['SBT'][0] / r['noSBT'][0] if r['noSBT'][0] > 0 else np.nan
        md.append(f"| {lab} | {fmt(r['noSBT'][0])} ± {100 * r['noSBT'][1] / max(r['noSBT'][0], 1e-9):.0f} % | {fmt(r['noSBT'][2])} | "
                  f"{fmt(r['SBT'][0])} ± {100 * r['SBT'][1] / max(r['SBT'][0], 1e-9):.0f} % | {fmt(r['SBT'][2])} | {ratio:.2g} |")
        out[f'DSST{st + 1}/{k}'] = {s: {'station_Hz': r[s][0], 'err_Hz': r[s][1], 'per_straw_Hz': r[s][2]} for s in SAMPLES}
    md.append('')
# initial vs secondary muons, noSBT only
d = np.load(f'{H}/data/straw_v2_noSBT.npz'); F = N_TOT / (int(d['n_files']) * 1e5) * TO_4E13
md += ['## Muons without SBT: initial sample vs secondary', '', '| station | μ initial | μ secondary | μ initial p>1 | μ secondary p>1 |', '|---|---|---|---|---|']
for st in range(4):
    v = [d[k][st].sum(axis=-1).mean() * F for k in ('mu_in', 'mu_sec', 'mu_in_p1', 'mu_sec_p1')]
    md.append(f'| DSST{st + 1} | ' + ' | '.join(fmt(x) for x in v) + ' |')
open(f'{H}/results/table.md', 'w').write('\n'.join(md) + '\n')
json.dump(out, open(f'{H}/results/table.json', 'w'), indent=1)
print('\n'.join(md))

plt.rcParams.update({'font.size': 15})
s_idx = np.arange(330); y = 3.01 - 0.02 * s_idx


def ycurve(G, k, st):
    """horizontal straws (views 0 and 3, both layers): mean of the 4 layers vs y."""
    return G[k][st][[0, 3]].reshape(4, -1).mean(axis=0)


# 1) per-straw rate vs y, one figure per group
for k, lab in [('e', r'$e^\pm$, all momenta'), ('had_p1', r'hadrons, $p>1$ GeV/c'), ('mu', r'$\mu^\pm$, all momenta'),
               ('all', 'all charged')]:
    fig, axs = plt.subplots(2, 2, figsize=(14, 9), sharex=True, sharey=True)
    for st, ax in enumerate(axs.flat):
        for s in SAMPLES:
            h = ycurve(D[s], k, st)
            m = (s_idx >= 1) & (s_idx <= 301)
            ax.stairs(np.where(m, h, np.nan)[::-1], np.append(y + 0.01, y[-1] - 0.01)[::-1], color=COL[s], lw=1.5,
                      label=SAMPLES[s] if st == 0 else None)
            ax.text(0.03, 0.95 - 0.08 * list(SAMPLES).index(s), f'{SAMPLES[s]}: mean {fmt(h[m].mean())}/straw',
                    color=COL[s], transform=ax.transAxes, va='top', fontsize=12)
        ax.set_title(f'DSST{st + 1}', fontsize=15); ax.set_yscale('log'); ax.set_xlim(-3.1, 3.1)
        top = max(np.nanmax(ycurve(D[x], k, 0)) for x in SAMPLES); ax.set_ylim(None, top * 15) if st == 0 else None
        ax.grid(color='#e6e6e6', lw=0.8)
    for ax in axs[1]: ax.set_xlabel('y [m]')
    for ax in axs[:, 0]: ax.set_ylabel('Rate per straw [Hz]')
    fig.suptitle(f'{lab} — rate per straw (horizontal views, 4e13 PoT)', fontsize=16, y=0.995)
    fig.legend(loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.955))
    fig.tight_layout(rect=(0, 0, 1, 0.91))
    fig.savefig(f'{H}/plots/straw_vs_y_{k}.png', dpi=110); plt.close(fig)

# 2) station summary: bar chart per class and station
fig, axs = plt.subplots(1, 4, figsize=(17, 5.5), sharey=True)
cls = [('e', r'$e^\pm$'), ('e_p1', r'$e^\pm$ p>1'), ('had', 'had.'), ('had_p1', 'had. p>1'), ('mu', r'$\mu$'), ('mu_p1', r'$\mu$ p>1'), ('neutral', 'neutral')]
xx = np.arange(len(cls))
for st, ax in enumerate(axs):
    for i, s in enumerate(SAMPLES):
        v = [station(D[s], k, st)[2] for k, _ in cls]
        ax.bar(xx + (i - 0.5) * 0.38, v, 0.38, color=COL[s], label=SAMPLES[s] if st == 0 else None)
    ax.set_yscale('log'); ax.set_xticks(xx, [c[1] for c in cls], rotation=45, ha='right'); ax.set_title(f'DSST{st + 1}')
    ax.grid(axis='y', color='#e6e6e6')
axs[0].set_ylabel('Mean rate per straw [Hz]')
fig.legend(loc='upper center', ncol=2, frameon=False); fig.tight_layout(rect=(0, 0, 1, 0.92))
fig.savefig(f'{H}/plots/station_summary.png', dpi=110); plt.close(fig)

# 3) momentum spectra per station
pb = D['noSBT']['pbins']
for st in range(4):
    fig, ax = plt.subplots(figsize=(10, 6.5))
    for g, ls in [('e', '-'), ('had', '--'), ('mu', ':')]:
        for s in SAMPLES:
            h = D[s]['spec'][g][st]
            ax.stairs(np.where(h > 0, h, np.nan), pb, color=COL[s], ls=ls, lw=1.8,
                      label=f'{GROUPS[g][2]}, {SAMPLES[s]} ({fmt(h.sum())})')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1e-4, 1e3); ax.set_ylim(1, None)
    ax.set_xlabel('Momentum at the station [GeV/c]'); ax.set_ylabel('Rate [Hz / bin]  (15 bins/decade)')
    ax.set_title(f'DSST{st + 1}: charged tracks crossing the station (4e13 PoT)')
    ax.grid(color='#e6e6e6'); ax.legend(fontsize=9.5, loc='upper right', framealpha=0.9)
    fig.tight_layout(); fig.savefig(f'{H}/plots/spectrum_DSST{st + 1}.png', dpi=110); plt.close(fig)
print('plots done')
