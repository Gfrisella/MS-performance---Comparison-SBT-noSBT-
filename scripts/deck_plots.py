#!/usr/bin/env python3
"""Plots and tables for the deck that are made from the small histograms in data/ (no raw data needed).
  data/input_sample_hist.npz       -> plots/input_sample.png
  data/dsst1_secondaries_hist.npz  -> plots/dsst1_sec_origin_z.png, dsst1_sec_origin_map.png, dsst1_sec_spectra.png,
                                      dsst1_isorate.png, dsst1_sec_ppt.png, results/dsst1_secondaries_table.md
  (geometry numbers below)         -> plots/layout.png
All rates per 4e13 PoT spill. z in the FairShip frame (TRY_2026 geometry, read from the geo file of the SBT test job)."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
from scipy.ndimage import gaussian_filter

H = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
P = f'{H}/plots'
fmt = lambda v: f'{v / 1e6:.3g} MHz' if v >= 1e6 else (f'{v / 1e3:.3g} kHz' if v >= 1e3 else f'{v:.3g} Hz')
plt.rcParams.update({'font.size': 15})
# FairShip z [m]
GEO = dict(target=(0.0, 1.6), absorber=(2.14, 4.44), shield=(4.59, 32.18), ubt=(32.87, 32.88), vessel=(33.27, 83.27),
           dsst=[(84.02, 84.42), (86.02, 86.42), (93.02, 93.42), (95.03, 95.41)], magnet=(88.06, 91.38), td=(96.14, 96.25))
MAGS = [('MS1', 4.59, 7.59), ('MS2', 7.89, 12.39), ('MS3', 12.55, 17.05), ('MS4', 17.20, 21.70), ('MS5', 21.86, 24.48),
        ('MS6', 24.63, 27.99), ('MS7', 28.18, 32.18)]
COL = ['#3a7fd9', '#7b5cc4', '#e8643a', '#1aaa7a', '#f0a417', '#888888']

# ------------------------------------------------------------------ layout
fig, ax = plt.subplots(figsize=(16, 4.6))
ax.add_patch(Rectangle((0, -0.5), 1.6, 1, color='#555')); ax.text(0.8, 0.75, 'target', ha='center', fontsize=11)
ax.add_patch(Rectangle((2.14, -1.3), 2.3, 2.6, color='#9a8f7a')); ax.text(3.3, 1.5, 'absorber', ha='center', fontsize=11)
for n, a, b in MAGS:
    ax.add_patch(Rectangle((a, -1.5), b - a, 3.0, color='#c9c2b2')); ax.text((a + b) / 2, 1.7, n, ha='center', fontsize=11)
zv = np.array(GEO['vessel']); hv = np.array([1.35, 3.0])
ax.fill_between(zv, -hv, hv, color='#e8f1fa', ec='#3a7fd9', lw=1.5)
ax.text(58, 0, 'decay vessel (He)\nnoSBT: 0.35 mm mylar balloon only\nSBT: + Al walls + liquid-scintillator cells (22 cm)',
        ha='center', va='center', fontsize=12)
for i, (a, b) in enumerate(GEO['dsst']):
    ax.add_patch(Rectangle((a, -3), b - a + 0.2, 6, color='#d62728')); ax.text(a, 3.3 + 0.5 * (i % 2), f'DSST{i + 1}', ha='center', fontsize=11)
ax.add_patch(Rectangle((GEO['magnet'][0], -3.4), 3.3, 6.8, fill=False, ec='k', lw=1.5)); ax.text(89.7, -4.2, 'magnet', ha='center', fontsize=11)
ax.add_patch(Rectangle((GEO['td'][0], -3.25), 0.4, 6.5, color='#2ca02c')); ax.text(97.3, -4.2, 'TD', ha='center', fontsize=11)
ax.axvline(32.87, color='#7b5cc4', ls=':', lw=1); ax.text(32.6, -2.6, 'UBT', ha='right', fontsize=10, color='#7b5cc4')
ax.set_xlim(-1, 99); ax.set_ylim(-4.8, 4.4); ax.set_xlabel('z (FairShip) [m]'); ax.set_ylabel('y [m]')
ax.set_title('FairShip TRY_2026 geometry (side view, not to scale in y)', fontsize=15, loc='left')
fig.tight_layout(); fig.savefig(f'{P}/layout.png', dpi=120); plt.close(fig)

# ------------------------------------------------------------------ initial sample
I = np.load(f'{H}/data/input_sample_hist.npz')
fig, axs = plt.subplots(1, 2, figsize=(15, 6))
pb, tb = I['p_bins'], I['pt_bins']; cols = ['#d62728', '#1f77b4', '#ff7f0e', '#7f7f7f']
for j, lab in enumerate(I['classes']):
    if I['rate'][j] < 1e7: continue
    axs[0].stairs(I['p'][j] / np.diff(pb), pb, color=cols[j], lw=2, label=f'{lab}: {I["rate"][j] / 1e9:.2f} GHz')
    axs[1].stairs(I['pt'][j] / np.diff(tb), tb, color=cols[j], lw=2)
axs[0].stairs(I['p'].sum(0) / np.diff(pb), pb, color='k', lw=2.4, label=f'total: {I["rate"].sum() / 1e9:.1f} GHz')
axs[1].stairs(I['pt'].sum(0) / np.diff(tb), tb, color='k', lw=2.4)
axs[0].set_xscale('log'); axs[0].set_xlabel('p at the start plane [GeV/c]'); axs[0].set_ylabel('dN/dp [Hz / (GeV/c)]')
axs[1].set_xlabel('$p_T$ at production [GeV/c]'); axs[1].set_ylabel('dN/dp$_T$ [Hz / (GeV/c)]')
for a in axs: a.set_yscale('log'); a.grid(alpha=0.3)
axs[0].legend(fontsize=11.5, loc='lower left')
fig.suptitle('Initial muon sample (2018 FairShip, 6.6e10 PoT), rate per 4e13 PoT', fontsize=16)
fig.tight_layout(); fig.savefig(f'{P}/input_sample.png', dpi=120); plt.close(fig)

# ------------------------------------------------------------------ DSST1 secondaries
D = np.load(f'{H}/data/dsst1_secondaries_hist.npz')
ORG, SP = list(D['origins']), list(D['species'])
SPN = {11: 'e±', 13: 'μ±', 211: 'π±', 2212: 'p', 321: 'K±'}
md = ['# Charged secondaries at DSST1 (FairShip TRY_2026_EM_noSBT_full), per 4e13 PoT', '',
      'Secondary = charged e, μ, π, p, K with pz > 0 that is not the muon of the initial sample.',
      'Good track = p > 1 GeV/c + crosses all 4 straw stations + FairShip timing-detector hit.', '']
for c, lab in (('all', 'all momenta'), ('p1', 'p > 1 GeV/c'), ('good', 'good tracks')):
    T, T2 = D[f'table_{c}'], D[f'table_{c}_w2']
    md += [f'## {lab}', '', '| origin | ' + ' | '.join(SPN[s] for s in SP) + ' | total |', '|---' * (len(SP) + 2) + '|']
    for i, o in enumerate(ORG):
        md.append(f'| {o} | ' + ' | '.join(fmt(v) for v in T[i]) + f' | {fmt(T[i].sum())} |')
    md.append('| **total** | ' + ' | '.join(fmt(v) for v in T.sum(0)) + f' | **{fmt(T.sum())} ± {fmt(np.sqrt(T2.sum()))}** |')
    md += ['', f'initial-sample muons, same cut: {fmt(float(D[f"inmu_{c}"]))} ± {fmt(np.sqrt(float(D[f"inmu_{c}_w2"])))} '
               f'({int(D[f"inmu_{c}_mc"])} MC)', '']
open(f'{H}/results/dsst1_secondaries_table.md', 'w').write('\n'.join(md) + '\n')
print('\n'.join(md))

zb = D['z_bins']
fig, ax = plt.subplots(figsize=(15, 6))
for n, a, b in MAGS: ax.axvspan(a, b, color='#ece9e2', zorder=0); ax.text((a + b) / 2, 0.93, n, transform=ax.get_xaxis_transform(), ha='center', fontsize=10, color='#666')
ax.axvspan(*GEO['vessel'], color='#f1f6fb', zorder=0); ax.text(58, 0.93, 'decay vessel', transform=ax.get_xaxis_transform(), ha='center', fontsize=11, color='#666')
for i, o in enumerate(ORG[:5]):
    for c, ls in (('p1', '-'), ('good', '--')):
        h = D[f'z0_{c}'][i]
        if h.sum() > 0:
            ax.stairs(h, zb, color=COL[i], ls=ls, lw=2 if c == 'p1' else 1.6,
                      label=f'{o}: {fmt(h.sum())}' + (' (p>1)' if c == 'p1' else ' (good)'))
ax.axvline(84.02, color='k', lw=1.5); ax.text(84.3, 0.5, 'DSST1', transform=ax.get_xaxis_transform(), rotation=90)
ax.set_yscale('log'); ax.set_xlim(0, 87); ax.set_ylim(1, 2e5)
ax.set_xlabel('production z [m]'); ax.set_ylabel('rate at DSST1 [Hz / m]')
ax.legend(ncol=2, fontsize=10.5, loc='upper left', bbox_to_anchor=(0.0, 0.88))
ax.set_title('Charged secondaries at DSST1 by production point (solid: p > 1 GeV/c, dashed: good tracks)', fontsize=14, loc='left')
fig.tight_layout(); fig.savefig(f'{P}/dsst1_sec_origin_z.png', dpi=120); plt.close(fig)

fig, axs = plt.subplots(2, 1, figsize=(15, 9.5), sharex=True)
for ax, key, yb, lab in ((axs[0], 'map_zx', D['map_x'], 'x [m]'), (axs[1], 'map_zy', D['map_y'], 'y [m]')):
    h = D[key].sum(0)
    pc = ax.pcolormesh(D['map_z'], yb, np.where(h > 0, h, np.nan).T, norm=LogNorm(1, h.max()), cmap='viridis')
    for n, a, b in MAGS: ax.axvspan(a, b, color='#ece9e2', zorder=0)
    ax.plot(GEO['vessel'], [1.35 if 'y' in key else 0.5, 3 if 'y' in key else 2], color='#888'); ax.plot(GEO['vessel'], [-1.35 if 'y' in key else -0.5, -3 if 'y' in key else -2], color='#888')
    ax.axvline(84.02, color='k', lw=2); ax.set_ylabel(lab); ax.grid(alpha=0.3)
    fig.colorbar(pc, ax=ax, label='rate at DSST1 [Hz / bin]')
axs[0].set_title('Production point of the charged secondaries at DSST1, p > 1 GeV/c (0.5 m bins)', fontsize=14, loc='left')
axs[1].set_xlabel('production z [m]')
fig.tight_layout(); fig.savefig(f'{P}/dsst1_sec_origin_map.png', dpi=110); plt.close(fig)

pb = D['p_bins']
fig, ax = plt.subplots(figsize=(13, 6.5))
for s, c in zip(SP, ['#ff7f0e', '#9467bd', '#2ca02c', '#8c564b', '#e377c2']):
    h = D[f'p_sec_{s}']; ax.stairs(h, pb, color=c, lw=2, label=f'{SPN[s]} secondary: {fmt(h.sum())}')
ax.stairs(D['p_inmu'], pb, color='#1f77b4', lw=2.4, label=f'μ± initial sample: {fmt(D["p_inmu"].sum())}')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('p at DSST1 [GeV/c]'); ax.set_ylabel('rate per bin [Hz]')
ax.axvline(1, color='k', ls=':', lw=1); ax.grid(alpha=0.3); ax.legend(fontsize=12, loc='upper right')
ax.set_title('Momentum of the charged tracks crossing DSST1 (|x|<2, |y|<3 m)', fontsize=14, loc='left')
fig.tight_layout(); fig.savefig(f'{P}/dsst1_sec_spectra.png', dpi=120); plt.close(fig)

xe, ye = D['xy_x'], D['xy_y']; B = 0.05; xc, yc = (xe[1:] + xe[:-1]) / 2, (ye[1:] + ye[:-1]) / 2
fig, axs = plt.subplots(1, 3, figsize=(18, 8.2))
for ax, key, lab, lv in ((axs[0], 'xy_inmu_all', 'μ± initial sample', np.logspace(-3, 0, 13)),
                         (axs[1], 'xy_sec_all', 'secondaries, all p', np.logspace(1, np.log10(500), 13)),
                         (axs[2], 'xy_sec_p1', 'secondaries, p > 1 GeV/c', np.logspace(-2, 1, 13))):
    h = D[key]; hs = gaussian_filter(h, 0.15 / B, mode='nearest'); hs *= h.sum() / hs.sum(); dens = hs / (B * 100) ** 2
    cf = ax.contourf(xc, yc, np.clip(dens, lv[0], None).T, levels=lv, norm=LogNorm(), cmap='viridis', extend='max')
    fig.colorbar(cf, ax=ax, label='Hz / cm²', format='%.3g', shrink=0.85)
    ax.set_title(f'{lab}\n{fmt(h.sum())} total, mean {fmt(h.sum() / (400 * 600))}/cm²', fontsize=13)
    ax.set_aspect('equal'); ax.set_xlabel('x [m]')
axs[0].set_ylabel('y [m]')
fig.suptitle('Iso-rate maps at DSST1 (5 cm bins, Gaussian smoothing σ = 15 cm)', fontsize=15)
fig.tight_layout(); fig.savefig(f'{P}/dsst1_isorate.png', dpi=110); plt.close(fig)

fig, ax = plt.subplots(figsize=(9, 7.5))
h = D['ppt']; pc = ax.pcolormesh(D['ppt_p'], D['ppt_pt'], np.where(h > 0, h, np.nan).T, norm=LogNorm(), cmap='viridis')
fig.colorbar(pc, ax=ax, label='rate [Hz / bin]'); ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel('p [GeV/c]'); ax.set_ylabel('$p_T$ [GeV/c]'); ax.set_title('Non-muon secondaries at DSST1', fontsize=14)
fig.tight_layout(); fig.savefig(f'{P}/dsst1_sec_ppt.png', dpi=120); plt.close(fig)
