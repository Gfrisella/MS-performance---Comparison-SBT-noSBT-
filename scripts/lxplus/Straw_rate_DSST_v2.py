# Rate per straw in the four DSST stations, split by particle type, + momentum spectra per station (2026-12-08).
# Extends Straw_rate_DSST.py (2026-11-24). Runs on both FairShip samples:
#   TRY_2026_EM_noSBT_full (--balloonOnly)  and  TRY_2026_EM_SST1_origin (SBT, --MuonBackSSTOnly --MuonBackFromOrigin).
# detID = station*1e6 + view*1e5 + layer*1e4 + 2000 + straw (views 0..3, layers 0/1, straw 1..~316).
# Straw hit = one (track, detID) pair per event. Spectrum = one entry per (track, station), momentum of its first point.
# Classes: mu_in (|pdg| 13, process Transportation = muon of the initial sample), e, mu_sec, pi, p, K, other (charged),
# neutral (gamma/n/...). Each charged class also with p > 1 GeV/c at the hit (suffix _p1).
# Weight = MCTrack weight (trackID < 0: max weight of the event's initial muons). Rate per 5e13 spill =
# sum w x 411947589 / (n_files x 1e5), applied at merge. A file counts if its cbmsim tree opens (even with 0 events).
# Modes (FairShip pixi env): test <root files> | chunk i n ($FILE_LIST, $PART_DIR) | merge ($PART_DIR -> ../straw_rate_DSST_v2.npz)
import os
import sys
import glob
from time import time
import numpy as np
import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
N_TOT = 411947589
NS = 330
CHARGED = ['mu_in', 'e', 'mu_sec', 'pi', 'p', 'K', 'other']
CLASSES = CHARGED + [c + '_p1' for c in CHARGED] + ['neutral']
SPEC = CHARGED + ['neutral']
PBINS = np.logspace(-5, 3, 121)  # 15 bins per decade, 10 keV/c .. 1 TeV/c
NEUTRAL = {22, 2112, 130, 310, 3122, 111, 12, 14, 16, 3212, 3322}
SPECIES = {11: 'e', 13: 'mu_sec', 211: 'pi', 2212: 'p', 321: 'K'}


def empty():
    H = {c: np.zeros((4, 4, 2, NS)) for c in CLASSES}
    H |= {c + '_w2': np.zeros((4, 4, 2, NS)) for c in CLASSES}
    H |= {'spec_' + c: np.zeros((4, len(PBINS) - 1)) for c in SPEC}
    H |= {'spec_' + c + '_w2': np.zeros((4, len(PBINS) - 1)) for c in SPEC}
    return H


def process(fn, H):
    f = ROOT.TFile.Open(fn)
    t = f.Get('cbmsim') if f and not f.IsZombie() else None
    if not t:
        return -1
    t.SetBranchStatus('*', 0)
    for b in ('MCTrack*', 'strawtubesPoint*'):
        t.SetBranchStatus(b, 1)
    n_ev = 0
    for e in t:
        n_ev += 1
        pts = e.strawtubesPoint
        if pts.size() == 0:
            continue
        mc = e.MCTrack
        n_mc = mc.size()
        w_in = [mc[i].GetWeight() for i in range(n_mc)
                if abs(mc[i].GetPdgCode()) == 13 and str(mc[i].GetProcName()) == 'Transportation']
        w_ev = max(w_in) if w_in else np.nan
        seen, seen_st = set(), set()
        for p in pts:
            tid, d = p.GetTrackID(), p.GetDetectorID()
            if (tid, d) in seen:
                continue
            seen.add((tid, d))
            st, vw, ly, s = d // 1000000 - 1, (d // 100000) % 10, (d // 10000) % 10, d % 1000
            if not (0 <= st < 4 and 0 <= vw < 4 and ly in (0, 1) and 0 <= s < NS):
                continue
            pdg = abs(p.PdgCode())
            if 0 <= tid < n_mc:
                trk = mc[tid]
                w = trk.GetWeight()
                inp = pdg == 13 and str(trk.GetProcName()) == 'Transportation'
            else:
                w, inp = w_ev, False
            if not np.isfinite(w):
                continue
            pp = (p.GetPx() ** 2 + p.GetPy() ** 2 + p.GetPz() ** 2) ** 0.5
            if pdg in NEUTRAL:
                c = 'neutral'
                cls = [c]
            else:
                c = 'mu_in' if inp else SPECIES.get(pdg, 'other')
                cls = [c, c + '_p1'] if pp > 1 else [c]
            for k in cls:
                H[k][st, vw, ly, s] += w
                H[k + '_w2'][st, vw, ly, s] += w * w
            if (tid, st) not in seen_st:
                seen_st.add((tid, st))
                b = np.searchsorted(PBINS, pp) - 1
                if 0 <= b < len(PBINS) - 1:
                    H['spec_' + c][st, b] += w
                    H['spec_' + c + '_w2'][st, b] += w * w
    f.Close()
    return n_ev


def run(files, out):
    t0 = time(); H = empty(); n_ok = 0; n_ev = 0; bad = []
    for i, fn in enumerate(files):
        try:
            n = process(fn, H)
        except Exception as ex:
            print(f'Error {fn}: {ex}', flush=True); n = -1
        if n >= 0:
            n_ok += 1; n_ev += n
        else:
            bad.append(fn)
        print(f'  {i + 1}/{len(files)} files, {time() - t0:.0f} s', flush=True)
    np.savez(out, n_files=n_ok, n_events=n_ev, bad=np.array(bad), pbins=PBINS, **H)
    print(f'saved {out}: {n_ok} files, {n_ev} events, {len(bad)} bad, {time() - t0:.0f} s', flush=True)


def summary(H, n_files):
    F = N_TOT / (n_files * 1e5)
    print(f'{n_files} files, factor {F:.4g}; per 5e13 spill. Station total = mean over 8 layers of the layer sum; '
          f'mean / max per straw over hit straws, kHz')
    for st in range(4):
        tot = sum(H[c][st] for c in CHARGED)
        used = tot > 0
        print(f'DSST{st + 1}:')
        for c in CHARGED + [x + '_p1' for x in CHARGED] + ['neutral']:
            a = H[c][st] * F
            lay = a.sum(axis=-1).mean() / 1e3
            print(f'   {c:10s} station {lay:12.4g} kHz   mean/straw {a[used].mean() / 1e3:10.4g}   max/straw {a.max() / 1e3:10.4g}')


if __name__ == '__main__':
    opt = sys.argv[1]
    if opt == 'test':
        run(sys.argv[2:], 'straw_rate_v2_test.npz')
        d = np.load('straw_rate_v2_test.npz'); summary(d, int(d['n_files']))
    elif opt == 'chunk':
        i, n = int(sys.argv[2]), int(sys.argv[3])
        with open(os.environ['FILE_LIST']) as f:
            files = [l.strip() for l in f if l.strip()][i::n]
        run(files, os.path.join(os.environ['PART_DIR'], f'straw_rate_v2.part{i:03d}.npz'))
    elif opt == 'merge':
        P = os.environ['PART_DIR']
        parts = sorted(glob.glob(os.path.join(P, 'straw_rate_v2.part*.npz')))
        H = empty(); n_files = 0; n_ev = 0
        for pp in parts:
            d = np.load(pp)
            n_files += int(d['n_files']); n_ev += int(d['n_events'])
            for k in H:
                H[k] += d[k]
        out = os.path.join(os.path.dirname(P.rstrip('/')), 'straw_rate_DSST_v2.npz')
        np.savez(out, n_files=n_files, n_events=n_ev, pbins=PBINS, **H)
        print(f'merged {len(parts)} parts -> {out}')
        summary(H, n_files)
