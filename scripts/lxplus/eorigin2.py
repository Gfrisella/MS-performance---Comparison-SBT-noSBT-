# Origin z of e+- tracks crossing DSST1 (station 1 strawtubesPoint), one npz per input file.
# Weight = event weight as in Straw_rate_DSST_v2.py (max weight of the initial-sample muons, process Transportation).
# Usage (FairShip pixi env): python eorigin2.py sim.root out.npz
import sys, numpy as np, ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
fn, out = sys.argv[1], sys.argv[2]
f = ROOT.TFile.Open(fn); t = f.Get('cbmsim')
t.SetBranchStatus('*', 0)
for b in ('MCTrack*', 'strawtubesPoint*'): t.SetBranchStatus(b, 1)
zs, ws, zh, pdg_m = [], [], [], []
for e in t:
    mc = e.MCTrack; seen = set()
    w_in = [mc[i].GetWeight() for i in range(mc.size())
            if abs(mc[i].GetPdgCode()) == 13 and str(mc[i].GetProcName()) == 'Transportation']
    w_ev = max(w_in) if w_in else max(mc[i].GetWeight() for i in range(min(mc.size(), 3)))
    for p in e.strawtubesPoint:
        if p.GetDetectorID() // 1000000 != 1: continue
        tid = p.GetTrackID()
        if tid < 0 or tid in seen: continue
        seen.add(tid); tr = mc[tid]
        if abs(tr.GetPdgCode()) != 11: continue
        zs.append(tr.GetStartZ()); zh.append(p.GetZ())
        ws.append(w_ev)
np.savez(out, z_start=np.array(zs), z_hit=np.array(zh), w=np.array(ws), n_files=1)
print(out, len(zs), 'z_hit range', np.min(zh), np.max(zh))
