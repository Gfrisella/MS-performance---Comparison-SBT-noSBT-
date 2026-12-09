import sys, ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
f = ROOT.TFile.Open(sys.argv[1]); t = f.Get('cbmsim')
br = [b.GetName() for b in t.GetListOfBranches()]; print([b for b in br if 'Point' in b])
Z = {}
for i, e in enumerate(t):
    if i > 3000: break
    for p in e.strawtubesPoint:
        st = p.GetDetectorID() // 1000000; z = p.GetZ() / 100
        lo, hi = Z.get(st, (1e9, -1e9)); Z[st] = (min(lo, z), max(hi, z))
    for name in ('TimeDetPoint', 'MTCDetPoint', 'UpstreamTaggerPoint'):
        if hasattr(e, name):
            for p in getattr(e, name):
                lo, hi = Z.get(name, (1e9, -1e9)); Z[name] = (min(lo, p.GetZ() / 100), max(hi, p.GetZ() / 100))
for k, v in sorted(Z.items(), key=lambda x: x[1][0]): print(k, f'{v[0]:.3f} - {v[1]:.3f} m')
