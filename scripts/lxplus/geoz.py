import sys, ROOT
ROOT.gErrorIgnoreLevel = ROOT.kError
f = ROOT.TFile.Open(sys.argv[1]); g = f.Get('FAIRGeom')
top = g.GetTopVolume()
def walk(node, mat, depth=0):
    m = ROOT.TGeoHMatrix(mat); m.Multiply(node.GetMatrix())
    v = node.GetVolume(); s = v.GetShape(); n = node.GetName()
    if depth <= 3:
        z = m.GetTranslation()[2]; dz = s.GetDZ() if hasattr(s, 'GetDZ') else 0
        print(f'{"  "*depth}{n:30s} {v.GetMedium().GetName() if v.GetMedium() else "":18s} z {(z-dz)/100:8.2f} - {(z+dz)/100:8.2f} m')
    if depth < 3:
        for i in range(v.GetNdaughters()): walk(v.GetNode(i), m, depth + 1)
for i in range(top.GetNdaughters()): walk(top.GetNode(i), ROOT.TGeoHMatrix(), 0)
