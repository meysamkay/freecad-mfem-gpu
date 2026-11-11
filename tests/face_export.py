"""Verify CAD face association, native fixed constraint and area-weighted loads."""

import sys, json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "addon"))
import FreeCAD as App, Part, ObjectsFem
from mfem_freecad.example import create
from mfem_freecad.model import make_boundary
from mfem_freecad.bridge import export_job, analysis_for

s = create()
d = s.Document
a = analysis_for(s)
for o in list(a.Group):
    if hasattr(o, "Kind"):
        d.removeObject(o.Name)
box = d.addObject("Part::Box", "UnitCube")
box.Length = box.Width = box.Height = 1
d.recompute()
fixed = ObjectsFem.makeConstraintFixed(d, "Fixed")
fixed.References = [(box, ("Face1",))]
a.addObject(fixed)
force = make_boundary(d, a, "Load", [(box, ("Face2",))])
force.Force = App.Vector(10, 0, 0)
j, ids = export_job(s)
assert len(j["dirichlet"]) == 27, len(j["dirichlet"])
assert abs(sum(v["value"] for v in j["loads"]) - 10) < 1e-12
assert len(j["loads"]) == 9
force.Kind = "Unsupported"
try:
    export_job(s)
except ValueError:
    pass
else:
    raise AssertionError("Unknown boundary accepted")
print("CAD face association, fixed BC, weighted loads and rejection passed")
App.closeDocument(d.Name)
