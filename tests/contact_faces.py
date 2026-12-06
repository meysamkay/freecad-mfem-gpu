"""Geometry-derived contact planes, persistence, and invalid contact rejection."""
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "addon"))
import FreeCAD as App
from mfem_freecad.example import create
from mfem_freecad.bridge import analysis_for, export_job
from mfem_freecad.model import make_boundary
from mfem_freecad.contact import contact_plane

s = create("contact")
d = s.Document
a = analysis_for(s)
c = next(o for o in a.Group if getattr(o, "Kind", "") == "Contact")
body = d.addObject("Part::Box", "Body")
body.Length = body.Width = body.Height = 1
plate = d.addObject("Part::Box", "Plate")
plate.Length = plate.Width = 2
plate.Height = 1
plate.Placement.Base = App.Vector(-0.5, -0.5, -1.01)
d.recompute()
def face_z(obj, z):
    return next("Face" + str(i) for i, f in enumerate(obj.Shape.Faces, 1)
                if abs(f.CenterOfMass.z-z) < 1e-8)
c.References = [(body, (face_z(body, 0),))]
c.NodeIDs = []
c.MasterFace = (plate, (face_z(plate, -0.01),))
j, _ = export_job(s)
assert abs(j["contact"]["offset"] + 0.01) < 1e-10
assert j["contact"]["normal"] == [0, 0, 1]
plate.Placement.Base.z -= 0.02
d.recompute()
j, _ = export_job(s)
assert abs(j["contact"]["offset"] + 0.03) < 1e-10, "Plane did not follow moved support"
extra = make_boundary(d, a, "Contact", references=c.References)
s.PlaneOffset = -0.5
try:
    export_job(s)
except ValueError as e:
    assert "one rigid plane" in str(e)
else:
    raise AssertionError("Different simultaneous contact planes accepted")
d.removeObject(extra.Name)
# A different CAD object containing the block mesh cannot be a rigid master.
invalid = d.addObject("Part::Box", "MeshedMaster")
invalid.Length = invalid.Width = invalid.Height = 1
d.recompute()
valid_master = c.MasterFace
c.MasterFace = (invalid, ("Face5",))
try:
    export_job(s)
except ValueError as e:
    assert "included in the MFEM mesh" in str(e)
else:
    raise AssertionError("A deforming master was accepted")
c.MasterFace = valid_master
d.removeObject(invalid.Name)
with tempfile.TemporaryDirectory() as folder:
    filename = str(Path(folder) / "contact.FCStd")
    d.saveAs(filename)
    App.closeDocument(d.Name)
    d = App.openDocument(filename)
    s, c, body, plate = d.SolverMFEM, d.MFEMContact, d.Body, d.Plate
    j, _ = export_job(s)
    assert abs(j["contact"]["offset"] + 0.03) < 1e-10
    # Rotated and translated faces must define the same physical plane.
    transform = App.Placement(App.Vector(4, 5, 6), App.Rotation(App.Vector(1, 0, 0), 45))
    body.Placement = transform.multiply(body.Placement)
    plate.Placement = transform.multiply(plate.Placement)
    d.recompute()
    n, offset, gap = contact_plane(c.References, c.MasterFace)
    expected = transform.Rotation.multVec(App.Vector(0, 0, 1))
    assert (n-expected).Length < 1e-10 and abs(gap-0.03) < 1e-8
    assert abs(offset - (n.dot(transform.Base)-0.03)) < 1e-8
    cylinder = d.addObject("Part::Cylinder", "CurvedSupport")
    d.recompute()
    try:
        contact_plane(c.References, (cylinder, ("Face1",)))
    except ValueError as e:
        assert "flat" in str(e)
    else:
        raise AssertionError("Curved support accepted")
    try:
        contact_plane(c.References, (body, ("Face5",)))
    except ValueError as e:
        assert "same body" in str(e)
    else:
        raise AssertionError("Self-contact accepted")
    App.closeDocument(d.Name)
print("Face-pair export, moved/rotated support, save/reopen and invalid geometry checks passed")
