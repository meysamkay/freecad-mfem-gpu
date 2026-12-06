"""Actual FreeCAD native force/displacement export and native solver execution."""
import sys, json, subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'addon'))
import FreeCAD as App, ObjectsFem
from mfem_freecad.example import create
from mfem_freecad.bridge import export_job, analysis_for
s=create();d=s.Document;a=analysis_for(s)
# Replace example constraints with native displacement objects preserving nodal selections.
for old in list(a.Group):
    if getattr(old,'Kind','')!='Displacement':continue
    new=ObjectsFem.makeConstraintDisplacement(d)
    new.addProperty('App::PropertyIntegerList','NodeIDs');new.NodeIDs=old.NodeIDs
    for c,axis in enumerate('XYZ'):
        setattr(new,axis.lower()+'Free',not getattr(old,'Lock'+axis))
        setattr(new,axis.lower()+'Displacement',old.Displacement[c])
    a.addObject(new);d.removeObject(old.Name)
s.Mesh=None
j,ids=export_job(s)
out=root/'results/native-constraints';out.mkdir(exist_ok=True)
(out/'job.json').write_text(json.dumps(j))
subprocess.run([str(root/'build-cpu/mfem-solid'),str(out/'job.json'),str(out/'result.json')],check=True,stdout=subprocess.DEVNULL)
r=json.loads((out/'result.json').read_text());assert r['status']=='converged'
f=ObjectsFem.makeConstraintForce(d);a.addObject(f)
f.addProperty('App::PropertyIntegerList','NodeIDs');f.NodeIDs=[i+1 for i,p in enumerate(j['nodes']) if p[0]==1]
f.Force='10 N';f.DirectionVector=App.Vector(1,0,0)
j,_=export_job(s);assert abs(sum(b['value'] for b in j['loads'])-10)<1e-12
# Direction normalization must preserve the total vector force.
f.DirectionVector=App.Vector(0,3,4)
j,_=export_job(s)
for c,expected in enumerate((0,6,8)):
    assert abs(sum(b['value'] for b in j['loads'] if b['component']==c)-expected)<1e-12

def rejected(obj, prop, value, message):
    previous=getattr(obj,prop)
    setattr(obj,prop,value)
    try:
        export_job(s)
    except ValueError as exc:
        assert message in str(exc), str(exc)
    else:
        raise AssertionError('Expected rejection: '+prop)
    finally:
        setattr(obj,prop,previous)

rejected(f,'DirectionVector',App.Vector(0,0,0),'nonzero')
rejected(f,'EnableAmplitude',True,'amplitudes')
disp=next(o for o in a.Group if o.isDerivedFrom('Fem::ConstraintDisplacement'))
rejected(disp,'hasXFormula',True,'formulas')
rejected(disp,'useFlowSurfaceForce',True,'coupling')
f.Suppressed=True;j,_=export_job(s);assert not j['loads']
App.closeDocument(d.Name)
print('Native displacement solve, native force, suppressed constraints and mesh discovery passed')
