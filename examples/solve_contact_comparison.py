"""Run in FreeCAD after create_contact_comparison.py; solve, compare and save."""
import csv
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import FreeCAD as App
import FreeCADGui as Gui
from femtools.ccxtools import FemToolsCcx

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "addon"))
from mfem_freecad.bridge import export_job, import_result

OUT = ROOT / "results/contact-comparison"
doc = next((d for d in App.listDocuments().values()
            if d.getObject("ContactCCX") and d.getObject("SolverMFEM")), None)
if doc is None:
    doc = App.openDocument(str(OUT / "MFEM_Contact_vs_CCX.FCStd"))
App.setActiveDocument(doc.Name)
solver = doc.SolverMFEM
job, node_ids = export_job(solver)
(OUT / "mfem/job.json").write_text(json.dumps(job, indent=2))
(OUT / "node-ids.json").write_text(json.dumps(node_ids))
ft = FemToolsCcx(analysis=doc.AnalysisCCX, solver=doc.SolverCcxTools)
ft.update_objects()
ft.setup_working_dir(str(OUT / "ccx"))
ft.setup_ccx()
assert not ft.check_prerequisites()
ft.write_inp_file()
with (OUT / "mfem/solver.log").open("w") as log:
    subprocess.run([solver.Executable, str(OUT / "mfem/job.json"),
                    str(OUT / "mfem/result.json")], stdout=log,
                   stderr=subprocess.STDOUT, check=True)
with (OUT / "ccx/ccx.log").open("w") as log:
    subprocess.run([ft.ccx_binary, "-i", Path(ft.inp_file_name).stem],
                   cwd=OUT / "ccx", stdout=log, stderr=subprocess.STDOUT,
                   env={**os.environ, "OMP_NUM_THREADS": "4"}, check=True)
r = json.loads((OUT / "mfem/result.json").read_text())
assert r["status"] == "converged"
ccx_log = (OUT / "ccx/ccx.log").read_text()
assert "Job finished" in ccx_log and "*ERROR" not in ccx_log
sta = (OUT / "ccx/MeshGmshCCX.sta").read_text().splitlines()
assert abs(float(sta[-1].split()[4]) - 1) < 1e-8, "CCX did not reach final load"

# Delete only result objects produced by these two benchmark analyses.
for analysis in (doc.AnalysisMFEM, doc.AnalysisCCX):
    for o in list(analysis.Group):
        if o.isDerivedFrom("Fem::FemResultObject"):
            doc.removeObject(o.Name)
    for o in list(analysis.Group):
        if o.Name.startswith(("MFEMResultMesh", "CCX_")) and hasattr(o, "FemMesh"):
            doc.removeObject(o.Name)
mr = import_result(solver, r, node_ids)
mr.Label = "MFEM CUDA — final contact result"
solver.LastResult = str(OUT / "mfem/result.json")
ft.load_results()
ccx_results = [o for o in doc.AnalysisCCX.Group if o.isDerivedFrom("Fem::FemResultObject")]
cr = ccx_results[-1]
cr.Label = "CCX — FINAL contact result (t = 1)"
ccx_index = {n: i for i, n in enumerate(cr.NodeNumbers)}
assert set(node_ids) <= ccx_index.keys()
fm = doc.MeshGmshBlock.FemMesh
full = doc.MeshGmshCCX.FemMesh
assert all((fm.Nodes[n] - full.Nodes[n]).Length < 1e-12 for n in node_ids)
assert all(tuple(fm.getElementNodes(e)) == tuple(full.getElementNodes(e)) for e in fm.Volumes)
plate_ids = set(full.Nodes) - set(node_ids)
assert set(full.getNodesBySolid(doc.RigidPlaten.Shape)) == plate_ids
assert all(cr.DisplacementVectors[ccx_index[n]].Length < 1e-12 for n in plate_ids)
rows = []
for i, n in enumerate(node_ids):
    j = ccx_index[n]
    u = App.Vector(*r["displacement"][i])
    v = cr.DisplacementVectors[j]
    rows.append([n, *list(fm.Nodes[n]), *list(u), *list(v), (u-v).Length,
                 mr.vonMises[i], cr.vonMises[j]])
with (OUT / "nodal-comparison.csv").open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["node_id", "x_mm", "y_mm", "z_mm", "mfem_ux_mm", "mfem_uy_mm",
                "mfem_uz_mm", "ccx_ux_mm", "ccx_uy_mm", "ccx_uz_mm",
                "vector_difference_mm", "mfem_von_mises_MPa", "ccx_von_mises_MPa"])
    w.writerows(rows)
dat = (OUT / "ccx/MeshGmshCCX.dat").read_text()
def force_history(name):
    pattern = (r"total force \(fx,fy,fz\) for set " + name +
               r" and time\s+(\S+)\s+([-+\d.E]+)\s+([-+\d.E]+)\s+([-+\d.E]+)")
    return [[float(x) for x in m] for m in re.findall(pattern, dat)]
reactions = force_history("FIXEDPLATENCCX")
top = force_history("PRESSTOPCCX")
assert len(reactions) == 10
ccx_force = reactions[-1][3]
mfem_force = r["contact_force_N"][2]
bottom = [i for i, p in enumerate(job["nodes"]) if abs(p[2]) < 1e-8]
ccx_pen = max(0, max(-0.01 - (job["nodes"][i][2] + cr.DisplacementVectors[ccx_index[node_ids[i]]].z)
                     for i in bottom))
def pair(a, b):
    return {"mfem": a, "ccx": b, "relative_difference_percent": 100 * abs(a-b) / abs(b)}
report = {
    "status": "both solvers converged; shared mesh and force balance verified",
    "body_nodes": len(node_ids), "body_tetrahedra": fm.VolumeCount,
    "identical_body_mesh": True, "all_ccx_platen_nodes_fixed": True,
    "initial_gap_mm": 0.01, "top_displacement_mm": -0.02,
    "young_modulus_MPa": 1000, "poisson_ratio": 0.3, "penalty_N_per_mm3": 100000,
    "mfem_formulation": "finite-strain compressible neo-Hookean; nodal rigid-plane penalty; CUDA",
    "ccx_formulation": "isotropic elastic material; NLGEOM; native surface-to-surface linear penalty contact",
    "contact_force_N": pair(mfem_force, ccx_force),
    "max_penetration_mm": pair(r["max_penetration_mm"], ccx_pen),
    "max_displacement_mm": pair(max(mr.DisplacementLengths), max(cr.DisplacementLengths)),
    "max_body_von_mises_MPa": pair(max(mr.vonMises), max(cr.vonMises[ccx_index[n]] for n in node_ids)),
    "max_nodal_displacement_vector_difference_mm": max(row[10] for row in rows),
    "mfem_force_balance_error_N": abs(mfem_force + r["support_reaction_N"][2]),
    "ccx_force_balance_error_N": abs(ccx_force + top[-1][3]),
    "ccx_time_and_platen_reaction": reactions,
    "notes": ["Final top displacement is imposed, so contact force is the main comparison.",
              "Material laws and contact discretizations differ; this is a small-strain cross-check, not identical formulations.",
              "CCX penetration is calculated from FRD displacements with limited output precision.",
              "No mesh or penalty convergence study has been performed."],
}
assert report["mfem_force_balance_error_N"] < 1e-5
assert report["ccx_force_balance_error_N"] < 1e-5
assert mfem_force > 0 and ccx_force > 0
(OUT / "comparison.json").write_text(json.dumps(report, indent=2))
summary = doc.getObject("ComparisonSummary") or doc.addObject("App::FeaturePython", "ComparisonSummary")
if "Report" not in summary.PropertiesList:
    summary.addProperty("App::PropertyString", "Report", "Comparison")
    summary.addProperty("App::PropertyFile", "ReportFile", "Comparison")
summary.Report = json.dumps(report, indent=2)
summary.ReportFile = str(OUT / "comparison.json")
summary.Label = "Comparison — MFEM {:.3f} N / CCX {:.3f} N".format(mfem_force, ccx_force)
for o in doc.Objects:
    if hasattr(o, "ViewObject"):
        o.ViewObject.Visibility = False
doc.RigidPlaten.ViewObject.Visibility = True
mr.Mesh.ViewObject.Visibility = True
mr.Mesh.ViewObject.setNodeColorByScalars(node_ids, mr.DisplacementLengths)
mr.Mesh.ViewObject.setNodeDisplacementByVectors(node_ids, mr.DisplacementVectors)
mr.Mesh.ViewObject.applyDisplacement(1.0)
Gui.activeDocument().activeView().viewAxonometric()
Gui.activeDocument().activeView().fitAll()
Gui.activeDocument().activeView().saveImage(str(OUT / "contact-result.png"), 1400, 1000, "White")
doc.recompute()
doc.save()
print(json.dumps(report, indent=2))
