"""Run with system Python and FreeCAD module paths, or in a GUI macro."""

import sys, json, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "addon"))
import FreeCAD as App
from mfem_freecad.example import create
from mfem_freecad.bridge import export_job, import_result

out = ROOT / "results/freecad-test"
out.mkdir(exist_ok=True, parents=True)
report = {}
for mode in ("tension", "contact"):
    solver = create(mode)
    job, ids = export_job(solver)
    path = out / (mode + ".job.json")
    path.write_text(json.dumps(job))
    result = out / (mode + ".result.json")
    subprocess.run(
        [str(ROOT / "build-cpu/mfem-solid"), str(path), str(result)],
        check=True,
        stdout=subprocess.DEVNULL,
        timeout=60,
    )
    data = json.loads(result.read_text())
    res = import_result(solver, data, ids)
    assert len(res.DisplacementVectors) == 27
    doc = solver.Document
    filename = out / (mode + ".FCStd")
    doc.recompute()
    doc.saveAs(str(filename))
    name = doc.Name
    result_name = res.Name
    App.closeDocument(name)
    restored = App.openDocument(str(filename))
    assert len(restored.getObject(result_name).DisplacementVectors) == 27
    job2, ids2 = export_job(restored.SolverMFEM)
    assert ids2 == ids

    def normalized(x):
        if isinstance(x, float):
            return round(x, 12)
        if isinstance(x, list):
            return [normalized(v) for v in x]
        if isinstance(x, dict):
            return {k: normalized(v) for k, v in x.items()}
        return x

    assert normalized(job2) == normalized(job)
    report[mode] = dict(nodes=len(ids), result_saved_and_reopened=True)
    App.closeDocument(restored.Name)
report["freecad_version"] = App.Version()
report["gui"] = bool(App.GuiUp)
(out / "report.json").write_text(json.dumps(report, indent=2))
print(json.dumps(report, indent=2))
