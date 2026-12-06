"""Import and edit a calibrated regional material in live FreeCAD and solve the export."""

import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from unittest.mock import patch

import FreeCAD as App
import FreeCADGui as Gui

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "addon"))
from mfem_freecad import gui
from mfem_freecad.bridge import export_job
from mfem_freecad.material_calibration import export_calibration, normalized


def open_panel(material):
    Gui.Selection.clearSelection()
    Gui.Selection.addSelection(material)
    panels = []
    panel_class = gui.MaterialCalibrationPanel

    def capture(obj):
        panel = panel_class(obj)
        panels.append(panel)
        return panel

    with patch.object(gui, "MaterialCalibrationPanel", side_effect=capture):
        Gui.runCommand("MFEM_Material")
    panel, = panels
    assert Gui.Control.activeDialog()
    return panel


def check_material(job):
    light, heavy = job["region_materials"]
    assert light["region"] == 1 and light["model"] == "orthotropic"
    assert light["axes"] == [[.6, .8, 0], [-.8, .6, 0], [0, 0, 1]]
    assert light["poisson_ratios"] == [.25, .2, .22]
    for field, expected in (("young_moduli", [2100, 1600, 1100]),
                            ("shear_moduli", [620, 510, 470]),
                            ("density_kg_per_m3", [1530])):
        actual = light[field] if isinstance(light[field], list) else [light[field]]
        assert all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(actual, expected, strict=True)), light
    assert heavy["region"] == 2 and heavy["young_modulus"] == 2000 and heavy["poisson_ratio"] == .3
    assert job["body_acceleration_mm_per_s2"] == [0, 6000, -8000]


def check_bad_import(panel, path):
    with (patch.object(gui.QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(path), "")),
          patch.object(gui.QtWidgets.QMessageBox, "warning") as warning):
        previous = panel.text.toPlainText()
        panel.import_button.click()
        assert warning.call_count == 1 and "compatible quantity" in warning.call_args.args[-1]
        assert panel.text.toPlainText() == previous


def main(source, executable, output):
    assert App.GuiUp
    output.mkdir(parents=True, exist_ok=True)
    copy = output / "source.FCStd"
    shutil.copyfile(source, copy)
    previous = App.ActiveDocument
    selection = [(item.Object, item.SubElementNames) for item in Gui.Selection.getSelectionEx()]
    gui.register()
    doc = App.openDocument(str(copy))
    try:
        light = doc.LightMaterial
        native = light.Material
        baseline, ids = export_job(doc.SolverMFEM)
        assert baseline["region_materials"][0]["young_modulus"] == 1000
        record = dict(model="orthotropic", young_moduli=["2.1 GPa", 1600, "1100000 kPa"],
                      shear_moduli=["620 MPa", "510000 kPa", ".45 GPa"],
                      poisson_ratios=[.25, .2, .22], density_kg_per_m3="1.53 g/cm^3",
                      axes=[[.6, .8, 0], [-.8, .6, 0], [0, 0, 1]])
        fit = output / "fit.json"
        fit.write_text(json.dumps(record, indent=2), encoding="utf-8")
        invalid = output / "invalid.json"
        invalid.write_text(json.dumps(dict(record, young_moduli=["2 s", 1600, 1100])), encoding="utf-8")
        panel = open_panel(light)
        check_bad_import(panel, invalid)
        with patch.object(gui.QtWidgets.QFileDialog, "getOpenFileName", return_value=(str(fit), "")):
            panel.import_button.click()
        assert json.loads(panel.text.toPlainText()) == record
        assert "MFEMCalibration" not in light.PropertiesList  # Import remains a draft.
        record["shear_moduli"][2] = "470 MPa"
        panel.text.setPlainText(json.dumps(record, indent=2))
        assert panel.accept()
        assert json.loads(light.MFEMCalibration) == record
        assert light.Material == native
        job, exported_ids = export_job(doc.SolverMFEM)
        assert exported_ids == ids and job["elements"] == baseline["elements"]
        assert job["region_materials"][1] == baseline["region_materials"][1]
        check_material(job)
        for bad in (dict(record, axes=[[1, 0, 0], [0, 1, 0], [0, 0, -1]]),
                    dict(record, poisson_ratios=[1.5, .2, .22])):
            try:
                normalized(json.dumps(bad))
            except ValueError:
                pass
            else:
                raise AssertionError("accepted invalid calibrated axes or compliance")

        path = output / "calibrated.FCStd"
        doc.saveAs(str(path))
        App.closeDocument(doc.Name)
        doc = App.openDocument(str(path))
        light = doc.LightMaterial
        assert light.Material == native and json.loads(light.MFEMCalibration) == record
        assert export_job(doc.SolverMFEM) == (job, ids)
        panel = open_panel(light)
        panel.text.clear()
        assert panel.reject()
        assert export_job(doc.SolverMFEM) == (job, ids)

        job_path, result_path = output / "export.job.json", output / "cpu.result.json"
        job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
        with (output / "cpu.log").open("w") as log:
            subprocess.run([str(executable), str(job_path), str(result_path)],
                           stdout=log, stderr=subprocess.STDOUT, check=True, timeout=30)
        result = json.loads(result_path.read_text(encoding="utf-8"))
        assert result["status"] == "converged" and result["device"] == "cpu"
        assert result["node_ids"] == ids

        panel = open_panel(light)
        panel.text.clear()
        assert panel.accept()
        assert export_job(doc.SolverMFEM) == (baseline, ids)
        fit = dict(young_modulus="2.4 GPa", poisson_ratio=.28)
        assert normalized(json.dumps(fit)) == dict(model="isotropic", young_modulus=2400, poisson_ratio=.28)
        panel = open_panel(light)
        panel.text.setPlainText(json.dumps(dict(fit, model="neo_hookean")))
        assert panel.accept()
        assert export_calibration(light, nonlinear=True) == dict(model="neo_hookean", young_modulus=2400,
                                                                  poisson_ratio=.28)
        try:
            export_job(doc.SolverMFEM)
        except ValueError as error:
            assert "neo_hookean calibration requires a nonlinear MFEM job" in str(error)
        else:
            raise AssertionError("linear job accepted a nonlinear calibration")
        print(f"PASS live FreeCAD calibrated material import, editing, unit and axis round trip, "
              f"native fallback and CPU Tet10 solve ({len(ids)} nodes)")
    finally:
        if Gui.Control.activeDialog():
            Gui.Control.closeDialog()
        if doc.Name in App.listDocuments():
            App.closeDocument(doc.Name)
        if previous:
            App.setActiveDocument(previous.Name)
        Gui.Selection.clearSelection()
        for obj, names in selection:
            if names:
                for name in names:
                    Gui.Selection.addSelection(obj, name)
            else:
                Gui.Selection.addSelection(obj)


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
