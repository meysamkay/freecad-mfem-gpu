# SPDX-License-Identifier: MIT
"""Cross-check the saved Job Control model using FreeCAD's CalculiX writer and solver."""

from pathlib import Path
import sys

import FreeCAD as App
from femtools import ccxtools
from femtools.membertools import get_mesh_to_solve


def check(folder):
    doc = App.openDocument(str(folder / "QuadraticCantilever.FCStd"))
    try:
        solver, analysis = doc.SolverMFEM, doc.Active
        ccx = next(obj for obj in analysis.Group if obj.Name.startswith("SolverCcx"))
        assert get_mesh_to_solve(analysis) == (solver.Mesh, "")
        result = solver.LastResultObject
        reference = dict(zip(result.NodeNumbers, result.DisplacementVectors, strict=True))
        assert max(result.DisplacementLengths) > 0
        work = folder / "ccx"
        work.mkdir(exist_ok=True)
        fea = ccxtools.FemToolsCcx(analysis=analysis, solver=ccx)
        fea.update_objects()
        fea.setup_working_dir(str(work))
        fea.setup_ccx()
        assert not (error := fea.check_prerequisites()), error
        fea.write_inp_file()
        assert fea.ccx_run() == 0
        fea.load_results()
        ccx_result = next(obj for obj in analysis.Group if obj.isDerivedFrom("Fem::FemResultObject")
                          and not hasattr(obj, "SolverDiagnostics"))
        assert set(ccx_result.NodeNumbers) == set(reference)
        difference = max((v - reference[i]).Length for i, v in
                         zip(ccx_result.NodeNumbers, ccx_result.DisplacementVectors, strict=True))
        # CCX stores six significant digits for displacement in its FRD file.
        assert difference < 1e-9, difference
        print(f"PASS same native analysis in CalculiX and MFEM. Maximum displacement difference "
              f"{difference:.4g} mm over {len(reference)} nodes.")
    finally:
        App.closeDocument(doc.Name)


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
