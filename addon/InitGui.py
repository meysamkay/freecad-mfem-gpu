import FreeCADGui as Gui


class MFEMWorkbench(Gui.Workbench):
    MenuText = "MFEM Solid"
    ToolTip = "Finite-strain solid mechanics with MFEM CPU/CUDA"

    def Initialize(self):
        from mfem_freecad.forming_fatigue import FormingFatigueCommand
        from mfem_freecad.gui import register
        from mfem_freecad.parameter_sweep import ParameterSweepCommand
        from mfem_freecad.thermal_step import ThermalStepCommand

        register()
        Gui.addCommand("MFEM_ThermalStep", ThermalStepCommand())
        Gui.addCommand("MFEM_FormingFatigue", FormingFatigueCommand())
        Gui.addCommand("MFEM_ParameterSweep", ParameterSweepCommand())
        commands = [
            "MFEM_Create",
            "MFEM_Material",
            "MFEM_Displacement",
            "MFEM_Load",
            "MFEM_Contact",
            "MFEM_ContactSet",
            "MFEM_ContactPair",
            "MFEM_SuggestPairs",
            "MFEM_ContactResults",
            "MFEM_Run",
            "MFEM_ThermalStep",
            "MFEM_FormingFatigue",
            "MFEM_ParameterSweep",
            "MFEM_Example",
        ]
        self.appendToolbar("MFEM Solid", commands)
        self.appendMenu("MFEM Solid", commands)

    def GetClassName(self):
        return "Gui::PythonWorkbench"


if "MFEMWorkbench" not in Gui.listWorkbenches():
    Gui.addWorkbench(MFEMWorkbench())

from mfem_freecad.integration import register as register_fem
register_fem()
