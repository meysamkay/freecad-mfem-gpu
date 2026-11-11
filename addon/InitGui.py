import FreeCADGui as Gui


class MFEMWorkbench(Gui.Workbench):
    MenuText = "MFEM Solid"
    ToolTip = "Finite-strain solid mechanics with MFEM CPU/CUDA"

    def Initialize(self):
        from mfem_freecad.gui import register

        register()
        commands = [
            "MFEM_Create",
            "MFEM_Displacement",
            "MFEM_Load",
            "MFEM_Contact",
            "MFEM_Run",
            "MFEM_Example",
        ]
        self.appendToolbar("MFEM Solid", commands)
        self.appendMenu("MFEM Solid", commands)

    def GetClassName(self):
        return "Gui::PythonWorkbench"


Gui.addWorkbench(MFEMWorkbench())
