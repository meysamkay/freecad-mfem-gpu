# SPDX-License-Identifier: MIT
"""FreeCAD FEM Check → Prepare → Solve → Results framework adapter."""

import json
import subprocess
import threading

import FreeCAD as App
from femsolver import run
from PySide import QtCore

from .bridge import export_job
from .native_loads import check_restraints
from .runner import Run


class _DocumentThread(QtCore.QObject):
    """FEM tasks run on Python threads. GUI and document work belongs to Qt."""

    requested = QtCore.Signal(object)

    def __init__(self):
        super().__init__()
        self.requested.connect(self.invoke, QtCore.Qt.BlockingQueuedConnection)

    @QtCore.Slot(object)
    def invoke(self, operation):
        operation()


class _Stage(run.BaseTask):
    def __init__(self, operation, dispatcher=None):
        super().__init__()
        self.operation = operation
        self.dispatcher = dispatcher

    def run(self):
        if self.dispatcher is None or QtCore.QThread.currentThread() == self.dispatcher.thread():
            self.execute()
        else:
            self.dispatcher.requested.emit(self.execute)

    def execute(self):
        if self.aborted:
            return
        try:
            self.operation(self)
        except Exception as error:
            if not self.aborted:
                self.report.error(str(error))
                self.fail()


class Machine(run.Machine):
    """Use the standard FEM task sequence, report, working directory and abort signals."""

    def __init__(self, solver, directory, testmode=False):
        dispatcher = _DocumentThread() if App.GuiUp else None
        super().__init__(solver, directory, _Stage(self._check, dispatcher), _Stage(self._write),
                         _Stage(self._solve), _Stage(self._import, dispatcher), testmode)
        self.current = None
        self._result = None
        self.message = ""
        self._importing = False
        # FreeCAD's task.Thread clears running on a separate observer *after*
        # its worker exits. A second Run Solver must not see a stale busy flag.
        self._stopped = threading.Event()
        self._stopped.set()
        self.signalStarting.add(self._stopped.clear)
        self.signalStopped.add(self._stopped.set)

    def _check(self, task):
        self.message = "Checking the analysis…"
        self.current = None
        self.solver.Document.recompute()
        job, ids = export_job(self.solver)
        check_restraints(job, ids)
        self.current = Run(self.solver, job, ids, self.directory)
        task.pushStatus(f"MFEM {job['device'].upper()} · {len(ids)} nodes · {len(job['elements'])} elements\n")

    def _write(self, task):
        self.message = "Writing solver input…"
        self.current.prepare()
        task.pushStatus(f"Run files: {self.current.directory}\n")

    def _solve(self, task):
        files = self.current
        self.message = f"Solving on {files.job['device'].upper()}…"
        self._result = None
        command = [str(files.executable), str(files.input), str(files.output)]
        with files.log.open("w", encoding="utf-8") as log, subprocess.Popen(
                command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, encoding="utf-8", errors="replace") as process:
            def cancel():
                if process.poll() is None:
                    process.terminate()
                    # A backend stuck inside a library call may not reach the
                    # next cancellation check. Don't wait on the GUI thread.
                    timer = threading.Timer(3, process.kill)
                    timer.daemon = True
                    timer.start()

            task.signalAbort.add(cancel)
            try:
                if task.aborted:
                    cancel()
                for line in process.stdout:
                    log.write(line)
                    if not line.startswith("{"):
                        task.pushStatus(line)
                    if line.startswith("{"):
                        try:
                            row = json.loads(line)
                            if "step" in row and "steps" in row:
                                self.message = f"Solving increment {row['step']} of {row['steps']}…"
                        except (ValueError, TypeError):
                            pass
                code = process.wait()
            finally:
                task.signalAbort.discard(cancel)
                if process.poll() is None:
                    process.kill()
        if not task.aborted:
            self._result = files.read_result(code)

    def _import(self, task):
        self.message = "Importing the mechanical result…"
        self._importing = True
        try:
            accepted = self.current.accept(self._result)
        finally:
            self._importing = False
            self._result = None
        task.pushStatus(f"Converged. Imported {accepted.Label}.\n")
        App.Console.PrintMessage(f"MFEM converged. Run files: {self.current.directory}\n")
        self.current = None

    def reset(self, newState=run.CHECK):
        # FEM's document observer also sees changes to the solver's result links.
        if not self._importing:
            # A completed solve releases its mesh snapshot. Rebuild the input
            # in a fresh directory even if a caller requests only a rerun.
            super().reset(run.CHECK if self.current is None else newState)

    def join(self):
        # Run Solver always calls join(), even in the GUI. Keep the event loop
        # alive for cancellation and for the document stages queued above.
        if App.GuiUp and self.running and QtCore.QThread.currentThread() == self.check.dispatcher.thread():
            import FreeCADGui as Gui
            from PySide import QtWidgets

            progress = QtWidgets.QProgressDialog("Checking the analysis…", "Cancel solve", 0, 0,
                                                 Gui.getMainWindow())
            progress.setWindowTitle("Solver MFEM")
            progress.setWindowModality(QtCore.Qt.WindowModal)
            progress.canceled.connect(self.abort)
            loop = QtCore.QEventLoop()
            timer = QtCore.QTimer()

            def update():
                if not self.running:
                    loop.quit()
                elif self.message and not self.aborted:
                    progress.setLabelText(self.message)

            timer.timeout.connect(update)
            timer.start(50)
            progress.show()
            loop.exec()
            timer.stop()
            progress.hide()
            progress.deleteLater()
        super().join()
        self._stopped.wait()
