"""The only GUI calculation path: public API in a cooperatively stopped QThread."""
from pathlib import Path
from threading import Event

from PySide6.QtCore import QThread, Signal

import minitcad


class SimulationWorker(QThread):
    progressed = Signal(float, str)
    run_ready = Signal(object)
    output_ready = Signal(object)
    failed = Signal(str)

    def __init__(self, config, output_dir, parent=None):
        super().__init__(parent)
        self.config = config
        self.output_dir = Path(output_dir)
        self._stop = Event()

    def request_stop(self):
        self._stop.set()

    def run(self):
        try:
            result = minitcad.run(
                self.config,
                progress=self.progressed.emit,
                should_stop=self._stop.is_set,
            )
        except Exception as exc:
            self.failed.emit(f"Configuration / solver error: {type(exc).__name__}: {exc}")
            return
        self.run_ready.emit(result)
        try:
            paths = minitcad.write_required_outputs(result, str(self.output_dir), overwrite=False)
        except Exception as exc:
            self.failed.emit(f"Output error: {type(exc).__name__}: {exc}")
            return
        self.output_ready.emit(paths)
