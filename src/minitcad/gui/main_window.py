"""Desktop controls, configuration state and result presentation."""
from datetime import datetime
from importlib.resources import files
from pathlib import Path
from uuid import uuid4

import yaml
from PySide6.QtCore import QTimer, QUrl, Slot
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QFileDialog, QFormLayout,
    QHBoxLayout, QLabel, QLineEdit, QMainWindow, QPlainTextEdit, QProgressBar,
    QPushButton, QScrollArea, QSplitter, QTabWidget, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QWidget,
)

import minitcad
from .form_model import FormModel
from .plots import ResultPlots
from .worker import SimulationWorker


class MainWindow(QMainWindow):
    def __init__(self, output_root=None):
        super().__init__()
        self.setWindowTitle("MiniTCAD | 1D Silicon PN Junction")
        self.resize(1280, 850)
        self.setMinimumSize(1080, 680)
        self.model = self.worker = self.result = None
        self.paths = ()
        self.error = None
        self._closing = False
        self._valid = False
        self._populating = False
        self.output_root = Path(output_root) if output_root else None
        self.state = "READY"
        root = QWidget()
        self.setCentralWidget(root)
        layout = QVBoxLayout(root)
        title = QLabel("MiniTCAD  /  1D PN Junction Simulator")
        title.setStyleSheet("font-size: 21px; font-weight: 600; padding: 6px")
        layout.addWidget(title)
        self.orientation = QLabel(
            "P(left) → N(right)    |    V_app = V_left − V_right"
            "    |    +V = forward    |    right = 0 V")
        layout.addWidget(self.orientation)
        bar = QHBoxLayout()
        for name, label, callback in (
            ("baseline", "Load baseline", self.load_baseline),
            ("import", "Import YAML", self.import_yaml),
            ("save", "Save YAML (cm)", self.save_yaml),
            ("validate", "Validate", lambda: self.validate_config()),
            ("run", "Run", self.start_simulation),
            ("stop", "Stop", self.stop_simulation),
            ("open", "Open output folder", self.open_output),
        ):
            button = QPushButton(label)
            button.clicked.connect(callback)
            setattr(self, "btn_" + name, button)
            bar.addWidget(button)
        layout.addLayout(bar)
        splitter = QSplitter()
        layout.addWidget(splitter, 1)
        self.input_tabs = QTabWidget()
        splitter.addWidget(self.input_tabs)
        self.form_scroll = QScrollArea()
        self.form_scroll.setWidgetResizable(True)
        self.input_tabs.addTab(self.form_scroll, "Parameters")
        self.editor = QPlainTextEdit()
        self.editor.setPlaceholderText("Import a YAML configuration or load the baseline.")
        self.input_tabs.addTab(self.editor, "Advanced YAML")
        self.output_tabs = QTabWidget()
        splitter.addWidget(self.output_tabs)
        splitter.setSizes([420, 840])
        self.plots = ResultPlots()
        sweep = QWidget()
        sweep_layout = QVBoxLayout(sweep)
        self.result_label = QLabel("No run yet")
        self.result_label.setWordWrap(True)
        sweep_layout.addWidget(self.result_label)
        sweep_layout.addWidget(self.plots.iv, 1)
        self.table = QTableWidget(0, 8)
        self.table.setHorizontalHeaderLabels(
            ["#", "Bias (V)", "Status", "Iterations", "Residual", "Runtime (s)",
             "Solver reason", "Sweep note"])
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.itemSelectionChanged.connect(self.show_selected_attempt)
        sweep_layout.addWidget(self.table, 1)
        self.output_tabs.addTab(sweep, "I-V & Sweep")
        self.output_tabs.addTab(self.plots.profiles, "Profiles · cm units")
        self.report = QPlainTextEdit()
        self.report.setReadOnly(True)
        self.output_tabs.addTab(self.report, "Convergence & Report")
        self.status = QLabel("READY · Import YAML or load the baseline")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        self.progress = QProgressBar()
        self.progress.setTextVisible(False)
        self.progress.setRange(0, 1)
        self.progress.setValue(0)
        layout.addWidget(self.progress)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumHeight(100)
        self.log.setMaximumBlockCount(1000)
        layout.addWidget(self.log)
        self.validation_timer = QTimer(self)
        self.validation_timer.setSingleShot(True)
        self.validation_timer.setInterval(300)
        self.validation_timer.timeout.connect(self.validate_config)
        self.editor.textChanged.connect(self._yaml_edited)
        self._set_state("READY")

    def _busy(self):
        return self.worker is not None

    def _set_state(self, state, detail=""):
        self.state = state
        busy = self._busy()
        self.status.setText(f"{state} · {detail}")
        self.input_tabs.setEnabled(not busy)
        for button in (self.btn_baseline, self.btn_import, self.btn_validate):
            button.setEnabled(not busy)
        self.btn_run.setEnabled(self._valid and not busy)
        self.btn_save.setEnabled(self._valid and not busy)
        self.btn_stop.setEnabled(busy and state == "RUNNING")
        self.btn_open.setEnabled(bool(self.paths) and not busy)
        self.progress.setRange(0, 0 if busy else 1)
        if not busy:
            self.progress.setValue(1 if self.paths else 0)

    def _mark_previous(self):
        if self.result is not None:
            self.result_label.setText(
                f"Previous run · {self.result.decision} · SHA {self.result.config_sha256}")

    def _yaml_edited(self):
        if self._populating:
            return
        self._valid = False
        self.form_scroll.setEnabled(False)
        self._mark_previous()
        self._set_state("INVALID_CONFIG", "Pending YAML validation")
        self.validation_timer.start()

    def _set_editor(self, text):
        self._populating = True
        self.editor.setPlainText(text)
        self._populating = False

    def load_baseline(self):
        self.load_text(files("minitcad.gui").joinpath("baseline.yaml").read_text(encoding="utf-8"))

    def load_text(self, text):
        if self._busy():
            return
        self.validation_timer.stop()
        self._set_editor(text)
        self.form_scroll.setEnabled(False)
        self._mark_previous()
        self.validate_config()

    def load_path(self, path):
        try:
            self.load_text(Path(path).read_text(encoding="utf-8"))
        except Exception as exc:
            self._valid = False
            self._set_state("INVALID_CONFIG", str(exc))

    def import_yaml(self):
        path, _ = QFileDialog.getOpenFileName(self, "Import YAML", "", "YAML (*.yaml *.yml)")
        if path:
            self.load_path(path)

    def validate_config(self, rebuild=True):
        if self._busy():
            return False
        self.validation_timer.stop()
        try:
            model = FormModel(yaml.safe_load(self.editor.toPlainText()))
        except Exception as exc:
            self._valid = False
            self._set_state("INVALID_CONFIG", str(exc))
            return False
        self.model = model
        self._valid = True
        self.form_scroll.setEnabled(True)
        if rebuild:
            self._build_form()
        self._set_state("READY", f"Valid {model.config.input_unit_system} input · SHA "
                        + minitcad.config_fingerprint(model.config))
        return True

    def _build_form(self):
        container = QWidget()
        form = QFormLayout(container)
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        raw, config = self.model.raw, self.model.config
        system = config.input_unit_system
        for text in (f"Input units: {system} · Save normalizes to cm and removes comments.",
                     "Edit region boundaries and segmented mesh arrays in Advanced YAML."):
            label = QLabel(text)
            label.setWordWrap(True)
            form.addRow(label)
        self.controls = {}

        def field(label, path, default, kind=float, options=None):
            value = raw
            try:
                for key in path:
                    value = value[key]
            except (KeyError, IndexError):
                value = default
            if options:
                widget = QComboBox()
                widget.addItems(options)
                widget.setCurrentText(str(value))
                widget.currentTextChanged.connect(lambda text: self._form_edit(path, text, str))
            elif kind is bool:
                widget = QCheckBox()
                widget.setChecked(value)
                widget.toggled.connect(lambda checked: self._form_edit(path, checked, bool))
            else:
                # 显示用紧凑格式：PyYAML 会把 2.0e+15 解析成 float 再直接 str 成
                # 2000000000000000.0，同一份配置里 1e+16 与它看起来像两种写法。
                widget = QLineEdit(f"{value:g}" if isinstance(value, float) else str(value))
                widget.textEdited.connect(lambda text: self._form_edit(path, text, kind))
            self.controls[path] = widget
            label_widget = QLabel(label)
            label_widget.setWordWrap(True)
            form.addRow(label_widget, widget)

        si = system == "si"
        field("Temperature (K)", ("device", "temperature_K"), config.temperature_k)
        field("Length (m)" if si else "Length (cm)",
              ("device", "length_m" if si else "length_cm"),
              config.length_cm / 100 if si else config.length_cm)
        field("Area (m²)" if si else "Area (cm²)",
              ("device", "area_m2" if si else "area_cm2"),
              config.area_cm2 / 10000 if si else config.area_cm2)
        for i, region in enumerate(config.regions):
            density_suffix = "m3" if si else "cm3"
            for name in ("acceptor", "donor"):
                default = getattr(region, name + "_cm3") * (1e6 if si else 1)
                field(f"Region {i + 1} {name} ({'m' if si else 'cm'}⁻³)",
                      ("regions", i, name + "_" + density_suffix), default)
        field("Mesh", ("mesh", "type"), config.mesh.kind,
              options=["uniform", "refined", "segmented"])
        if config.mesh.kind != "segmented":
            field("Nodes", ("mesh", "nodes"), config.mesh.nodes, int)
        if config.mesh.kind == "refined":
            field("Junction refine", ("mesh", "refine"), config.mesh.refine)
        field("Solver", ("solver", "method"), config.solver.method, options=["gummel", "newton"])
        for key in ("tol_residual", "tol_update", "max_iter"):
            field(key, ("solver", key), getattr(config.solver, key), int if key == "max_iter" else float)
        for key in ("start_V", "stop_V", "step_V", "min_step_V", "max_step_V", "grow_factor", "shrink_factor"):
            field(key, ("sweep", key), getattr(config.sweep, key))
        field("Adaptive sweep", ("sweep", "adaptive"), config.sweep.adaptive, bool)
        field("Output units", ("output", "unit_system"), config.output.unit_system, options=["cm", "si"])
        field("Output root (new subfolder each run)", ("output", "directory"), config.output.directory, str)
        self.form_scroll.setWidget(container)

    def _form_edit(self, path, text, kind):
        if self._busy():
            return
        candidate = yaml.safe_load(self.editor.toPlainText())
        try:
            value = kind(text)
        except (ValueError, TypeError):
            value = text  # The public parser supplies the field-specific error.
        target = candidate
        for key in path[:-1]:
            target = target.setdefault(key, {}) if isinstance(target, dict) else target[key]
        target[path[-1]] = value
        if path == ("mesh", "type"):
            mesh = candidate["mesh"]
            if value in ("uniform", "refined"):
                mesh.setdefault("nodes", 201)
            if value == "refined":
                mesh.setdefault("refine", 20.0)
            # Never invent segmented breakpoints or discard the imported arrays.
        self._set_editor(yaml.safe_dump(candidate, sort_keys=False, allow_unicode=True))
        self._mark_previous()
        self.validate_config(rebuild=path == ("mesh", "type"))

    def save_to(self, path):
        if not self.validate_config():
            return False
        try:
            self.model.save(path)
            self.load_text(self.model.yaml_text())
            self.log.appendPlainText(f"Saved canonical cm YAML: {path}")
            return True
        except Exception as exc:
            self._set_state("ERROR", f"Save error: {exc}")
            return False

    def save_yaml(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save canonical cm YAML (comments removed)",
                                             "config.yaml", "YAML (*.yaml *.yml)")
        if path:
            self.save_to(path)

    def start_simulation(self):
        if self._busy() or not self.validate_config():
            return
        root = self.output_root or Path(self.model.config.output.directory).expanduser()
        directory = root.resolve() / f"run_{datetime.now():%Y%m%d_%H%M%S}_{uuid4().hex}"
        self.result = None
        self.paths = ()
        self.error = None
        self.table.setRowCount(0)
        self.report.clear()
        self.result_label.setText("RUNNING · Waiting for completed bias attempts")
        # Clear old curves before the worker uses Matplotlib for the PNG writer.
        self.plots.iv_ax.clear()
        for ax in self.plots.profile_axes:
            ax.clear()
        self.plots.iv.draw()
        self.plots.profiles.draw()
        self.worker = SimulationWorker(self.model.config, directory, self)
        self.worker.progressed.connect(self.on_progress)
        self.worker.run_ready.connect(self.on_run_ready)
        self.worker.output_ready.connect(self.on_output_ready)
        self.worker.failed.connect(self.on_error)
        self.worker.finished.connect(self.on_finished)
        self._set_state("RUNNING", f"Output: {directory}")
        self.worker.start()

    @Slot(float, str)
    def on_progress(self, bias, status):
        message = f"Attempted {bias:.8g} V · {status}"
        self.log.appendPlainText(message)
        self._set_state(self.state, message)

    def stop_simulation(self):
        if self.worker is not None:
            self.worker.request_stop()
            self._set_state("STOP_REQUESTED", "Stopping after current bias attempt; writing outputs next")

    @Slot(object)
    def on_run_ready(self, result):
        self.result = result
        self.result_label.setText(f"{result.decision} · {result.failure_reason or ''} · Writing outputs…")

    @Slot(object)
    def on_output_ready(self, paths):
        self.paths = paths

    @Slot(str)
    def on_error(self, message):
        self.error = message
        self.log.appendPlainText(message)

    @Slot()
    def on_finished(self):
        worker = self.worker
        self.worker = None
        worker.deleteLater()
        if self.result is not None:
            self._render_result()
        state = "ERROR" if self.error or self.result is None else self.result.decision
        detail = self.error or (self.result.failure_reason or "Three outputs written"
                               if self.result else "No result")
        self._set_state(state, detail)
        if self._closing:
            self.close()

    def _render_result(self):
        result = self.result
        self.result_label.setText(f"{result.decision} · {result.failure_reason or ''}\n"
                                 f"Run {result.run_id} · SHA {result.config_sha256}")
        self.plots.show_result(result)
        self.table.setRowCount(len(result.attempts))
        for row, attempt in enumerate(result.attempts):
            solve = attempt.result
            values = [row + 1, f"{attempt.bias_V:.8g}", attempt.status,
                      solve.iterations if solve else "", f"{solve.residual_norm:.4g}" if solve else "",
                      f"{attempt.runtime_s:.4g}", solve.reason if solve else "", attempt.note or ""]
            for column, value in enumerate(values):
                self.table.setItem(row, column, QTableWidgetItem(str(value)))
        self.table.resizeColumnsToContents()
        if result.attempts:
            self.table.selectRow(len(result.attempts) - 1)
        else:
            self.plots.show_attempt(result, None)
        if self.paths:
            try:
                self.report.setPlainText(Path(self.paths[2]).read_text(encoding="utf-8"))
                self.log.appendPlainText("\n".join(self.paths))
            except OSError as exc:
                self.error = f"Report read error: {exc}"
        elif self.error:
            self.report.setPlainText(self.error + "\nComputed result retained; outputs incomplete.")

    def show_selected_attempt(self):
        if self.result is not None and self.worker is None:
            row = self.table.currentRow()
            if 0 <= row < len(self.result.attempts):
                self.plots.show_attempt(self.result, self.result.attempts[row])

    def open_output(self):
        if self.paths:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(Path(self.paths[0]).parent)))

    def closeEvent(self, event):
        if self.worker is not None:
            self._closing = True
            self.stop_simulation()
            event.ignore()
        else:
            self.validation_timer.stop()
            event.accept()
