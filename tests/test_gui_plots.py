from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("PySide6")
from minitcad.gui.plots import ResultPlots
from minitcad.simulation.diagnostics import fields_for_attempt
from minitcad.simulation.run_result import Attempt
import minitcad


def test_plots_match_real_diagnostics_and_exclude_failed_attempt(qapp):
    config = minitcad.load_config(Path(__file__).resolve().parents[1] / "examples/pn_baseline_0_to_030.yaml")
    real = minitcad.run(config)
    failed = Attempt(.35, "FAIL")
    result = replace(real, attempts=(*real.attempts, failed), decision="REJECTED")
    plots = ResultPlots()
    plots.show_result(result)
    line = plots.iv_ax.lines[0]
    assert list(line.get_xdata()) == [a.bias_V for a in result.successful]
    fields = fields_for_attempt(config, real.device, real.successful[-1])
    assert line.get_ydata()[-1] == fields.terminal_current_A(config.area_cm2)
    plots.show_attempt(result, result.successful[-1])
    np.testing.assert_array_equal(plots.profile_axes[2].lines[0].get_xdata(), fields.edge.position_cm)
    assert len(plots.profile_axes[0].lines[0].get_xdata()) == config.mesh.nodes
    assert len(plots.profile_axes[2].lines[0].get_xdata()) == config.mesh.nodes - 1
    plots.show_attempt(result, failed)
    assert all(not ax.lines for ax in plots.profile_axes)
