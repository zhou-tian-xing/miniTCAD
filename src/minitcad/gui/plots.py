"""Read existing diagnostics; all display axes use cm engineering units."""
from PySide6 import QtCore  # noqa: F401 -- select PySide6 before Matplotlib chooses a Qt binding
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

from minitcad.simulation.diagnostics import fields_for_attempt


def draw_iv(ax, result):
    ax.clear()
    fields = [fields_for_attempt(result.config, result.device, a) for a in result.successful]
    fields = [f for f in fields if f is not None]
    if fields:
        ax.plot([f.bias_V for f in fields],
                [f.terminal_current_A(result.config.area_cm2) for f in fields], "o-")
    else:
        ax.text(.5, .5, "No accepted bias points", ha="center", transform=ax.transAxes)
    ax.set(xlabel="Voltage (V)", ylabel="Current (A)", title="I-V / accepted biases")
    ax.grid(alpha=.25)


def draw_profiles(axes, result, attempt):
    for ax in axes:
        ax.clear()
    fields = None if attempt is None or attempt.status != "PASS" else fields_for_attempt(
        result.config, result.device, attempt)
    if fields is None:
        for ax in axes:
            ax.text(.5, .5, "No converged state for selected attempt", ha="center",
                    transform=ax.transAxes, fontsize=8)
        return
    x = result.device.mesh.x_nodes_cm
    edge = fields.edge
    axes[0].plot(x, fields.node.phi_V)
    axes[0].set(ylabel="Potential (V)")
    axes[1].semilogy(x, fields.node.n_cm3, label="n")
    axes[1].semilogy(x, fields.node.p_cm3, label="p")
    axes[1].set(ylabel="Density (cm^-3)")
    axes[1].legend()
    axes[2].plot(edge.position_cm, edge.E_V_cm)
    axes[2].set(ylabel="Electric field (V/cm)")
    for values, label in ((edge.jn_A_cm2, "Jn"), (edge.jp_A_cm2, "Jp"),
                          (edge.jtotal_A_cm2, "Jtotal")):
        axes[3].plot(edge.position_cm, values, label=label)
    axes[3].set(ylabel="Current density (A/cm^2)")
    axes[3].legend()
    for ax in axes:
        ax.set_xlabel("Position (cm)")
        ax.grid(alpha=.25)


class ResultPlots:
    def __init__(self):
        self.iv = FigureCanvasQTAgg(Figure(figsize=(6, 3), layout="constrained"))
        self.iv_ax = self.iv.figure.subplots()
        self.profiles = FigureCanvasQTAgg(Figure(figsize=(7, 6), layout="constrained"))
        self.profile_axes = self.profiles.figure.subplots(2, 2).ravel()

    def show_result(self, result):
        draw_iv(self.iv_ax, result)
        self.iv.draw_idle()

    def show_attempt(self, result, attempt):
        draw_profiles(self.profile_axes, result, attempt)
        self.profiles.draw_idle()
