from copy import deepcopy
from pathlib import Path

import pytest
import yaml
import minitcad
from minitcad.gui.form_model import FormModel

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
BASELINE = EXAMPLES / "pn_baseline_0_to_030.yaml"


def test_form_edits_preserve_advanced_settings_and_regions(tmp_path):
    model = FormModel.from_file(BASELINE)
    before = deepcopy(model.raw)
    model.apply_changes({("solver", "method"): "newton", ("regions", 0, "acceptor_cm3"): 2e16})
    assert model.raw["regions"][1:] == before["regions"][1:]
    for key in ("normalization", "contacts", "material", "sweep", "mesh"):
        assert model.raw[key] == before[key]
    sha = minitcad.config_fingerprint(model.config)
    model.save(tmp_path / "saved.yaml")
    assert minitcad.config_fingerprint(minitcad.load_config(tmp_path / "saved.yaml")) == sha


@pytest.mark.parametrize("mesh", [
    {"type": "refined", "nodes": 201, "refine": 17},
    {"type": "segmented", "breakpoints": [0, 2.5e-4, 1e-3], "per_segment_nodes": [51, 151]},
])
def test_nonuniform_mesh_and_adaptive_options_survive_edit_and_save(mesh, tmp_path):
    raw = FormModel.from_file(EXAMPLES / "pn_newton_adaptive_0_to_030.yaml").raw
    raw["mesh"] = mesh
    model = FormModel(raw)
    sweep = deepcopy(model.raw["sweep"])
    model.apply_changes({("solver", "method"): "gummel"})
    assert model.raw["mesh"] == mesh
    assert model.raw["sweep"] == sweep
    sha = minitcad.config_fingerprint(model.config)
    model.save(tmp_path / "mesh.yaml")
    assert minitcad.config_fingerprint(model.config) == sha


def test_si_save_uses_cm_but_keeps_physics(tmp_path):
    model = FormModel.from_file(EXAMPLES / "pn_left_p_right_n_si.yaml")
    before = model.config
    model.save(tmp_path / "si.yaml")
    after = model.config
    assert model.raw["units"]["system"] == "cm"
    for name in ("length_cm", "area_cm2", "regions", "material", "solver", "sweep", "normalization"):
        assert getattr(after, name) == getattr(before, name)


@pytest.mark.parametrize("path,value", [
    (("device", "temperature_K"), -10),
    (("units", "system"), "foo"),
    (("device", "orientation"), "n_left_p_right"),
    (("contacts", "right_voltage_V"), 1),
    (("sweep", "adaptiv"), True),
    (("normalization", "reference_mobility_cm2_per_Vs"), 1000),
])
def test_invalid_edit_is_rejected_transactionally(path, value):
    model = FormModel.from_file(BASELINE)
    before = deepcopy(model.raw)
    with pytest.raises((ValueError, KeyError)):
        model.apply_changes({path: value})
    assert model.raw == before


def test_missing_normalization_and_malformed_yaml_are_rejected():
    model = FormModel.from_file(BASELINE)
    with pytest.raises(ValueError):
        model.apply_changes({("normalization",): {}})
    with pytest.raises(yaml.YAMLError):
        model.replace_advanced_yaml("mesh: [")
