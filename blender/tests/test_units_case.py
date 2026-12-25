# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
import pytest
from conftest import heat_case

from moosecase import case as cm
from moosecase import units


def test_units_convert_to_si():
    assert units.to_si("120 degC", "temperature") == pytest.approx(393.15)
    assert units.to_si("32 degF", "temperature") == pytest.approx(273.15)
    assert units.to_si("2 mm", "length") == pytest.approx(0.002)
    assert units.to_si("45 W/(m K)", "thermal_conductivity") == 45
    assert units.to_si("45 W/m/K", "thermal_conductivity") == 45
    assert units.to_si("7.8 g/cm^3", "density") == pytest.approx(7800)
    assert units.to_si("0.5 kJ/(kg K)", "specific_heat") == pytest.approx(500)
    assert units.to_si("1 W/cm²", "heat_flux") == pytest.approx(1e4)
    assert units.to_si(300, "temperature") == 300.0


@pytest.mark.parametrize("value, kind, text", [
    ("45 W/m^2", "thermal_conductivity", "unit of heat flux"),
    ("3 parsec", "length", "not a unit of length"),
    ("-5 K", "temperature", "not possible"),
    (0, "thermal_conductivity", "not possible"),
    ("abc", "length", "not a number"),
    (float("nan"), "length", "not finite"),
    (True, "length", "not true/false"),
])
def test_units_refuse(value, kind, text):
    with pytest.raises(units.UnitError, match=text):
        units.to_si(value, kind)


def test_unusual_value_is_a_warning():
    # 45000 W/(m K): steel entered in W/(km K) by mistake
    assert "unusual" in units.unusual(45000.0, "thermal_conductivity")
    assert units.unusual(45.0, "thermal_conductivity") is None


def _good():
    return heat_case([{"block": "bar", "thermal_conductivity": "45 W/(m K)", "source": "handbook"}],
                     [{"boundary": "hot", "type": "temperature", "value": "127 degC"},
                      {"boundary": "cold", "type": "temperature", "value": 300}])


def test_case_is_normalised_to_si():
    c, issues = cm.normalise(_good(), ["bar"], ["hot", "cold"], 0.2)
    assert c["materials"][0]["thermal_conductivity"] == 45.0
    assert c["boundary_conditions"][0]["value"] == pytest.approx(400.15)
    assert c["mesh"]["order"] == 1
    assert not issues


def _errors(case, *a):
    with pytest.raises(cm.CaseError) as e:
        cm.normalise(case, *a)
    return [i.code for i in e.value.issues if i.level == "error"]


def test_case_errors_are_all_reported():
    c = _good()
    c["materials"][0]["block"] = "other"
    c["boundary_conditions"][1]["boundary"] = "nowhere"
    c["mesh"]["size"] = "2 K"
    codes = _errors(c, ["bar"], ["hot", "cold"])
    assert {"unknown-block", "no-material", "unknown-boundary", "unit"} <= set(codes)


def test_unknown_keys_and_code_like_names_are_refused():
    c = _good()
    c["python"] = "import os"
    assert "unknown-key" in _errors(c)
    c = _good()
    c["materials"][0]["block"] = "a; rm -rf"
    assert "name" in _errors(c)


def test_steady_case_without_fixed_temperature_is_singular():
    c = _good()
    c["boundary_conditions"] = [{"boundary": "hot", "type": "heat_flux", "value": 100}]
    assert "singular" in _errors(c)


def test_transient_needs_density_heat_capacity_and_time():
    c = _good()
    c["physics"] = "heat_conduction_transient"
    codes = _errors(c)
    assert codes.count("missing") >= 4  # density, specific_heat, initial_temperature, time


def test_elasticity_is_named_as_not_available():
    c = _good()
    c["physics"] = "linear_elasticity"
    with pytest.raises(cm.CaseError, match="not available"):
        cm.normalise(c)


def test_missing_source_and_unused_boundary_are_warnings():
    c = _good()
    del c["materials"][0]["source"]
    _, issues = cm.normalise(c, ["bar"], ["hot", "cold", "top"])
    assert {i.code for i in issues} == {"no-source", "unused-boundary"}


def test_diff_lists_changes():
    a, b = _good(), _good()
    b["materials"][0]["thermal_conductivity"] = 50
    b["title"] = "x"
    assert cm.diff(a, b) == ['~ materials[0].thermal_conductivity: "45 W/(m K)" -> 50', '+ title = "x"']
