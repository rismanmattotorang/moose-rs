# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Quantities of a case: SI inside, a small set of spelled-out units at the door.

A value is a number, taken as SI (kelvin for temperatures), or a string such as
``"45 W/(m K)"`` or ``"120 degC"``. A unit of the wrong kind is an error; a value outside the
range that is usual for its kind is a warning, because a wrong unit is the most common way to
get a wrong result that looks right.
"""

from __future__ import annotations

import math
import re

#: kind -> (SI unit, {spelling: (factor, offset)}), value_SI = value * factor + offset
_U = {
    "temperature": ("K", {"K": (1, 0), "degC": (1, 273.15), "C": (1, 273.15), "degF": (5 / 9, 459.67 * 5 / 9)}),
    "temperature_difference": ("K", {"K": (1, 0), "degC": (1, 0)}),
    "length": ("m", {"m": (1, 0), "cm": (1e-2, 0), "mm": (1e-3, 0), "um": (1e-6, 0), "in": (0.0254, 0)}),
    "time": ("s", {"s": (1, 0), "ms": (1e-3, 0), "min": (60, 0), "h": (3600, 0)}),
    "thermal_conductivity": ("W/(m.K)", {"W/(m.K)": (1, 0), "W/m/K": (1, 0), "W/m.K": (1, 0),
                                         "mW/(m.K)": (1e-3, 0), "W/(cm.K)": (100, 0), "W/(mm.K)": (1000, 0)}),
    "density": ("kg/m^3", {"kg/m^3": (1, 0), "g/cm^3": (1000, 0), "g/mL": (1000, 0), "kg/L": (1000, 0)}),
    "specific_heat": ("J/(kg.K)", {"J/(kg.K)": (1, 0), "J/kg/K": (1, 0), "kJ/(kg.K)": (1000, 0),
                                   "J/(g.K)": (1000, 0)}),
    "heat_flux": ("W/m^2", {"W/m^2": (1, 0), "kW/m^2": (1000, 0), "W/cm^2": (1e4, 0), "mW/cm^2": (10, 0),
                            "W/mm^2": (1e6, 0)}),
    "heat_transfer_coefficient": ("W/(m^2.K)", {"W/(m^2.K)": (1, 0), "W/m^2/K": (1, 0),
                                                "kW/(m^2.K)": (1000, 0)}),
    "volumetric_heat_source": ("W/m^3", {"W/m^3": (1, 0), "kW/m^3": (1000, 0), "W/cm^3": (1e6, 0),
                                         "mW/mm^3": (1e6, 0), "W/mm^3": (1e9, 0)}),
    "pressure": ("Pa", {"Pa": (1, 0), "kPa": (1e3, 0), "MPa": (1e6, 0), "GPa": (1e9, 0)}),
    "dimensionless": ("", {"": (1, 0), "1": (1, 0)}),
}

#: kind -> (smallest allowed, largest allowed, usual low, usual high); None: no bound
_RANGE = {
    "temperature": (0.0, None, 150.0, 4000.0),
    "length": (0.0, None, 1e-7, 1e3),
    "time": (0.0, None, None, None),
    "thermal_conductivity": (0.0, None, 0.01, 2500.0),  # aerogel .. diamond
    "density": (0.0, None, 0.05, 23000.0),  # hydrogen gas .. osmium
    "specific_heat": (0.0, None, 100.0, 15000.0),
    "heat_transfer_coefficient": (0.0, None, 0.5, 2e5),
    "pressure": (None, None, None, None),
}
#: kinds whose value may be zero
_ZERO_OK = {"temperature_difference", "heat_flux", "volumetric_heat_source", "pressure", "dimensionless",
            "heat_transfer_coefficient", "time"}

_NUMBER = re.compile(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*?)\s*$")


class UnitError(ValueError):
    pass


def kinds() -> list[str]:
    return sorted(_U)


def si_unit(kind: str) -> str:
    return _U[kind][0]


def _normal(unit: str) -> str:
    u = unit.strip().replace("°", "deg").replace("µ", "u").replace("μ", "u")
    u = u.replace("²", "^2").replace("³", "^3").replace("**", "^")
    u = u.replace("·", ".").replace("*", ".")
    u = re.sub(r"\s*/\s*", "/", u)
    u = re.sub(r"\s+", ".", u)
    return u.replace("(.", "(").replace(".)", ")")


def to_si(value, kind: str) -> float:
    """The value in SI. Raises `UnitError` for a unit of another kind, text that is not a
    quantity, or a number that is not finite."""
    if kind not in _U:
        raise UnitError(f"unknown kind of quantity '{kind}'")
    if isinstance(value, bool):
        raise UnitError("a quantity must be a number or a string with a unit, not true/false")
    if isinstance(value, (int, float)):
        x = float(value)
    elif isinstance(value, str):
        m = _NUMBER.match(value)
        if not m:
            raise UnitError(f"'{value}' is not a number followed by a unit")
        x = float(m.group(1))
        unit = _normal(m.group(2))
        table = _U[kind][1]
        if unit and unit not in table:
            other = [k for k, (_, t) in _U.items() if unit in t and k != kind]
            hint = f" (that is a unit of {other[0].replace('_', ' ')})" if other else ""
            raise UnitError(
                f"'{m.group(2)}' is not a unit of {kind.replace('_', ' ')}{hint}; "
                f"accepted: {', '.join(k for k in table if k)}"
            )
        if unit:
            factor, offset = table[unit]
            x = x * factor + offset
    else:
        raise UnitError(f"a quantity must be a number or a string with a unit, not {type(value).__name__}")
    if not math.isfinite(x):
        raise UnitError("the value is not finite")
    lo, hi = _RANGE.get(kind, (None, None, None, None))[:2]
    if lo is not None and (x < lo or (x == lo and kind not in _ZERO_OK)):
        raise UnitError(f"a {kind.replace('_', ' ')} of {x:g} {si_unit(kind)} is not possible")
    if hi is not None and x > hi:
        raise UnitError(f"a {kind.replace('_', ' ')} of {x:g} {si_unit(kind)} is not possible")
    return x


def unusual(x: float, kind: str) -> str | None:
    """A sentence if `x` (SI) is outside the usual range of its kind, else None."""
    r = _RANGE.get(kind)
    if not r:
        return None
    lo, hi = r[2], r[3]
    if (lo is not None and x < lo) or (hi is not None and x > hi):
        span = f"{lo:g} to {hi:g}" if lo is not None and hi is not None else (f"above {lo:g}" if hi is None else f"below {hi:g}")
        return (
            f"{x:g} {si_unit(kind)} is unusual for a {kind.replace('_', ' ')} "
            f"(usual: {span} {si_unit(kind)}); check the unit"
        )
    return None
