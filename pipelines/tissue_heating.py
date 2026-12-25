#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Laser heating of perfused tissue: from a device setting to a report.

    python tissue_heating.py --tissue liver --out report-heating/

Stages: (1) the tissue, with every property and its source from the table of
`mrs-mod-biophysics`; (2) the surroundings, a plane section with a Gaussian beam entering one
face and a core held at body temperature; (3) the simulation settings, a sweep over three
irradiances; (4) one moose-rs run each and a self-contained HTML report with the temperature
field, the histories, the damage integral and the thermal dose.

Optical coefficients, irradiances and exposure are illustrative defaults of
`examples/bioheat_ablation.i`. The damage parameters are those of Henriques (1947), derived for
skin, and are used here for liver only so that the pipeline has a complete model: the report
says so. moose-rs is not a medical device; nothing here is clinical evidence.
"""
from __future__ import annotations

import argparse
import html
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib.pyplot as plt  # noqa: E402
from skin_permeation import CSS, ROOT, fig_png, sha, solver, style  # noqa: E402

sys.path.insert(0, str(ROOT / "blender"))
from moosecase import exodus  # noqa: E402  (MIT; reads the Exodus result without NetCDF libraries)

TEMPLATE = ROOT / "examples" / "bioheat_ablation.i"
CELSIUS = 273.15


def make_input(tissue: str, irradiance: float, on_time: float, mu_a: float, beam: float, end: float) -> str:
    text = TEMPLATE.read_text()
    pairs = [
        (r"^(\s*tissue = ).*$", rf"\g<1>{tissue}"),
        (r"^(\s*irradiance = ).*$", rf"\g<1>'if(t<={on_time:g}, {irradiance:g}, 0)'"),
        (r"^(\s*absorption_coefficient = )\S+", rf"\g<1>{mu_a:g}"),
        (r"^(\s*beam_radius = )\S+", rf"\g<1>{beam:g}"),
        (r"^(\s*end_time = ).*$", rf"\g<1>{end:g}"),
    ]
    for pat, new in pairs:
        text, n = re.subn(pat, new, text, flags=re.M)
        if n != 1:
            raise SystemExit(f"error: template has {n} matches of {pat!r}, expected 1")
    return text


def run(text: str, folder: Path):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "heating.i").write_text(text)
    p = subprocess.run([solver(), "-i", "heating.i"], cwd=folder, capture_output=True, text=True)
    (folder / "console.log").write_text(p.stdout + p.stderr)
    csv = folder / "heating_out.csv"
    if p.returncode != 0 or not csv.exists():
        raise SystemExit(f"error: moose-rs failed in {folder}\n{p.stderr[-600:]}")
    rows = [l.split(",") for l in csv.read_text().strip().splitlines()]
    cols = {h: np.array([float(r[i]) for r in rows[1:]]) for i, h in enumerate(rows[0])}
    return cols, exodus.read(folder / "heating_out.e")


def figures(runs, order, mid):
    plt.rcParams.update({"font.size": 10, "font.family": "sans-serif"})
    cols = {order[0]: "#6b8fb8", order[1]: "#d17b0f", order[2]: "#a3271f"}
    out = {}

    res = runs[mid][1]
    xy = res.mesh.coords[:, :2] * 1e3
    quad = res.mesh.blocks[0].conn
    tri = np.concatenate([quad[:, [0, 1, 2]], quad[:, [0, 2, 3]]])
    t = res.nodal["T"][-1] - CELSIUS
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    cf = ax.tricontourf(xy[:, 0], xy[:, 1], tri, t, levels=24, cmap="inferno")
    ax.tricontour(xy[:, 0], xy[:, 1], tri, t, levels=[43, 60], colors=["white", "cyan"], linewidths=1.2)
    ax.set_aspect("equal")
    style(ax, "depth from the surface (mm)", "lateral position (mm)")
    ax.grid(False)
    fig.colorbar(cf, label="temperature (°C)")
    out["field"] = fig_png(fig)

    fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 3.5))
    for k in order:
        c = runs[k][0]
        a.plot(c["time"], c["T_max"] - CELSIUS, color=cols[k], lw=2, label=f"{k:g} W/cm²" if False else f"{k / 1e4:g} W/cm²")
        b.plot(c["time"], c["damaged_area"] * 1e6, color=cols[k], lw=2)
    a.axhline(60, color="#777", lw=0.8, ls="--")
    a.text(2, 61, "60 °C", color="#555", fontsize=9)
    style(a, "time (s)", "peak temperature (°C)")
    style(b, "time (s)", "damaged area of the section (mm²)")
    a.legend(frameon=False, title="irradiance on the axis")
    out["history"] = fig_png(fig)
    return out


def report(args, runs, order, mid, figs, inputs, version, commit):
    row = lambda k: (k, runs[k][0])
    table = "".join(
        f"<tr><td>{k / 1e4:g} W/cm²</td><td class='n'>{c['T_max'].max() - CELSIUS:.1f}</td>"
        f"<td class='n'>{c['damaged_area'][-1] * 1e6:.2f}</td><td class='n'>{c['cem43_max'].max():.3g}</td></tr>"
        for k, c in (row(k) for k in order))
    mc = runs[mid][0]
    blocks = "".join(
        f"<details><summary>input at {k / 1e4:g} W/cm² (SHA-256 {sha(t)[:16]}…)</summary>"
        f"<pre>{html.escape(t)}</pre></details>" for k, t in inputs.items())
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Laser heating of {html.escape(args.tissue)}: moose-rs</title><style>{CSS}</style></head><body><main>
<h1>Laser heating of perfused {html.escape(args.tissue)}</h1>
<p class="sub">Pennes bioheat equation, Arrhenius damage, thermal dose CEM43 · {args.on_time:g} s exposure ·
moose-rs {version} ({commit}) · Gaussian R&amp;D Team</p>

<div class="note"><b>Read this first.</b> Optical coefficients, irradiances and exposure are
illustrative. The damage constants are those of Henriques (1947), measured on skin, not on
{html.escape(args.tissue)}. Thermal properties, perfusion and metabolic heat are the averages of
the IT'IS tissue database (see the module documentation). This is a simulation result, not
clinical evidence and not a treatment plan; moose-rs is not a medical device.</div>

<div class="kpis">
<div class="kpi"><b>{mc['T_max'].max() - CELSIUS:.0f} °C</b><span>peak temperature at {mid / 1e4:g} W/cm²</span></div>
<div class="kpi"><b>{mc['damaged_area'][-1] * 1e6:.1f} mm²</b><span>damaged area of the section at the end</span></div>
<div class="kpi"><b>{mc['cem43_max'].max():.2g}</b><span>peak thermal dose (CEM43 minutes)</span></div></div>

<h2>1. The tissue</h2>
<p>Properties of {html.escape(args.tissue)} come from the built-in table of
<code>mrs-mod-biophysics</code> (<code>TissueProperties</code>), each with its source and a
spread. Perfusion switches off where the damage integral has reached one, as in coagulated
tissue.</p>
<h2>2. The surroundings</h2>
<p>A 40 mm × 40 mm plane section on a 40 × 40 grid. A Gaussian beam of {args.beam * 1e3:g} mm
radius enters the left face at mid-height and is absorbed along its path with
μ<sub>a</sub> = {args.mu_a:g} 1/m (Beer–Lambert). The right face is held at 37 °C, standing for
the surrounding body; the other faces are insulated.</p>
<h2>3. Simulation settings</h2>
<p>Implicit Euler, 2 s steps, {args.end:g} s in total, three irradiances on the axis. The damage
integral and the dose advance by the step size times the rate at the end of the step: exact for
a constant temperature, first order otherwise.</p>

<h2>4. Results</h2>
<table><tr><th>Irradiance</th><th class="n">Peak T (°C)</th><th class="n">Damaged area (mm²)</th>
<th class="n">Peak CEM43</th></tr>{table}</table>
<figure><img alt="temperature field" src="data:image/png;base64,{figs['field']}">
<figcaption>Temperature at the end of the run at {mid / 1e4:g} W/cm². White: 43 °C, cyan: 60 °C.</figcaption></figure>
<figure><img alt="histories" src="data:image/png;base64,{figs['history']}">
<figcaption>Peak temperature and damaged area over time for the three irradiances.</figcaption></figure>

<h2>5. Limits</h2>
<ul><li>Two dimensions: a section, not a volume. The damaged area is an area.</li>
<li>Constant properties: no change of optical, thermal or perfusion properties with
temperature or coagulation except the perfusion switch; no water loss, vaporisation or carbonisation
above 100 °C. Peak values above that are not meaningful physically.</li>
<li>Damage kinetics of skin applied to another tissue.</li>
<li>Not compared with a measurement.</li></ul>

<h2>6. Reproduction</h2>
<p>The inputs below are <code>examples/bioheat_ablation.i</code> with five lines changed by the pipeline.</p>
{blocks}
</main></body></html>"""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tissue", default="liver")
    ap.add_argument("--irradiance", type=float, nargs=3, default=[3e4, 5e4, 8e4], help="W/m^2")
    ap.add_argument("--on-time", type=float, default=90.0)
    ap.add_argument("--mu-a", type=float, default=100.0)
    ap.add_argument("--beam", type=float, default=3e-3)
    ap.add_argument("--end", type=float, default=120.0)
    ap.add_argument("--out", type=Path, default=Path("report-heating"))
    args = ap.parse_args()

    order = sorted(args.irradiance)
    mid = order[1]
    runs, inputs = {}, {}
    for k in order:
        inputs[k] = make_input(args.tissue, k, args.on_time, args.mu_a, args.beam, args.end)
        runs[k] = run(inputs[k], args.out / "runs" / f"{k:g}")
        c = runs[k][0]
        print(f"  {k / 1e4:g} W/cm2: peak {c['T_max'].max() - CELSIUS:.1f} C, "
              f"damaged {c['damaged_area'][-1] * 1e6:.2f} mm2")
    ver = subprocess.run([solver(), "--version"], capture_output=True, text=True).stdout
    version = (re.search(r"Version:\s*(\S+)", ver) or [None, "?"])[1]
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip() or "unknown"
    figs = figures(runs, order, mid)
    out = args.out / "index.html"
    out.write_text(report(args, runs, order, mid, figs, inputs, version, commit))
    print("wrote", out)


if __name__ == "__main__":
    sys.exit(main())
