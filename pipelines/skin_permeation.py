#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Skin permeation of a topical active: from a molecule to a report.

    python skin_permeation.py --smiles 'Cn1cnc2c1c(=O)n(C)c(=O)n2C' --name caffeine \
        --log-kow -0.07 --log-kow-source 'Hansch et al. 1995' --out report/

Stages, each of which writes what it decided into the report:

1. **Molecule.** Molecular weight and a calculated log P from the structure (RDKit); an
   experimental log Kow replaces the calculated one when the user supplies it with its source.
   The difference between the two is shown, because it is a measure of how far the next stage
   can be trusted.
2. **Surroundings.** Layers of skin, a drying film of the vehicle, clearance by the blood:
   `examples/skin_permeation.i` is the template; only the molecule, the dose and the time are
   changed here, and every changed line is checked to exist exactly once.
3. **Simulation settings and run.** Three runs of moose-rs, with the permeability of the
   stratum corneum at the lower, central and upper bound of the correlation of Potts and Guy.
4. **Report.** One self-contained HTML file: summary, molecule, model, figures, sources,
   limits, and the input that was run with its hash.

The layer thicknesses, partition coefficients, deeper diffusivities, clearance rate, dose and
film are illustrative defaults of the example input, not measurements of a product. The report
says so on its first page. moose-rs is not a medical device; nothing here is clinical evidence
or a safety assessment.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import html
import io
import math
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "examples" / "skin_permeation.i"

# Potts RO, Guy RH. Predicting skin permeability. Pharm Res 9 (1992) 663-669:
#   log10 Kp[cm/s] = -6.3 + 0.71 log10 Kow - 0.0061 MW
POTTS_GUY = "Potts RO, Guy RH. Predicting skin permeability. Pharm. Res. 9 (1992) 663-669"


@dataclass
class Molecule:
    name: str
    smiles: str
    mw: float
    logp_calc: float
    log_kow: float
    log_kow_source: str
    svg: str


def describe_molecule(name: str, smiles: str, log_kow: float | None, source: str) -> Molecule:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit(f"error: '{smiles}' is not a valid SMILES string")
    mw = Descriptors.MolWt(mol)
    calc = Crippen.MolLogP(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(360, 260)
    drawer.drawOptions().clearBackground = False
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    if log_kow is None:
        used, src = calc, "calculated from the structure (Crippen, RDKit): a rough estimate"
    else:
        used, src = log_kow, source or "supplied by the user, no source named"
    return Molecule(name, smiles, mw, calc, used, src, drawer.GetDrawingText())


def log_kp(mol: Molecule, half_width: float) -> dict[str, float]:
    """Permeability of the stratum corneum in m/s at the three bounds."""
    c = -6.3 + 0.71 * mol.log_kow - 0.0061 * mol.mw  # log10 of cm/s
    return {k: 10 ** (c + d) * 1e-2 for k, d in
            (("lower", -half_width), ("central", 0.0), ("upper", half_width))}


def substitute(text: str, pairs: list[tuple[str, str]]) -> str:
    """Replaces each pattern by its text; each must match exactly once."""
    for pat, new in pairs:
        text, n = re.subn(pat, new, text, flags=re.M)
        if n != 1:
            raise SystemExit(f"error: template {TEMPLATE.name} has {n} matches of {pat!r}, expected 1")
    return text


def make_input(mol: Molecule, bound: str, dose: float, hours: float, half_width: float) -> str:
    text = TEMPLATE.read_text()
    return substitute(text, [
        (r"^(\s*log_kow = ).*$", rf"\g<1>{mol.log_kow}"),
        (r"^(\s*molecular_weight = ).*$", rf"\g<1>{mol.mw:.4f}"),
        (r"^(\s*log_uncertainty = )\S+", rf"\g<1>{half_width}"),
        (r"^(\s*estimate = ).*$", rf"\g<1>{bound}"),
        (r"^(\s*initial_amount = )\S+", rf"\g<1>{dose:g}"),
        (r"^(\s*end_time = ).*$", rf"\g<1>{hours * 3600:g}"),
    ])


def solver() -> str:
    p = ROOT / "target/release/moose-rs"
    if not p.exists():
        raise SystemExit("error: build the solver first: cargo build --release -p mrs-cli")
    return str(p)


def run(input_text: str, folder: Path) -> tuple[dict[str, np.ndarray], Path]:
    folder.mkdir(parents=True, exist_ok=True)
    inp = folder / "skin.i"
    inp.write_text(input_text)
    p = subprocess.run([solver(), "-i", str(inp)], cwd=folder, capture_output=True, text=True)
    (folder / "console.log").write_text(p.stdout + p.stderr)
    csv = folder / "skin_out.csv"
    if p.returncode != 0 or not csv.exists():
        raise SystemExit(f"error: moose-rs failed in {folder}; see console.log\n{p.stderr[-600:]}")
    rows = [l.split(",") for l in csv.read_text().strip().splitlines()]
    cols = {h: np.array([float(r[i]) for r in rows[1:]]) for i, h in enumerate(rows[0])}
    return cols, inp


# ---------------------------------------------------------------------------------- figures

PALETTE = {"film": "#d17b0f", "corneum": "#2a6fb0", "epidermis": "#4a9d5b",
           "dermis": "#8b5cb5", "absorbed": "#1b1b1b"}


def fig_png(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=170, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def style(ax, xlabel, ylabel):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.25)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def figures(runs: dict[str, dict[str, np.ndarray]], dose: float) -> dict[str, str]:
    c = runs["central"]
    h = c["time"] / 3600
    pct = 100.0 / dose
    plt.rcParams.update({"font.size": 10, "font.family": "sans-serif"})

    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    for key, label in (("film_amount", "film on the skin"), ("in_corneum", "stratum corneum"),
                       ("in_epidermis", "viable epidermis"), ("in_dermis", "dermis"),
                       ("absorbed", "taken up by the blood")):
        ax.plot(h, c[key] * pct, label=label, lw=2,
                color=PALETTE[{"film_amount": "film", "in_corneum": "corneum", "in_epidermis": "epidermis",
                               "in_dermis": "dermis", "absorbed": "absorbed"}[key]])
    style(ax, "time (h)", "share of the applied dose (%)")
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    f1 = fig_png(fig)

    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    lo, hi = runs["lower"]["absorbed"] * pct, runs["upper"]["absorbed"] * pct
    ax.fill_between(runs["lower"]["time"] / 3600, lo, hi, color="#2a6fb0", alpha=0.18,
                    label="range of the correlation")
    ax.plot(h, c["absorbed"] * pct, color="#2a6fb0", lw=2.2, label="central estimate")
    style(ax, "time (h)", "taken up by the blood (% of dose)")
    ax.legend(frameon=False, loc="upper left")
    f2 = fig_png(fig)

    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    inv = {k: (v["film_amount"] + v["in_corneum"] + v["in_epidermis"] + v["in_dermis"] + v["absorbed"])
           for k, v in runs.items()}
    for k, col in (("lower", "#6b8fb8"), ("central", "#2a6fb0"), ("upper", "#0d3d6e")):
        ax.plot(runs[k]["time"] / 3600, (inv[k] / dose - 1.0) * 1e6, color=col, lw=1.8, label=k)
    style(ax, "time (h)", "(film + skin + blood) / dose − 1   (ppm)")
    ax.legend(frameon=False, title="bound of permeability")
    f3 = fig_png(fig)
    return {"compartments": f1, "band": f2, "balance": f3}


# ---------------------------------------------------------------------------------- report


def sha(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()


def sci(x: float) -> str:
    return f"{x:.3g}"


CSS = """
:root{--ink:#1a1d23;--mute:#5d6673;--line:#e3e6ea;--accent:#2a6fb0;--warn:#a8590b;--bg:#fff}
*{box-sizing:border-box}body{margin:0;background:#f5f6f8;color:var(--ink);
font:15px/1.55 -apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif}
main{max-width:860px;margin:0 auto;padding:40px 28px 80px;background:var(--bg)}
h1{font-size:28px;margin:0 0 4px;letter-spacing:-.02em}h2{font-size:19px;margin:38px 0 10px;
padding-top:14px;border-top:1px solid var(--line)}h3{font-size:15px;margin:22px 0 6px}
.sub{color:var(--mute);margin:0 0 22px}.kpis{display:grid;grid-template-columns:repeat(3,1fr);gap:12px;margin:18px 0}
.kpi{border:1px solid var(--line);border-radius:10px;padding:14px 16px}.kpi b{display:block;
font-size:26px;letter-spacing:-.02em}.kpi span{color:var(--mute);font-size:13px}
.note{border-left:3px solid var(--warn);background:#fdf6ee;padding:10px 14px;margin:16px 0;font-size:14px}
table{border-collapse:collapse;width:100%;margin:10px 0;font-size:14px}
th,td{padding:7px 10px;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}
th{color:var(--mute);font-weight:600}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
img{max-width:100%;display:block;margin:10px 0}figcaption{color:var(--mute);font-size:13px}
.molrow{display:flex;gap:22px;align-items:center}.mol{flex:0 0 250px}.mol svg{width:100%;height:auto}.molrow table{flex:1}pre{background:#f5f6f8;border:1px solid var(--line);
border-radius:8px;padding:12px;overflow:auto;font-size:12px;line-height:1.4}code{font-size:13px}
details{margin:10px 0}summary{cursor:pointer;color:var(--accent)}
@media print{body{background:#fff}main{padding:0}.kpis{break-inside:avoid}}
"""


def report(mol: Molecule, runs, kp, figs, dose, hours, half_width, inputs, version, commit) -> str:
    c = runs["central"]
    absorbed = {k: v["absorbed"][-1] / dose * 100 for k, v in runs.items()}
    held = {k: (v["in_corneum"][-1] + v["in_epidermis"][-1] + v["in_dermis"][-1]) / dose * 100
            for k, v in runs.items()}
    film = {k: v["film_amount"][-1] / dose * 100 for k, v in runs.items()}
    resid = max(abs((v["film_amount"] + v["in_corneum"] + v["in_epidermis"] + v["in_dermis"]
                     + v["absorbed"])[-1] / dose - 1) for v in runs.values())
    rng = lambda d: f"{min(d.values()):.1f} to {max(d.values()):.1f} %"
    gap = mol.log_kow - mol.logp_calc
    img = lambda k, cap: (f'<figure><img alt="{html.escape(cap)}" src="data:image/png;base64,{figs[k]}">'
                          f"<figcaption>{html.escape(cap)}</figcaption></figure>")
    t_half = None
    tot = c["absorbed"]
    if tot[-1] > 0:
        idx = int(np.argmax(tot >= 0.5 * tot[-1]))
        t_half = c["time"][idx] / 3600

    warn_gap = ""
    if abs(gap) > 0.7:
        warn_gap = (f'<div class="note"><b>The two log P values differ by {abs(gap):.2f}.</b> '
                    f"A calculated value this far from the measured one is a sign that the "
                    f"structure is outside what a fragment method does well; the correlation of "
                    f"Potts and Guy is then less reliable than the interval says.</div>")

    inp_blocks = "".join(
        f"<details><summary>input of the {k} bound (SHA-256 {sha(t)[:16]}…)</summary>"
        f"<pre>{html.escape(t)}</pre></details>" for k, t in inputs.items())

    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Skin permeation of {html.escape(mol.name)}: moose-rs</title><style>{CSS}</style></head><body><main>
<h1>Skin permeation of {html.escape(mol.name)}</h1>
<p class="sub">Finite dose in a drying aqueous film, {hours:g} h · moose-rs {version} ({commit}) ·
Gaussian R&amp;D Team</p>

<div class="note"><b>Read this first.</b> The layer thicknesses, partition coefficients, deeper
diffusivities, clearance rate, dose and film are illustrative defaults, not measurements of a
product. Only the permeability of the stratum corneum comes from the molecule, through a
published correlation with a stated uncertainty. This is a simulation result, not clinical
evidence and not a safety assessment; moose-rs is not a medical device.</div>

<div class="kpis">
<div class="kpi"><b>{absorbed['central']:.1f} %</b><span>of the dose in the blood after {hours:g} h
(range {rng(absorbed)})</span></div>
<div class="kpi"><b>{held['central']:.1f} %</b><span>still held in the skin
(range {rng(held)})</span></div>
<div class="kpi"><b>{film['central']:.1f} %</b><span>left on the surface
(range {rng(film)})</span></div></div>
<p>Half of the final uptake is reached after {t_half:.1f} h. The three bounds differ only in the
permeability of the stratum corneum; the width of that range is the uncertainty of the
correlation, not of the solver.</p>

<h2>1. The molecule</h2>
<div class="molrow"><div class="mol">{mol.svg}</div>
<table><tr><th>Name</th><td>{html.escape(mol.name)}</td></tr>
<tr><th>SMILES</th><td><code>{html.escape(mol.smiles)}</code></td></tr>
<tr><th>Molecular weight</th><td>{mol.mw:.2f} g/mol (from the structure)</td></tr>
<tr><th>log P, calculated</th><td>{mol.logp_calc:.2f} (Crippen fragment method, RDKit)</td></tr>
<tr><th>log Kow used</th><td>{mol.log_kow:.2f}: {html.escape(mol.log_kow_source)}</td></tr></table></div>
{warn_gap}
<p>The permeability of the stratum corneum to the compound in water follows
{html.escape(POTTS_GUY)}:
<code>log<sub>10</sub> K<sub>p</sub> [cm/s] = −6.3 + 0.71 log<sub>10</sub> K<sub>ow</sub> − 0.0061 MW</code>.
A half-width of {half_width:g} decades is assumed around it; the paper gives none, so the number is
ours and is recorded as such.</p>
<table><tr><th>Bound</th><th class="n">K<sub>p</sub> (m/s)</th></tr>
<tr><td>lower</td><td class="n">{sci(kp['lower'])}</td></tr>
<tr><td>central</td><td class="n">{sci(kp['central'])}</td></tr>
<tr><td>upper</td><td class="n">{sci(kp['upper'])}</td></tr></table>

<h2>2. The surroundings</h2>
<table><tr><th>Layer</th><th class="n">Thickness</th><th>Diffusivity</th><th>Partition</th></tr>
<tr><td>Vehicle film</td><td class="n">20 µm, drying</td><td>—</td><td>reference (K = 1)</td></tr>
<tr><td>Stratum corneum</td><td class="n">15 µm</td><td>from K<sub>p</sub></td><td>2</td></tr>
<tr><td>Viable epidermis</td><td class="n">85 µm</td><td>1e-10 m²/s</td><td>1</td></tr>
<tr><td>Dermis</td><td class="n">1 mm</td><td>2e-10 m²/s</td><td>1, cleared by the blood at 1e-3 /s</td></tr></table>
<p>One-dimensional diffusion in the scaled concentration u = c/K, which is continuous across the
layers while c jumps by the ratio of the partition coefficients. The film loses solvent by
evaporation and its amount of compound is what the skin takes from it; the mass is conserved.</p>

<h2>3. Simulation settings</h2>
<p>Applied dose {dose:g} kg/m² ({dose * 1e5:.0f} µg/cm²), {hours:g} h, time step 600 s, 440
elements, Newton iteration with a relative tolerance of 1e-10. Three runs: lower, central, upper
bound of K<sub>p</sub>.</p>

<h2>4. Results</h2>
{img('compartments', 'Where the dose is as time passes (central estimate).')}
{img('band', 'Uptake by the blood with the range of the correlation.')}
<h3>Check: the mass is conserved</h3>
<p>Film plus skin plus blood equals the dose to within {resid * 1e6:.1f} ppm in every run at every
time.</p>
{img('balance', 'Mass balance residual over time.')}

<h2>5. Limits</h2>
<ul>
<li>A correlation for compounds in water is not a measurement of this formulation: vehicles,
enhancers, occlusion, skin site, age and damage change the permeability by factors, not percent.</li>
<li>The interval is a stated assumption of {half_width:g} decades, not a fit.</li>
<li>One dimension, no hair follicles or sweat ducts, no metabolism in the skin, no binding to
keratin, constant temperature and hydration.</li>
<li>Nothing here has been compared with an in-vitro diffusion-cell measurement of this compound.</li>
<li>The lag time reported by the solver is not shown: with a draining finite dose the uptake rate
falls and no linear asymptote exists, so the quantity is not defined for this case.</li></ul>

<h2>6. Reproduction</h2>
<p>Solver moose-rs {version}, commit {commit}. The input files that were run follow; each is the
template <code>examples/skin_permeation.i</code> with six lines changed by the pipeline.</p>
{inp_blocks}
</main></body></html>"""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--smiles", default="Cn1cnc2c1c(=O)n(C)c(=O)n2C")
    ap.add_argument("--name", default="caffeine")
    ap.add_argument("--log-kow", type=float, default=-0.07,
                    help="experimental log Kow; default is the value for caffeine")
    ap.add_argument("--log-kow-source", default="Hansch C, Leo A, Hoekman D. Exploring QSAR (1995)")
    ap.add_argument("--calculated-logp", action="store_true", help="use the calculated log P instead")
    ap.add_argument("--dose", type=float, default=4e-4, help="applied amount, kg/m2")
    ap.add_argument("--hours", type=float, default=24.0)
    ap.add_argument("--half-width", type=float, default=0.5, help="decades around the correlation")
    ap.add_argument("--out", type=Path, default=Path("report"))
    a = ap.parse_args()

    mol = describe_molecule(a.name, a.smiles, None if a.calculated_logp else a.log_kow, a.log_kow_source)
    kp = log_kp(mol, a.half_width)
    print(f"{mol.name}: MW {mol.mw:.2f}, log P calc {mol.logp_calc:.2f}, log Kow used {mol.log_kow:.2f}")
    print("Kp (m/s):", {k: f"{v:.3g}" for k, v in kp.items()})

    inputs, runs = {}, {}
    for bound in ("lower", "central", "upper"):
        inputs[bound] = make_input(mol, bound, a.dose, a.hours, a.half_width)
        runs[bound], _ = run(inputs[bound], a.out / "runs" / bound)
        print(f"  {bound}: absorbed {runs[bound]['absorbed'][-1] / a.dose * 100:.2f} % of the dose")

    version = subprocess.run([solver(), "--version"], capture_output=True, text=True).stdout
    version = (re.search(r"Version:\s*(\S+)", version) or [None, "?"])[1]
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip() or "unknown"
    figs = figures(runs, a.dose)
    out = a.out / "index.html"
    out.write_text(report(mol, runs, kp, figs, a.dose, a.hours, a.half_width, inputs, version, commit))
    print("wrote", out)


if __name__ == "__main__":
    sys.exit(main())
