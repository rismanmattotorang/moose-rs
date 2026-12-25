# Sample pipelines

From a molecule or a device setting to a report, in one command each. Both build the model from a
template input of `examples/`, change only the lines that belong to the question, run moose-rs,
and write one self-contained HTML file (figures inside, inputs with their hashes at the end).

```bash
cd pipelines
uv venv .venv && uv pip install --python .venv/bin/python rdkit numpy matplotlib
cargo build --release -p mrs-cli                       # from the repository root

.venv/bin/python skin_permeation.py --out report-skin/        # caffeine by default
.venv/bin/python skin_permeation.py --smiles 'CC(=O)Oc1ccccc1C(=O)O' --name aspirin \
    --log-kow 1.19 --log-kow-source 'Hansch et al. 1995' --out report-aspirin/
.venv/bin/python tissue_heating.py --tissue liver --out report-heating/
```

| Pipeline | Starts from | Model | Output |
|---|---|---|---|
| `skin_permeation.py` | a SMILES string, optional measured log Kow | layered skin, drying finite dose, clearance; permeability of the stratum corneum from the correlation of Potts and Guy with an interval | amounts per compartment, uptake with the range, mass balance |
| `tissue_heating.py` | a tissue from the built-in table, a beam | Pennes bioheat, Beer–Lambert source, Arrhenius damage, CEM43 | field, histories, treatment table over three irradiances |

Every report states on its first page which numbers are illustrative defaults and which come from
a source, and ends with its limits. moose-rs is not a medical device; a report is a simulation
result, not clinical evidence.

**What the first run found.** The calculated log P of caffeine (−1.03, RDKit) differs from the
measured −0.07 by almost a decade; the skin report puts both side by side and warns when they differ
by more than 0.7, because the correlation is then less trustworthy than its interval says.
