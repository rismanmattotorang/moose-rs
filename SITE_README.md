# The website

The folder `site/` is the website of MOOSE-RS: plain HTML, CSS and JavaScript, no build step.
`.github/workflows/pages.yml` publishes it to GitHub Pages on every push to `main`. The address is
<https://rismanmattotorang.github.io/moose-rs/>.

## Switch it on, once

On GitHub: **Settings > Pages > Build and deployment > Source: GitHub Actions**. Until this is set,
the workflow `pages` fails and nothing is published. Afterwards start it again under **Actions >
pages > Run workflow**.

## Look at it on your machine

```bash
python3 -m http.server -d site
```

Open <http://localhost:8000>. The page `404.html` uses links that begin with `/moose-rs/`, because
GitHub serves it for addresses at any depth, so its style is missing in this preview.

## Where things are

| File | Content |
|---|---|
| `site/index.html` | All text, the diagrams and the charts. A comment line marks the start of each section |
| `site/assets/css/style.css` | The look |
| `site/assets/js/main.js` | Theme, menu, copy buttons, crate descriptions, the moving plate |
| `site/assets/img/` | `plate.webp`: 50 states of `examples/moving_source.i`; `workbench*.webp`; `social.png`: the picture for shared links |
| `site/assets/fonts/` | Inter and JetBrains Mono, cut down to Latin characters, with their licence |
| `site/paper/moose-rs.pdf` | The technical paper |
| `site/404.html`, `robots.txt`, `sitemap.xml`, `.nojekyll` | What GitHub Pages and search engines need |

## Change something

* **Text.** Edit `site/index.html`. A number on the site needs a source; change both together and
  check the table below.
* **Colours.** They are variables in the first two blocks of `style.css`, one for the light and one
  for the dark theme. Change `--accent` in both. Text needs a contrast of 4.5 to 1.
* **Architecture diagram.** Each crate is a `<button class="chip">` in its layer. The attribute
  `data-d` is the description that appears beside it.
* **Flow diagram.** Inline SVG, twice: `class="wide"` and, for phones, `class="narrow"`.
  Change both.
* **Charts.** In the bar of test results, `flex:2728` is the count; correct the legend and the
  `aria-label` as well. In the speed chart, `--v:3.0` is the ratio, and 10 is the full width.
* **Icons.** The `<symbol>` elements at the top of `index.html`, used with `<use href="#name">`.
* **Another address.** Replace `https://rismanmattotorang.github.io/moose-rs/` in `index.html`,
  `sitemap.xml` and `robots.txt`, and `/moose-rs/` in `404.html`. All other links are relative.
* **Paper.** Copy the new PDF over `site/paper/moose-rs.pdf` and correct date, version and pages in
  the sections Resources and Citation.

## Claims and their sources

| Claim on the site | Source |
|---|---|
| Version 0.1.0; LGPL-2.1 | `Cargo.toml`; `LICENSE` |
| One binary, no C++ libraries needed | `README.md`, "Run it in two minutes" |
| MOOSE takes hours to build and an expert to extend | `README.md`, introduction |
| MOOSE maintains a second object hierarchy for GPUs; safety enforced by the compiler | Paper, Section I |
| No Rust binding to MOOSE or libMesh, no mature Rust finite element stack | Paper, Sections I and II |
| Heat plate: 80 by 80 elements, 100 steps, 470 K | `examples/moving_source.i` and its output, run on 24 December 2026 |
| Text of the *not ported* message | Output of `moose-rs` for a small input with `INSFVMomentumAdvection`, 24 December 2026 |
| 2,728 passed, 37 failed, 1,477 not ported, 596 skipped, of 4,838 | `README.md`, "What we can prove today"; `scripts/sweep.sh` |
| 163 of 311 tests of the heat transfer module | `docs/PARITY.md` |
| 10,102 of 10,106 inputs; 816 classes, 13,141 parameters | `docs/ROADMAP.md`, gate G0 |
| 363 of 373 first systems agree to 1e-12 | `docs/ROADMAP.md`, gate G1b |
| 2.4 to 9.7 times less processor time, and the table | `docs/BENCHMARK.md` |
| Same bits on 1, 2, 3 and 7 threads | `docs/ROADMAP.md`, gate G1a |
| Same files with 1, 2 and 3 processes; MPI not yet run | `docs/PARALLEL.md` |
| Recovery gives the same bits for three time integrators | `README.md`, "What we can prove today" |
| Fifteen time integrators, kinds of variables, elements | `README.md`, "What works now" |
| 76 mesh generators | `docs/ROADMAP.md`, package 2.4 |
| Coupled applications, transfers, adaptivity, mortar | `docs/ROADMAP.md`, packages 3.1 to 3.4 |
| Shares of gate G3 | `docs/ROADMAP.md`, "G3 measured" |
| Fuzzed parsers; where unsafe code exists | `README.md`; `crates/mrs-assembly/src/scatter.rs`, `crates/mrs-linalg/src/petsc.rs` |
| 22 crates and what they do; target of 49 | `crates/*/Cargo.toml`; `SPECS.md`, Section 4.1 |
| Exact derivatives and their cost; repeatable assembly; coupling | Paper, Section III, Theorems 2, 4 and 3; `SPECS.md`, Appendix D |
| Workbench: features, tested platforms, token | `docs/gui/GUIDE.md`, `docs/gui/ROADMAP.md` |
| Terminal panel, events, commands | `docs/PANEL.md` |
| Review found 19 defects, all fixed | `docs/ROADMAP.md`, gate G1a |
| Phases and their state | `docs/ROADMAP.md` |
| Tissue and skin models, planned | `docs/ROADMAP.md`, Phase 5; paper, section on workloads |
| Team, place, title and date of the paper | Paper, title page |
