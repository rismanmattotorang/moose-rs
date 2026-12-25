#!/usr/bin/env python3
"""Builds the introduction video: stills drawn with Pillow, narration by macOS `say`, joined by ffmpeg.

    python3 scripts/make_video.py OUTDIR [WORKBENCH_PNG]

Every number in the narration and on the stills is taken from docs/PARITY.md, docs/BLENDER or the sample
reports of the pipelines; change them together.  Needs macOS (`say`), ffmpeg and Pillow.
"""
import subprocess, sys
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
WORKBENCH = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "docs/gui/workbench.png"
W, H = 1920, 1080
BG, FG, DIM, ACC = (11, 19, 31), (240, 244, 248), (150, 165, 182), (110, 210, 180)
HELV = "/System/Library/Fonts/HelveticaNeue.ttc"
MONO = "/System/Library/Fonts/Menlo.ttc"

def font(size, bold=False, mono=False):
    try:
        return ImageFont.truetype(MONO if mono else HELV, size, index=1 if bold and mono else (1 if bold else 0))
    except Exception:
        return ImageFont.load_default()

def canvas():
    im = Image.new("RGB", (W, H), BG); return im, ImageDraw.Draw(im)

def text(d, xy, s, size, fill=FG, bold=False, mono=False, anchor="la"):
    d.text(xy, s, font=font(size, bold, mono), fill=fill, anchor=anchor)

def fit(path, box):
    im = Image.open(path).convert("RGB"); bw, bh = box
    s = min(bw / im.width, bh / im.height); return im.resize((int(im.width * s), int(im.height * s)), Image.LANCZOS)

def caption(d, title, sub):
    text(d, (96, 70), title, 64, bold=True)
    text(d, (96, 150), sub, 34, DIM)

scenes = []

# 1 title
im, d = canvas()
text(d, (W // 2, 400), "moose-rs", 190, bold=True, anchor="mm")
text(d, (W // 2, 560), "Multiphysics simulation, from equation to report", 54, ACC, anchor="mm")
text(d, (W // 2, 680), "A Rust port of the MOOSE framework  ·  Gaussian R&D Team", 36, DIM, anchor="mm")
scenes.append((im, "moose-rs brings the MOOSE multiphysics framework to Rust. It reads the same input files, and MOOSE's own tests decide whether it is right."))

# 2 evidence
im, d = canvas(); caption(d, "Judged by MOOSE's own tests", "Measured on 25 December 2026, one desktop machine")
for i, (big, small) in enumerate([("3,287", "upstream tests pass unchanged"), ("43", "fail, each with a listed reason"), ("1,533", "stop and name the missing object")]):
    x = 96 + i * 600
    d.rounded_rectangle((x, 330, x + 560, 700), 24, fill=(20, 32, 49), outline=(40, 58, 82), width=2)
    text(d, (x + 40, 400), big, 130, ACC, bold=True); text(d, (x + 40, 590), small, 31)
text(d, (96, 800), "Nothing is silently substituted. An unported object stops the run with its name.", 38, DIM)
scenes.append((im, "Today, three thousand two hundred and eighty seven of MOOSE's own tests pass unchanged. Every failure is listed with its reason, and whatever is not ported stops the run by name."))

# 3 workbench
im, d = canvas(); caption(d, "A workbench for desktop and browser", "The model as a tree, checked while you type, with the field beside it")
pic = fit(WORKBENCH, (1728, 820)); im.paste(pic, ((W - pic.width) // 2, 230))
scenes.append((im, "A workbench for desktop and browser shows the model as a tree of blocks, checks it while you type, and draws the field."))

# 4 terminal + service
im, d = canvas(); caption(d, "Terminal panel, service, Python and Rust", "One event stream; the same run, seen from anywhere")
term = ["FINISHED  hot_corner.i | finished | step 1 time 1.000000", "",
        "Postprocessor  Value        Change      Course", "T_max          561.084239               \u2584",
        "", "1 Nonlinear |R| = 6.164518e-10", "Solve Converged!"]
d.rounded_rectangle((96, 260, 1020, 760), 18, fill=(8, 12, 20), outline=(40, 58, 82), width=2)
for i, l in enumerate(term):
    text(d, (130, 300 + i * 56), l, 28, ACC if l.startswith("FINISHED") or "Converged" in l else FG, mono=True)
code = ["import moose_rs", "", "with moose_rs.Service.start(\".\") as s:", "    run = s.run(\"examples/heat_block.i\")",
        "    for event in run.events():", "        print(event[\"kind\"])"]
d.rounded_rectangle((1080, 260, 1824, 760), 18, fill=(8, 12, 20), outline=(40, 58, 82), width=2)
for i, l in enumerate(code):
    text(d, (1110, 310 + i * 56), l, 28, FG, mono=True)
scenes.append((im, "A terminal panel follows a run over S S H. A local service with Python and Rust clients lets a script start runs and watch the same events."))

# 5 pipelines
im, d = canvas(); caption(d, "From molecule to report", "Caffeine through skin; laser heating of liver. Real solver runs.")
a = fit(ROOT / "docs/assets/pipeline-skin-0.png", (840, 640)); b = fit(ROOT / "docs/assets/pipeline-heat-0.png", (840, 640))
im.paste(a, (96, 250)); im.paste(b, (984, 250))
text(d, (96, 920), "78.7 % absorbed in 24 h (range 28.1\u201399.5 %)", 34, ACC)
text(d, (984, 920), "Peak 53.5, 72.5, 100.7 \u00b0C at 3, 5, 8 W/cm\u00b2", 34, ACC)
scenes.append((im, "Two pipelines go from a molecule or a tissue to a report. For caffeine, seventy eight point seven percent of the dose is absorbed in a day, within a range from twenty eight to ninety nine percent, because a correlation does not give one number."))

# 6 blender
im, d = canvas(); caption(d, "Prepare cases in Blender", "Regions, materials and boundary conditions; the result comes back as colour")
pic = fit(ROOT / "docs/assets/blender-heat.png", (1728, 780)); im.paste(pic, ((W - pic.width) // 2, 250))
scenes.append((im, "A Blender extension prepares the geometry, runs the solver, and brings the temperature back onto the object."))

# 7 honesty
im, d = canvas(); caption(d, "What it is, and what it is not", "")
for i, s in enumerate(["Research software, not a medical device.", "Tissue and skin models are textbook models, not validated against measurements.",
                       "Solid mechanics, phase field and flow are not ported yet.", "Speed is measured on one equation, one thread."]):
    text(d, (140, 300 + i * 120), "\u2022  " + s, 44)
scenes.append((im, "These are textbook models and have not been validated against measurements. Moose R S is research software, not a medical device, and what is not ported is said plainly."))

# 8 close
im, d = canvas()
text(d, (W // 2, 420), "moose-rs", 150, bold=True, anchor="mm")
text(d, (W // 2, 580), "Open source  \u00b7  LGPL-2.1  \u00b7  Gaussian R&D Team", 46, ACC, anchor="mm")
text(d, (W // 2, 680), "github.com/rismanmattotorang/moose-rs", 40, DIM, anchor="mm")
scenes.append((im, "Moose R S, by the Gaussian R and D Team. Open source, under the L G P L. Find it on GitHub."))

parts = []
for i, (img, narration) in enumerate(scenes):
    png, aiff, mp4 = OUT / f"s{i}.png", OUT / f"s{i}.aiff", OUT / f"s{i}.mp4"
    img.save(png)
    subprocess.run(["say", "-v", "Samantha", "-r", "165", "-o", str(aiff), narration], check=True)
    dur = float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", str(aiff)],
                               capture_output=True, text=True, check=True).stdout) + 0.8
    frames = int(dur * 30)
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-loop", "1", "-i", str(png), "-i", str(aiff),
                    "-vf", f"zoompan=z='1+0.04*on/{frames}':d={frames}:s=1920x1080:fps=30,format=yuv420p",
                    "-af", "apad=pad_dur=0.8", "-t", f"{dur:.2f}", "-c:v", "libx264", "-crf", "20", "-c:a", "aac", "-b:a", "160k", str(mp4)], check=True)
    parts.append(mp4)
lst = OUT / "list.txt"; lst.write_text("".join(f"file '{p}'\n" for p in parts))
final = OUT / "moose-rs-intro.mp4"
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", str(lst), "-c", "copy", str(final)], check=True)
print(final)
