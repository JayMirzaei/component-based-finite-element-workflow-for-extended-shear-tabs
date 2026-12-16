"""Digitize the measured shear-rotation curves of the McGill tests from the thesis figures.

The thesis PDFs are not redistributed: download them from McGill eScholarship into reference/ (git-ignored)
under the file names used in FIGS; this script makes the digitization reproducible:
  1. render the page with pdftoppm (300 dpi, greyscale);
  2. find the plot frame (the longest dark horizontal and vertical lines inside the crop window);
  3. map pixels to data with the axis limits printed on the figure;
  4. in each pixel column keep the pixels of the requested ink (black or grey line) that form a run at least
     `min_run` pixels thick (curve, not arrows or text), drop the excluded boxes (legends, labels), and
     follow the curve by continuity from column to column (one branch, or the lower/upper branch);
  5. write data/tests/<name>.csv (theta_rad, V_kN), thinned to `step` in rotation.

    .venv/bin/python src/digitize_tests.py            # all figures in FIGS
Check every result by plotting it over the page image (`--check` writes results/digitize_<name>.png; these
contain the thesis figure and are not committed).
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# crop: page fraction (x0, y0, x1, y1) around the plot; xlim / ylim: axis limits of the frame;
# ink: 'black', 'grey', 'red' or 'blue'; exclude: boxes in data units (th0, V0, th1, V1); branch: 'single', 'lower', 'upper'
FIGS = {
    "hertz_c2": dict(pdf="Hertz_2014_McGill_MEng.pdf", page=106, crop=(0.15, 0.08, 0.88, 0.5),
                     xlim=(0, 0.07), ylim=(0, 450), ink="black", branch="single", theta_max=0.0655,
                     exclude=[(0.0335, 280, 0.07, 450), (0.022, 0, 0.07, 50), (0.003, 185, 0.015, 215),
                              (0.008, 230, 0.019, 260), (0.019, 260, 0.032, 300), (0.0545, 180, 0.07, 210)]),
    "hertz_c1": dict(pdf="Hertz_2014_McGill_MEng.pdf", page=102, crop=(0.15, 0.17, 0.88, 0.6),
                     xlim=(0, 0.07), ylim=(0, 450), ink="grey", branch="single",
                     exclude=[(0.0405, 85, 0.07, 450), (0.019, 0, 0.07, 65)]),
    "hertz_c6": dict(pdf="Hertz_2014_McGill_MEng.pdf", page=114, crop=(0.15, 0.08, 0.92, 0.5),
                     xlim=(0, 0.14), ylim=(0, 500), ink="grey", branch="single", exclude=[(0.011, 0, 0.14, 500)]),
    "hertz_c9": dict(pdf="Hertz_2014_McGill_MEng.pdf", page=119, crop=(0.15, 0.08, 0.86, 0.47),
                     xlim=(0, 0.03), ylim=(0, 550), ink="grey", branch="lower",
                     exclude=[(0.0195, 340, 0.03, 550), (0.0195, 0, 0.03, 155), (0.0, 0, 0.0195, 40)]),
    "goldstein_6j": dict(pdf="GoldsteinApt_2015_McGill_MEng.pdf", page=91, crop=(0.15, 0.42, 0.63, 0.72),
                         xlim=(0, 0.01), ylim=(0, 160), ink="red", branch="single", min_run=2, exclude=[]),
    "hertz_c6_ga": dict(pdf="GoldsteinApt_2015_McGill_MEng.pdf", page=91, crop=(0.15, 0.42, 0.63, 0.72),
                        xlim=(0, 0.01), ylim=(0, 160), ink="blue", branch="single", min_run=2, exclude=[]),
    "marosi_t1": dict(pdf="Marosi_2011_McGill_MEng.pdf", page=169, crop=(0.15, 0.08, 0.85, 0.5),
                      xlim=(0, 0.08), ylim=(0, 400), ink="black", branch="single", open_axes=True, exclude=[]),
    "marosi_t2": dict(pdf="Marosi_2011_McGill_MEng.pdf", page=172, crop=(0.15, 0.08, 0.85, 0.5),
                      xlim=(0, 0.06), ylim=(0, 600), ink="black", branch="single", open_axes=True, exclude=[]),
}
INK = {"black": (0, 90), "grey": (110, 200)}


def render(pdf, page, dpi=300):
    with tempfile.TemporaryDirectory() as d:
        subprocess.run(["pdftoppm", "-f", str(page), "-l", str(page), "-r", str(dpi), "-png",
                        pdf, os.path.join(d, "p")], check=True, capture_output=True)
        f = [x for x in os.listdir(d) if x.endswith(".png")][0]
        return np.array(Image.open(os.path.join(d, f)).convert("RGB")).astype(int)


def frame(im, open_axes=False):
    """Pixel rows/cols of the plot frame: the two longest dark rows and columns. With open_axes (only the
    left and bottom axes drawn), the top and right are the ends of the axis lines."""
    dark = im < 100
    rs, cs = dark.sum(1), dark.sum(0)
    bot = len(rs) // 2 + int(np.argmax(rs[len(rs) // 2:]))
    left = int(np.argmax(cs[: len(cs) // 2]))
    if open_axes:
        col = np.where(dark[: bot + 1, left])[0]
        gaps = np.where(np.diff(col) > 1)[0]
        top = int(col[gaps[-1] + 1] if len(gaps) else col[0])     # start of the axis line run ending at bot
        row = np.where(dark[bot, left:])[0]
        brk = np.where(np.diff(row) > 1)[0]
        right = left + int(row[brk[0]] if len(brk) else row[-1])
        return top, bot, left, right
    top = int(np.argmax(rs[: len(rs) // 2]))
    right = len(cs) // 2 + int(np.argmax(cs[len(cs) // 2:]))
    return top, bot, left, right


def runs(mask):
    """(start, end) of consecutive True runs in a 1-D mask."""
    d = np.diff(np.concatenate(([0], mask.astype(int), [0])))
    return list(zip(np.where(d == 1)[0], np.where(d == -1)[0]))


def digitize(name, f, step=0.0005):
    min_run = f.get("min_run", 3)
    rgb = render(os.path.join(ROOT, "reference", f["pdf"]), f["page"])
    H, W = rgb.shape[:2]
    x0, y0, x1, y1 = f["crop"]
    rgb = rgb[int(y0 * H): int(y1 * H), int(x0 * W): int(x1 * W)]
    sub = rgb.mean(axis=2)
    top, bot, left, right = frame(sub, f.get("open_axes", False))
    (tx0, tx1), (vy0, vy1) = f["xlim"], f["ylim"]
    to_th = lambda c: tx0 + (c - left) / (right - left) * (tx1 - tx0)
    to_V = lambda r: vy0 + (bot - r) / (bot - top) * (vy1 - vy0)
    R, G, B = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    if f["ink"] == "red":
        ink = (R > 150) & (G < 110) & (B < 110)
    elif f["ink"] == "blue":
        ink = (B > 150) & (R < 110) & (G < 140)
    else:
        lo, hi = INK[f["ink"]]
        ink = (sub >= lo) & (sub <= hi) & (np.ptp(rgb, axis=2) < 30)
    if f["ink"] == "grey":           # anti-aliased edges of black lines are grey too: drop pixels next to black
        black = sub < 90
        near = np.zeros_like(black)
        for dr in (-2, -1, 0, 1, 2):
            for dc in (-2, -1, 0, 1, 2):
                near |= np.roll(np.roll(black, dr, 0), dc, 1)
        ink &= ~near
    pts, prev = [], None
    for c in range(left + 4, right - 3):
        th = to_th(c)
        cands = []
        for a, b in runs(ink[top + 3: bot - 3, c]):
            if b - a < min_run:
                continue
            V = to_V(top + 3 + (a + b - 1) / 2)
            if any(e[0] <= th <= e[2] and e[1] <= V <= e[3] for e in f["exclude"]):
                continue
            cands.append(V)
        if not cands:
            continue
        if f["branch"] == "lower":
            V = min(cands) if prev is None else min(cands, key=lambda v: abs(v - prev))
        elif f["branch"] == "upper":
            V = max(cands)
        else:
            V = cands[0] if prev is None else min(cands, key=lambda v: abs(v - prev))
        if prev is not None and abs(V - prev) > 0.08 * (vy1 - vy0):
            continue                   # jump: a label or arrow, not the curve
        pts.append((th, V))
        prev = V
    pts = np.array(pts)
    pts = pts[pts[:, 0] <= f.get("theta_max", tx1)]
    # drop isolated spikes (arrows crossing the curve): more than 4 % of the V range from the local median
    med = np.array([np.median(pts[max(0, i - 7): i + 8, 1]) for i in range(len(pts))])
    pts = pts[np.abs(pts[:, 1] - med) <= 0.04 * (vy1 - vy0)]
    # thin to one point per `step` of rotation (median of V within the bin)
    out = [(0.0, 0.0)]
    for k in range(int(pts[:, 0].max() / step) + 1):
        sel = (pts[:, 0] >= k * step) & (pts[:, 0] < (k + 1) * step)
        if sel.any():
            out.append(((k + 0.5) * step, float(np.median(pts[sel, 1]))))
    os.makedirs(os.path.join(ROOT, "data", "tests"), exist_ok=True)
    path = os.path.join(ROOT, "data", "tests", f"{name}_vtheta.csv")
    with open(path, "w") as fh:
        fh.write(f"# digitized from {f['pdf']} page {f['page']} by src/digitize_tests.py ({f['ink']} curve)\n")
        fh.write("theta_rad,V_kN\n")
        for th, V in out:
            fh.write(f"{th:.5f},{V:.1f}\n")
    return path, sub, (top, bot, left, right), np.array(out), to_th, to_V


def check_plot(name, sub, fr, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    f = FIGS[name]
    top, bot, left, right = fr
    (tx0, tx1), (vy0, vy1) = f["xlim"], f["ylim"]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.imshow(sub, cmap="gray", extent=(tx0 - left / (right - left) * (tx1 - tx0),
                                        tx0 + (sub.shape[1] - left) / (right - left) * (tx1 - tx0),
                                        vy0 - (sub.shape[0] - bot) / (bot - top) * (vy1 - vy0),
                                        vy0 + bot / (bot - top) * (vy1 - vy0)), aspect="auto")
    ax.plot(out[:, 0], out[:, 1], "r.-", ms=3, lw=0.8)
    ax.set_xlim(tx0, tx1)
    ax.set_ylim(vy0, vy1)
    p = os.path.join(ROOT, "results", f"digitize_{name}.png")
    fig.savefig(p, dpi=120)
    return p


if __name__ == "__main__":
    names = [a for a in sys.argv[1:] if not a.startswith("--")] or list(FIGS)
    for n in names:
        path, sub, fr, out, _, _ = digitize(n, FIGS[n])
        msg = f"{n}: {len(out)} points, V max {out[:, 1].max():.0f} kN at {out[np.argmax(out[:, 1]), 0]:.4f} rad -> {path}"
        if "--check" in sys.argv:
            msg += " | " + check_plot(n, sub, fr, out)
        print(msg)
