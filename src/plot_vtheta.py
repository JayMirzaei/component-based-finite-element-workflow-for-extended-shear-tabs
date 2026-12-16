"""Connection shear vs rotation: FE runs against the test events of a specimen.

    .venv/bin/python src/plot_vtheta.py data/specimens/hertz_c6.json results/fig_c6_vtheta.png models/s6a/s6a [...]
Reads <run>_vtheta.csv written by post_sheartab.py.
"""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def main(spec, out, runs):
    c = json.load(open(spec))
    fig, ax = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
    for k, run in enumerate(runs):
        rows = list(csv.DictReader(open(run + "_vtheta.csv")))
        th = [float(r["theta_conn"]) * 1e3 for r in rows]
        V = [float(r["V_kN"]) for r in rows]
        ax.plot([0] + th, [0] + V, color=SERIES[k], lw=2, label=f"FE {os.path.basename(run)}")
    who = c["name"].split(":")[0]                       # e.g. "Marosi (2011) Test 1"
    who = (who[: who.index(")") + 1] if ")" in who else who).replace("(", "").replace(")", "")   # "Marosi 2011"
    meas = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(spec))), "tests",
                        os.path.basename(spec).replace(".json", "_vtheta.csv"))
    if os.path.exists(meas):      # measured curve digitized by src/digitize_tests.py
        rows = [r for r in csv.reader(open(meas)) if r and not r[0].startswith(("#", "theta"))]
        ax.plot([float(r[0]) * 1e3 for r in rows], [float(r[1]) for r in rows], color=INK, lw=1.2,
                label=f"Test, digitized ({who})")
    ev = [e for e in c["test"]["events"] if e[0] is not None]
    ax.plot([e[0] * 1e3 for e in ev], [e[1] for e in ev], "o-", color=INK2, ms=7, lw=1, label=f"Test events ({who})")
    for th, V, txt in ev:
        txt = txt.split(";")[0].split(" (")[0]          # short label; full text stays in the specimen file
        ax.annotate(txt, (th * 1e3, V), xytext=(6, -4), textcoords="offset points", fontsize=7.5, color=INK2,
                    annotation_clip=True)
    ax.set_xlabel("Connection rotation (mrad)", color=INK2)
    ax.set_ylabel("Connection shear V (kN)", color=INK2)
    ax.set_title(c["name"].split(":")[0], loc="left", fontsize=11, color=INK)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False, fontsize=8)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=150)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
