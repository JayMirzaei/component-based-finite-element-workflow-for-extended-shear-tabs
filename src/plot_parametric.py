"""Parametric study figures (paper): FE results normalized by the factored resistance R_f, against the girder
web thickness, one series per bolt-row count.

  results/figures/fig_param_strength.png  R_FE / R_f, rig path (strength comparison; open markers: lower bounds, no
                                  fracture before the end of the stroke)
  results/figures/fig_param_web.png       shear at 5 mm girder web deflection / R_f, building path at 15 d

    .venv/bin/python src/plot_parametric.py
Data: src/compare_design.py rows (finished runs) and data/connections/p_<connection>.json (girder web).
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from compare_design import ROOT, rows  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif"], "font.size": 9,
                     "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "mathtext.fontset": "custom", "mathtext.rm": "Liberation Serif",
                     "mathtext.it": "Liberation Serif:italic"})
# categorical slots in fixed order (validated: src palette as in plot_vtheta.py), one marker shape per series so
# identity does not depend on colour (print, colour vision)
SERIES = {2: ("#2a78d6", "o"), 3: ("#eb6834", "s"), 4: ("#1baf7a", "^"), 5: ("#eda100", "D")}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
DODGE = 0.07      # mm of girder web thickness between series at the same girder (markers only)


def girder_tw(conn):
    c = json.load(open(os.path.join(ROOT, "data", "connections", "p_" + conn + ".json")))
    return c["girder"]["tw"]


def nrows(conn):
    return int(conn.split("_")[2].rstrip("r"))


def figure(data, ykey, ylabel, out, lower_open, label_thick_tab=False):
    fig, ax = plt.subplots(figsize=(3.5, 3.1), constrained_layout=True)
    for n, (col, mk) in SERIES.items():
        pts = [r for r in data if nrows(r["connection"]) == n and r[ykey] is not None]
        if not pts:
            continue
        for r in pts:
            hollow = lower_open and r["lower_bound"]
            x = girder_tw(r["connection"]) + DODGE * (n - 3.5)       # small side offset per series (overlaps)
            if label_thick_tab and "t12p7" in r["connection"]:
                # ring rather than a text label: the two 12.7 mm tabs sit at the same web thickness
                ax.plot(x, r[ykey], "o", ms=12, mew=0.9, mec=INK2, mfc="none", zorder=4)
            ax.plot(x, r[ykey], mk, ms=6, mew=1.2, mec=col,
                    mfc="white" if hollow else col, zorder=3)
        ax.plot([], [], mk, ms=6, mec=col, mfc=col, label=f"{n} bolt rows")
    ax.axhline(1.0, color=INK2, lw=0.8, ls="--", zorder=1)
    ax.set_xlabel("Girder web thickness (mm)")
    ax.set_ylabel(ylabel)
    ax.set_ylim(bottom=0)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if label_thick_tab and any("t12p7" in r["connection"] for r in data):
        ax.plot([], [], "o", ms=9, mew=0.9, mec=INK2, mfc="none", label="12.7 mm tab (ringed)")
    if lower_open and any(r["lower_bound"] for r in data):
        ax.plot([], [], "o", ms=6, mec=INK2, mfc="white", label="lower bound (no fracture)")
    fig.legend(frameon=False, loc="outside lower center", ncol=2, handletextpad=0.3, columnspacing=1.0)
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


if __name__ == "__main__":
    rs = rows()
    res = os.path.join(ROOT, "results", "figures")
    os.makedirs(res, exist_ok=True)
    print(figure([r for r in rs if r["path"] == "xw"], "R_FE_over_R_f", r"$R_{FE}\,/\,R_f$",
                 os.path.join(res, "fig_param_strength.png"), lower_open=True, label_thick_tab=True))
    print(figure([r for r in rs if r["path"] == "b15"], "web_5mm_over_R_f", r"$V_{5\,mm}\,/\,R_f$",
                 os.path.join(res, "fig_param_web.png"), lower_open=False))
