"""Figures of the paper, drawn at printed size (5.5 in wide) from the stored results only.

    .venv/bin/python src/make_figures.py        -> results/figures/F2_validation.png, F3_parametric.png, F4_web.png

  F2_validation.png   V against connection rotation, tests and path-matched FE models
  F3_parametric.png   (a) R_FE / R_f, rig loading; (b) V_5mm / R_f, building loading L = 15d;
                      (c) V_5mm / R_f against span L / d
  F4_web.png          V / R_f against girder web out-of-plane deflection for two connections and all loadings
F1 (schematic) is not reproduced here. No solver run is needed.
"""
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT, "results", "figures")
sys.path.insert(0, os.path.join(ROOT, "src"))

# Arial where installed, else the metric-compatible Liberation Sans; no text below 8 pt at printed size
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans"], "font.size": 9,
                     "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.titlesize": 8.5, "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold",
                     "mathtext.cal": "Liberation Sans", "mathtext.sf": "Liberation Sans"})
# fixed categorical order (same as src/plot_parametric.py); one marker shape per series
SERIES = {2: ("#2a78d6", "o"), 3: ("#eb6834", "s"), 4: ("#1baf7a", "^"), 5: ("#eda100", "D")}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
DPI = 300
WIDTH = 5.5    # printed width (in)


def style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def panel(ax, letter):
    """Sub-figure label (a), (b), ... centred below the panel: appended to the x label,
    or placed under the drawing for panels without axes."""
    if ax.axison and ax.get_xlabel():
        ax.set_xlabel(f"{ax.get_xlabel()}\n({letter})", linespacing=1.6)
    else:
        ax.text(0.5, 0.0, f"({letter})", transform=ax.transAxes, ha="center", va="top", fontsize=9)


def load_csv(path):
    """Columns of a CSV file (comment lines starting with # skipped) as float arrays."""
    with open(path) as f:
        rd = list(csv.DictReader(r for r in f if not r.startswith("#")))
    return {k: np.array([float(r[k]) if r[k] not in ("", "nan") else np.nan for r in rd]) for k in rd[0]}


def run_curve(run):
    return load_csv(os.path.join(ROOT, "models", run, run + "_vtheta.csv"))


def summary(run):
    return json.load(open(os.path.join(ROOT, "models", run, run + "_summary.json")))


# ---------------------------------------------------------------------------------------------- Fig. 2
VAL = [  # panel title, test csv, FE run, matched range end (mrad, end of the path-matched range), extra FE run
    ("Hertz (2014), configuration 1", "hertz_c1", "c1_wm", 16.8, None),
    ("Hertz (2014), configuration 2", "hertz_c2", "c2_wm2", 18.2, ("c2_wx", "FE, weld strength × 1.2")),
    ("Hertz (2014), configuration 9", "hertz_c9", "c9f_wm2", 23.8, None),
    ("Marosi (2011), Tests 1 and 2", "marosi_t1", "m1_wm3", 48.2, None),
]


def fig_validation():
    fig, axs = plt.subplots(2, 2, figsize=(WIDTH, 4.1), constrained_layout=True)
    fe_col, x_col = SERIES[2][0], SERIES[3][0]
    for ax, (title, test, run, upto, extra), letter in zip(axs.flat, VAL, "abcd"):
        pairs = [(test, run, upto)]
        if test == "marosi_t1":
            pairs.append(("marosi_t2", "m2_wm", 29.2))
        for i, (tst, rn, up) in enumerate(pairs):
            t = load_csv(os.path.join(ROOT, "data", "tests", tst + "_vtheta.csv"))
            ax.plot(1e3 * t["theta_rad"], t["V_kN"], color=INK, lw=1.4, ls="-" if i == 0 else (0, (4, 1.5)))
            c = run_curve(rn)
            th, V = 1e3 * c["theta_conn"], c["V_kN"]
            m = th <= up
            ax.plot(th[m], V[m], color=fe_col, lw=1.6, ls="-" if i == 0 else (0, (4, 1.5)))
            if tst == "marosi_t2":
                ax.annotate("Test 2", (31, 410), fontsize=8, color=INK2)
                ax.annotate("Test 1", (50, 290), fontsize=8, color=INK2)
        if extra:
            c = run_curve(extra[0])
            th, V = 1e3 * c["theta_conn"], c["V_kN"]
            m = th <= upto
            ax.plot(th[m], V[m], color=x_col, lw=1.2, ls=(0, (4, 1.5)))
        s = summary(run)
        if s.get("weld_tearing_onset"):
            th, V = 1e3 * c_at(run, s["weld_tearing_onset"]), s["weld_tearing_onset"]
            ax.plot(th, V, "o", ms=7, mfc="white", mec=fe_col, mew=1.2, zorder=4)
        if test == "hertz_c1":
            ax.plot(12.0, 265.0, "v", ms=5, mfc=INK, mec=INK, zorder=6)     # observed onset of weld tearing
        ax.set_title(title, loc="left", pad=3)
        ax.set_xlabel("Connection rotation (mrad)")
        ax.set_ylabel("Shear V (kN)")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        style(ax)
        panel(ax, letter)
    h = [plt.Line2D([], [], color=INK, lw=1.4, label="test"),
         plt.Line2D([], [], color=fe_col, lw=1.6, label="FE (matched range)"),
         plt.Line2D([], [], color=x_col, lw=1.2, ls=(0, (4, 1.5)), label="FE, weld strength × 1.2"),
         plt.Line2D([], [], ls="", marker="v", ms=6, mfc=INK, mec=INK, label="weld tearing, test"),
         plt.Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec=fe_col, mew=1.2, label="weld tearing onset, FE")]
    fig.legend(handles=h, frameon=False, loc="outside lower center", ncol=3, handletextpad=0.4,
               columnspacing=1.0)
    return save(fig, "F2_validation.png")


def c_at(run, V0):
    """Rotation (rad) of a run at the first output increment with V >= V0."""
    c = run_curve(run)
    i = int(np.argmax(c["V_kN"] >= V0 - 1e-6))
    return c["theta_conn"][i]


# ---------------------------------------------------------------------------------------------- Fig. 3
def table():
    with open(os.path.join(ROOT, "results", "table_design_vs_fe.csv")) as f:
        rs = list(csv.DictReader(f))
    for r in rs:
        for k in ("R_f", "R_FE", "R_FE_over_R_f", "web_3mm", "web_5mm", "web_10mm", "web_5mm_over_R_f"):
            r[k] = float(r[k]) if r[k] not in ("", "None") else None
        r["lower_bound"] = r["lower_bound"] == "True"
        r["rows"] = int(r["connection"].split("_")[2].rstrip("r"))
        conn = json.load(open(os.path.join(ROOT, "data", "connections", "p_" + r["connection"] + ".json")))
        r["tw"] = conn["girder"]["tw"]
    return rs


def scatter(ax, data, ykey, lower_open, ring_thick):
    dodge = 0.07
    for n, (col, mk) in SERIES.items():
        for r in (r for r in data if r["rows"] == n and r[ykey] is not None):
            x = r["tw"] + dodge * (n - 3.5)
            if ring_thick and "t12p7" in r["connection"]:
                ax.plot(x, r[ykey], "o", ms=11, mew=0.9, mec=INK2, mfc="none", zorder=4)
            hollow = lower_open and r["lower_bound"]
            ax.plot(x, r[ykey], mk, ms=5.5, mew=1.1, mec=col, mfc="white" if hollow else col, zorder=3)
    ax.axhline(1.0, color=INK2, lw=0.8, ls="--", zorder=1)
    ax.set_xlabel("Girder web thickness (mm)")
    ax.set_ylim(bottom=0)
    style(ax)


def fig_parametric():
    rs = table()
    fig, axs = plt.subplots(1, 3, figsize=(WIDTH, 2.75), constrained_layout=True)
    rig = [r for r in rs if r["path"] == "xw"]
    scatter(axs[0], rig, "R_FE_over_R_f", lower_open=True, ring_thick=True)
    axs[0].set_ylabel(r"$R_{FE}\,/\,R_f$")
    b15 = [r for r in rs if r["path"] == "b15"]
    scatter(axs[1], b15, "web_5mm_over_R_f", lower_open=False, ring_thick=True)
    axs[1].set_ylabel(r"$V_{\mathrm{5\,mm}}\,/\,R_f$, $L$ = 15$d$")
    # (c) span effect: every connection run at two or more spans (3 to 5 bolt rows)
    ax = axs[2]
    span = {"b15": 15, "b20": 20, "b25": 25}
    conns = sorted({r["connection"] for r in rs if r["path"] in ("b20", "b25") and r["rows"] >= 3})
    for cn in conns:
        pts = sorted((span[r["path"]], r["web_5mm_over_R_f"]) for r in rs
                     if r["connection"] == cn and r["path"] in span and r["web_5mm_over_R_f"] is not None)
        n = int(cn.split("_")[2].rstrip("r"))
        col, mk = SERIES[n]
        x, y = zip(*pts)
        ax.plot(x, y, "-", color=col, lw=0.9, marker=mk, ms=4.5, mfc=col, mec=col, alpha=0.9)
    ax.set_xticks([15, 20, 25])
    ax.set_xlim(13.5, 26.5)
    ax.set_xlabel(r"Beam span $L\,/\,d$")
    ax.set_ylabel(r"$V_{\mathrm{5\,mm}}\,/\,R_f$")
    ax.set_ylim(0, 1.05)
    style(ax)
    for a, l in zip(axs, "abc"):
        panel(a, l)
    axs[1].set_ylim(0, 1.4)
    for r in b15:                      # two-row tabs above the axis limit: arrow and value
        if r["web_5mm_over_R_f"] > 1.4:
            x = r["tw"] + 0.07 * (r["rows"] - 3.5)
            axs[1].annotate(f"{r['web_5mm_over_R_f']:.2f}", (x, 1.4), (x - 1.3, 1.2), fontsize=8, ha="center",
                            arrowprops=dict(arrowstyle="-|>", lw=0.7, color=SERIES[2][0]), color=INK2)
    h = [plt.Line2D([], [], ls="", marker=mk, ms=5.5, mfc=c, mec=c, label=f"{n} bolt rows")
         for n, (c, mk) in SERIES.items()]
    h += [plt.Line2D([], [], ls="", marker="o", ms=5.5, mfc="white", mec=INK2, label="lower bound (no fracture)"),
          plt.Line2D([], [], ls="", marker="o", ms=9, mfc="none", mec=INK2, label="12.7 mm tab (ringed)")]
    fig.legend(handles=h, frameon=False, loc="outside lower center", ncol=3, handletextpad=0.3,
               columnspacing=0.9)
    return save(fig, "F3_parametric.png")


# ---------------------------------------------------------------------------------------------- Fig. 4
WEB = [("W460x60, 5 bolt rows, on W530x66", "w460x60_w530x66_5r_t9p5", ("xw", "b15", "b20", "b25")),
       ("W360x57, 3 bolt rows, on W460x68", "w360x57_w460x68_3r_t9p5", ("xw", "b15", "b25"))]
PATHS = {"xw": ("rig loading", INK, "-"), "b15": (r"building, $L$ = 15$d$", SERIES[2][0], "-"),
         "b20": (r"building, $L$ = 20$d$", SERIES[3][0], (0, (5, 1.5))),
         "b25": (r"building, $L$ = 25$d$", SERIES[4][0], (0, (1.5, 1.2)))}


def fig_web():
    rs = {(r["connection"], r["path"]): r for r in table()}
    fig, axs = plt.subplots(1, 2, figsize=(WIDTH, 2.65), constrained_layout=True)
    for ax, (title, cn, paths), letter in zip(axs, WEB, "ab"):
        Rf = rs[(cn, "b15")]["R_f"]
        for p in paths:
            s = summary(f"p_{cn}_{p}")
            w = np.array(s["web_deflection"])
            V, d = w[:, 0], w[:, 1]
            k = np.maximum.accumulate(d) <= 15.0
            lab, col, ls = PATHS[p]
            ax.plot(d[k], V[k] / Rf, color=col, ls=ls, lw=1.4)
            v5 = rs[(cn, p)]["web_5mm"]
            ax.plot(5.0, v5 / Rf, "o", ms=4, mfc=col, mec=col, zorder=4)
        for x in (3, 5, 10):
            ax.axvline(x, color=INK2, lw=0.6, ls=":", zorder=1)
        ax.axhline(1.0, color=INK2, lw=0.8, ls="--", zorder=1)
        ax.set_xlim(0, 15)
        ax.set_xticks([0, 3, 5, 10, 15])
        ax.set_ylim(0, 2.0)
        ax.set_xlabel("Girder web out-of-plane deflection (mm)")
        ax.set_ylabel(r"$V\,/\,R_f$")
        ax.set_title(title + "\n" + rf"$R_f$ = {Rf:.0f} kN", loc="left", pad=3)
        style(ax)
        panel(ax, letter)
    h = [plt.Line2D([], [], color=c, ls=ls, lw=1.4, label=l) for l, c, ls in PATHS.values()]
    fig.legend(handles=h, frameon=False, loc="outside lower center", ncol=4, handletextpad=0.4,
               columnspacing=1.2)
    return save(fig, "F4_web.png")


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, name)
    fig.savefig(p, dpi=DPI)
    plt.close(fig)
    return p


if __name__ == "__main__":
    for f in (fig_validation, fig_parametric, fig_web):
        print(f())
