# Component-based finite element workflow for extended shear tabs

Open-source Python + gmsh + CalculiX workflow that generates, runs and post-processes nonlinear finite element
models of unstiffened **extended beam-to-girder shear tab connections** (beam web bolted to a plate that is fillet
welded to a girder web or a column flange), in the spirit of component-based finite element modelling (CBFEM):
plates and members are 10-node solid elements, while bolts and welds are nonlinear springs following the
load-deformation laws behind the CSA S16 / AISC 360 design checks (Crawford-Kulak bolt curve, AISC 360 J2.4
fillet weld law).

This repository accompanies the paper

> J. Mirzaei, *An open-source component-based finite element workflow for extended beam-to-girder shear tab
> connections, benchmarked against design standards and full-scale tests*.

It contains an installable Python package (`sheartab_cbfem`: the bolt and weld spring laws and the model
generator), the scripts of the study, the input data (connection and test specimen files, digitized test curves), the stored
results of every model run, and a static **results explorer**:
<https://jaymirzaei.github.io/component-based-finite-element-workflow-for-extended-shear-tabs/>

License: MIT (see [LICENSE](LICENSE)).

## Requirements

- Python 3 (tested with 3.14.4) and the packages in `requirements.txt` (gmsh 4.15.2, numpy, matplotlib; pillow
  only for re-digitizing the test curves):
  ```
  python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
  ```
- CalculiX `ccx` 2.21 for solving. The stored runs used a ccx 2.21 build with the PARDISO solver (about 1 to
  2.5 h and 1.3 GB of memory per run with 3 threads); the default SPOOLES build works but is slower. Set
  `CCX=/path/to/ccx` to choose the executable. Nothing in `results/`, the explorer or the tables needs the solver.

## Python package

The spring laws and the model generator are packaged as `sheartab_cbfem` so they can be used in other models
and studies. Install it from a clone of this repository:
```
pip install .                    # bolt and weld laws only (needs numpy)
pip install ".[generator]"       # plus the model generator (adds gmsh)
pip install -e ".[generator,test]" && python -m pytest     # development install and the tests
```

| module | content |
|---|---|
| `sheartab_cbfem.bolt` | bolt spring law: friction (slip at 0.30 x 10.6 kN), hole clearance and the Crawford-Kulak bearing curve R = R_ult (1 - e^(-0.394 delta))^0.55 (delta in mm); nominal bolt shear; fracture deformation 0.34 in. (8.6 mm) |
| `sheartab_cbfem.weld` | fillet weld spring law of AISC 360-22 J2.4 (Lesik and Kennedy) along and across the weld, and the split of the weld line into bands |
| `sheartab_cbfem.gen_springbolt` | model generator: gmsh geometry and mesh, bolt and weld springs, supports, actuator path, CalculiX deck |
| `sheartab_cbfem.gen_sheartab` | earlier generator with solid bolts and contact; shared geometry layout |
| `sheartab_cbfem.fem` | gmsh mesh to CalculiX deck helpers (C3D10 parts, surfaces, materials) |

The laws can be used on their own, for example to define bolt or weld springs in another finite element model
or to plot the curves:
```python
from sheartab_cbfem import bolt, weld

R_ult = bolt.ultimate_shear(d=19.0, Fu=825.0)              # N, 19 mm A325 bolt, threads in the shear plane
F = bolt.force(3.0, R_ult, gap_neg=0.0, gap_pos=2.0)        # N at 3 mm relative displacement
table = bolt.spring_table(R_ult, gap_neg=0.0, gap_pos=4.0)  # [(force, elongation)] for *SPRING, NONLINEAR
Rw = weld.strength(theta_deg=90.0, D=8.0, Xu=490.0, L=40.0) # N, nominal transverse strength of 40 mm of weld
curve = weld.curve(0.0, 8.0, 490.0, 40.0)                   # [(force, deformation)] along the weld
```
The generator writes one CalculiX deck from a connection file (format: `data/connections/*.json`) or from a
stored run; `--set key=value` overrides any model parameter (the dictionary `P` in `gen_springbolt.py`):
```
sheartab-generate models/my_run/my_run.inp --conn data/connections/p_w360x57_w460x68_3r_t9p5.json \
    --set weld_spring=1 --set uC=-32.0 --set uT=-96.0
sheartab-generate models/c1_rerun/c1_rerun.inp --like c1_wm
```
`src/run.sh` (below) does the same and also solves and post-processes; the scripts in `src/` work from a clone
without installing the package.

## Layout

| path | content |
|---|---|
| `sheartab_cbfem/` | the Python package (spring laws and model generator, see above) |
| `pyproject.toml` | package definition and the `sheartab-generate` command |
| `src/gen_springbolt.py`, `src/gen_sheartab.py`, `src/fem.py`, `src/weld.py` | wrappers of the package modules, so the scripts and `src/run.sh` work without installing |
| `src/post_sheartab.py`, `src/frd.py`, `src/datread.py` | post-processing: shear and rotation history, yielding, bolt and weld deformation, girder web deflection, R_FE |
| `src/path_match.py` | actuator path that makes the FE follow a measured shear-rotation curve, and the fit check |
| `src/building_path.py` | queue lines for the building loading (simply supported beam) of the parametric study |
| `src/run.sh`, `src/run_queue.sh` | generate + solve + post-process one run; run a queue of runs |
| `src/compare_design.py` | results table `results/table_design_vs_fe.csv` (R_FE and V_5mm against R_f) |
| `src/make_figures.py`, `src/plot_parametric.py`, `src/plot_vtheta.py` | figures from the stored results |
| `src/build_explorer.py` | data file of the results explorer (`docs/explorer_data.js`) |
| `src/digitize_tests.py` | scripted digitization of the test curves from the theses (PDFs not included) |
| `data/specimens/` | the seven McGill test specimens (geometry, measured materials, test events) |
| `data/tests/` | digitized measured shear-rotation curves (CSV) |
| `data/connections/` | the 25 connections of the parametric study, with the factored resistance R_f checked to CSA S16 and AISC 360 |
| `models/<run>/` | stored results of every run: `params.json` (connection and all model parameters), `<run>_vtheta.csv`, `<run>_summary.json` |
| `results/table_design_vs_fe.csv` | parametric study table |
| `docs/` | static results explorer (GitHub Pages) |
| `tests/` | tests of the bolt and weld laws (hand values) and a generator smoke test (`python -m pytest`) |

Run names: `c1_*`, `c2_*`, `c6*`, `c9*` Hertz configurations 1, 2, 6 and 9; `j6_*` Goldstein Apt specimen 6J;
`m1_*`, `m2_*` Marosi Tests 1 and 2; `*_wm*` path-matched to the test; `s*`, `c6a`-`c6e` early solid-bolt runs;
`sens_*` sensitivity runs; `p_<beam>_<girder>_<rows>r_<tab>_<loading>` parametric runs, with loading `xw` (test-rig
loading, girder ends fixed), `b15`, `b20`, `b25` (building loading, simply supported beam of span 15, 20, 25 d),
`_tr5` (re-run with a 5 mm weld end trim for runs that stopped early), `_x` (earlier rig runs with a rigid weld tie).

## Reproduce

**Results table and figures (no solver):**
```
.venv/bin/python src/compare_design.py      # -> results/table_design_vs_fe.csv
.venv/bin/python src/make_figures.py        # -> results/figures/F2_validation.png, F3_parametric.png, F4_web.png
.venv/bin/python src/plot_parametric.py     # -> results/figures/fig_param_*.png
.venv/bin/python src/build_explorer.py      # -> docs/explorer_data.js
.venv/bin/python -m pytest                  # needs pytest (pip install pytest)
```

**One validation run** (Hertz configuration 1, path-matched to the test). Re-run the stored model with every
parameter taken from its `params.json`, then check the fit to the test curve:
```
src/run.sh gen_springbolt c1_rerun --like c1_wm
.venv/bin/python src/path_match.py models/c1_rerun/c1_rerun data/tests/hertz_c1_vtheta.csv --upto 0.0168 --check
```
From scratch, the matched path comes from two base runs with different actuator directions:
```
src/run.sh gen_springbolt c1_w  --conn data/specimens/hertz_c1.json --set weld_spring=1 --set uC=-20 --set uT=-90
src/run.sh gen_springbolt c1_wp --conn data/specimens/hertz_c1.json --set weld_spring=1 --set path="-0.25,2.4;-20.25,-147.6"
PATH_STR=$(.venv/bin/python src/path_match.py models/c1_w/c1_w models/c1_wp/c1_wp data/tests/hertz_c1_vtheta.csv --upto 0.017 --extend 0.030)
src/run.sh gen_springbolt c1_wm --conn data/specimens/hertz_c1.json --set weld_spring=1 --set Rult=116700 --set path="$PATH_STR"
```
(running these overwrites the stored results of those runs; use new names to keep them.)

**One parametric run** (W360x57 beam, 3 bolt rows, W460x68 girder), test-rig loading and building loading:
```
src/run.sh gen_springbolt p_w360x57_w460x68_3r_t9p5_xw --conn data/connections/p_w360x57_w460x68_3r_t9p5.json \
    --set uC=-32.0 --set uT=-96.0 --set weld_spring=1
.venv/bin/python src/building_path.py --spans 15 data/connections/p_w360x57_w460x68_3r_t9p5.json > models/queue.txt
src/run_queue.sh
.venv/bin/python src/compare_design.py
```
`NOSOLVE=1 src/run.sh ...` only writes the deck (a few seconds). `src/run.sh` writes `models/<run>/<run>.inp`,
runs `ccx` and calls `src/post_sheartab.py`, which writes `<run>_vtheta.csv` and `<run>_summary.json`.

## Results explorer

Online: <https://jaymirzaei.github.io/component-based-finite-element-workflow-for-extended-shear-tabs/>.
Locally: open `docs/index.html` in a browser, or serve the folder (`python3 -m http.server -d docs 8000`, then
<http://localhost:8000>). Pick a test specimen or a parametric connection and the runs to compare: shear against
connection rotation (with the test curves), shear against girder web deflection, R_FE / R_f and V_5mm / R_f,
and an overview table of the parametric study. The page is plain HTML and JavaScript with no external resources.

## Data sources

The test specimens (`data/specimens/`) and the digitized shear-rotation curves (`data/tests/`) are taken from:

- Hertz, J. (2014). *Testing of extended shear tab connections subjected to shear.* M.Eng. thesis, McGill
  University, Montreal. (configurations 1, 2, 6, 9)
- Goldstein Apt, N. (2015). *Testing of extended shear tab and coped beam-to-girder connections subject to shear
  loading.* M.Eng. thesis, McGill University, Montreal. (specimen 6J and a second record of configuration 6)
- Marosi, M. (2011). *Behaviour of single and double row bolted shear tab connections and weld retrofits.* M.Eng.
  thesis, McGill University, Montreal. (Tests 1 and 2)

The curves were digitized with `src/digitize_tests.py` from the thesis figures; the theses themselves are not
redistributed (they are available from McGill eScholarship). Digitization adds an error of a few percent.
The parametric connections were designed for shear only and checked to CSA S16 and AISC 360; their factored
resistance R_f and governing check are stored in `data/connections/*.json` under `design`.

## Limitations

The models are monotonic and quasi-static with nominal or reported material properties and no residual stresses,
weld defects or fracture of the plates themselves (fracture is detected from the bolt and weld spring deformation
in post-processing); bolts are springs with an uncoupled in-plane law, snug-tight friction and hole clearance,
and welds are banded springs with the AISC 360 J2.4 law, so local effects such as bolt bending, thread
engagement and weld heat-affected zones are not represented. The girder is a short segment with fixed ends (or
the slab restraint described in the run parameters), and the building loading is a single point load on a
simply supported beam equivalent to a uniform load. The validation covers seven full-scale tests from one
laboratory and the parametric study covers 25 connections with 3/4 in. A325 bolts and 350W steel; results
outside that range, and the 5 mm girder web deflection measure, should be used with judgement.
