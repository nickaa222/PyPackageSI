# PyPackageSI

Python experiments in signal integrity for advanced package interconnects. All four modules study the same 5 mm redistribution layer (RDL) and 2.5D package transition structure, progressing from distributed RLGC modeling and S-parameters to time-domain reflectometry (TDR) and eye-diagram margin analysis.

| Module | Engineering question | Explore |
| --- | --- | --- |
| 01 · Distributed RLGC | How do conductor and dielectric losses affect impedance, reflection and transmission? | [Report](experiments/01_rlgc_rdl_channel/) · [Notebook](experiments/01_rlgc_rdl_channel/01_rlgc_rdl_channel.ipynb) |
| 02 · Package cascade | Can a transition change phase while leaving transmission magnitude nearly unchanged? | [Report](experiments/02_package_cascade/) · [Notebook](experiments/02_package_cascade/02_package_cascade.ipynb) |
| 03 · TDR impedance analysis | How accurately can TDR locate package discontinuities, and how do loss, rise time and bandwidth affect the result? | [Report](experiments/03_tdr_impedance/) · [Notebook](experiments/03_tdr_impedance/03_tdr_impedance.ipynb) |
| 04 · Eye diagrams and margin analysis | How do data rate, channel loss, package transitions and rise time affect eye opening and margin? | [Report](experiments/04_eye_diagram/) · [Notebook](experiments/04_eye_diagram/04_eye_diagram.ipynb) |

![Package model with two pad–bump–pad transitions and a distributed RDL](experiments/02_package_cascade/results/fig01_bump_model.png)

Across all modules, the package channel cascades a 5 mm distributed RLGC RDL with symmetric pad–bump–pad transitions at both ends under 50 Ω port references.

## Run the experiments

From the repository root, install the dependencies in your Python environment.

```bash
python -m pip install numpy scipy matplotlib scikit-rf jupyterlab ipykernel
python -m jupyterlab
```

Open any notebook and run all cells from the top. In VS Code, select the same Python environment as the notebook kernel. Each notebook writes its figures to its own `results/` folder.

For Modules 03 and 04, run `%run -i report_metrics.py` from the corresponding module directory after running the notebook to reproduce the additional report figures and CSV tables.

[Channel model](src/channel.py) · [Package model and physical checks](src/package.py)

These are circuit simulations with 50 Ω port references. The numerical examples use illustrative parameters and do not represent measured hardware.
