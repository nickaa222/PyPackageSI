# PyPackageSI

Python experiments in signal integrity for advanced package interconnects. Follow a 5 mm redistribution layer (RDL) from distributed RLGC modeling and package-level S-parameters to time-domain reflectometry (TDR) and impedance discontinuity localization.

| Module | Engineering question | Explore |
| --- | --- | --- |
| 01 · Distributed RLGC | How do conductor and dielectric losses affect impedance, reflection and transmission? | [Report](experiments/01_rlgc_rdl_channel/) · [Notebook](experiments/01_rlgc_rdl_channel/01_rlgc_rdl_channel.ipynb) |
| 02 · Package cascade | Can a transition change phase while leaving transmission magnitude nearly unchanged? | [Report](experiments/02_package_cascade/) · [Notebook](experiments/02_package_cascade/02_package_cascade.ipynb) |
| 03 · TDR impedance analysis | How accurately can TDR locate package discontinuities, and how do loss, rise time and bandwidth affect the result? | [Report](experiments/03_tdr_impedance/) · [Notebook](experiments/03_tdr_impedance/03_tdr_impedance.ipynb) |

![Package model with two pad–bump–pad transitions and a distributed RDL](experiments/02_package_cascade/results/fig01_bump_model.png)

**At 30 GHz**, two 50 pH bumps with 10 fF pads at each end change transmission by just +0.00014 dB and add 21.63° of phase lag relative to the bare RDL. Doubling each bump inductance shifts the reflection minima and reduces transmission by 0.097 dB at the same frequency.

**In the time domain**, a 25 ps incident step locates a series resistor at its known position of 2.50 mm on a lossless line. Applying the same TDR method to the package reveals how LC compensation, distributed loss and finite bandwidth affect the visibility and apparent location of reflections.

## Run the experiments

From the repository root, install the dependencies in your Python environment.

```bash
python -m pip install numpy matplotlib scikit-rf jupyterlab ipykernel
python -m jupyterlab
```

Open any notebook and run all cells from the top. In VS Code, select the same Python environment as the notebook kernel. Each notebook writes its figures to its own `results/` folder.

For Module 03, run `%run -i report_metrics.py` in a notebook cell after completing all three experiments to reproduce the additional report figures and quantitative sweep results.

[Channel model](src/channel.py) · [Package model and physical checks](src/package.py)

These are circuit simulations with 50 Ω port references. The numerical examples use illustrative parameters and do not represent measured hardware.