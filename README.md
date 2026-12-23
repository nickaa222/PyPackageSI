# PyPackageSI

Python experiments in signal integrity for advanced package interconnects. Follow a 5 mm redistribution layer (RDL) from distributed RLGC modeling and package-level S-parameters to time-domain reflectometry (TDR), eye diagrams, and voltage/timing margin analysis.

| Module | Engineering question | Explore |
| --- | --- | --- |
| 01 ? Distributed RLGC | How do conductor and dielectric losses affect impedance, reflection and transmission? | [Report](experiments/01_rlgc_rdl_channel/) ? [Notebook](experiments/01_rlgc_rdl_channel/01_rlgc_rdl_channel.ipynb) |
| 02 ? Package cascade | Can a transition change phase while leaving transmission magnitude nearly unchanged? | [Report](experiments/02_package_cascade/) ? [Notebook](experiments/02_package_cascade/02_package_cascade.ipynb) |
| 03 ? TDR impedance analysis | How accurately can TDR locate package discontinuities, and how do loss, rise time and bandwidth affect the result? | [Report](experiments/03_tdr_impedance/) ? [Notebook](experiments/03_tdr_impedance/03_tdr_impedance.ipynb) |
| 04 ? Eye diagrams and margin analysis | How do data rate, channel loss, package transitions and rise time affect eye opening and margin? | [Report](experiments/04_eye_diagram/) ? [Notebook](experiments/04_eye_diagram/04_eye_diagram.ipynb) |

![Package model with two pad?bump?pad transitions and a distributed RDL](experiments/02_package_cascade/results/fig01_bump_model.png)

**At 30 GHz**, two 50 pH bumps with 10 fF pads at each end change transmission by just +0.00014 dB and add 21.63? of phase lag relative to the bare RDL. Doubling each bump inductance shifts the reflection minima and reduces transmission by 0.097 dB at the same frequency.

**In the time domain**, a 25 ps incident step locates a series resistor at its known position of 2.50 mm on a lossless line. Applying the same TDR method to the package reveals how LC compensation, distributed loss and finite bandwidth affect the visibility and apparent location of reflections.

**In eye-diagram margin analysis**, the 5 mm lossy RDL reduces 32 Gbps eye height by 109.28 mV relative to the ideal line, while the LC-compensated 50 pH package (A) tracks the bare lossy line within 0.008 mV across 10?70 Gbps. Across a 175-point sweep of data rate (10?70 Gbps) and rise time (1?25 ps), the 100 pH package (B) yields a taller eye at 10?40 Gbps, whereas at 64 Gbps the eye-height leader reverses three times (at 22.2?22.3, 8.6?8.7, and 4.4?4.5 ps) while Package A retains a slightly wider eye throughout.

![Eye height and width differences across 175 data-rate and rise-time operating points](experiments/04_eye_diagram/results/fig06_edge_map.png)

## Run the experiments

From the repository root, install the dependencies in your Python environment.

```bash
python -m pip install numpy scipy matplotlib scikit-rf jupyterlab ipykernel
python -m jupyterlab
```

Open any notebook and run all cells from the top. In VS Code, select the same Python environment as the notebook kernel. Each notebook writes its figures to its own `results/` folder.

For Modules 03 and 04, run `%run -i report_metrics.py` from the corresponding module directory after running the notebook to reproduce the additional report figures and quantitative CSV sweeps.

[Channel model](src/channel.py) ? [Package model and physical checks](src/package.py)

These are circuit simulations with 50 ? port references. The numerical examples use illustrative parameters and do not represent measured hardware.
