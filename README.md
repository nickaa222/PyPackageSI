# PyPackageSI

Python experiments in signal integrity for advanced package interconnects. Follow a 5 mm redistribution layer (RDL) from a distributed RLGC model to a two-port channel with micro-bumps and pads.

| Module | Engineering question | Explore |
| --- | --- | --- |
| 01 · Distributed RLGC | How do conductor and dielectric losses affect impedance, reflection and transmission? | [Report](experiments/01_rlgc_rdl_channel/) · [Notebook](experiments/01_rlgc_rdl_channel/01_rlgc_rdl_channel.ipynb) |
| 02 · Package cascade | Can a transition change phase while leaving transmission magnitude nearly unchanged? | [Report](experiments/02_package_cascade/) · [Notebook](experiments/02_package_cascade/02_package_cascade.ipynb) |

![Package model with two pad–bump–pad transitions and a distributed RDL](experiments/02_package_cascade/results/fig01_bump_model.png)

**At 30 GHz**, two 50 pH bumps with 10 fF pads at each end change transmission by just +0.00014 dB and add 21.63° of phase lag relative to the bare RDL. Doubling each bump inductance shifts the reflection minima and reduces transmission by 0.097 dB at the same frequency.

## Run the experiments

From the repository root, install the dependencies in your Python environment.

```bash
python -m pip install numpy matplotlib scikit-rf jupyterlab ipykernel
python -m jupyterlab
```

Open either notebook and run all cells from the top. In VS Code, select the same Python environment as the notebook kernel. Each notebook writes its report figures to its own `results/` folder.

[Channel model](src/channel.py) · [Package model and physical checks](src/package.py)

These are circuit simulations with 50 Ω port references. The numerical examples use illustrative parameters and do not represent measured hardware.
