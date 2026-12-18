# Module 02 — Micro-bump inductance in a 2.5D RDL channel

## 1. Introduction

Can a package transition add delay while leaving transmission magnitude almost unchanged? We compare the 5 mm high-resistance redistribution layer (RDL) from [Module 01](../01_rlgc_rdl_channel/) with two versions of the same link. Each end adds a micro-bump and two pads. Only the bump inductance changes between **A (50 pH)** and **B (100 pH)**.

## 2. Implementation

![TX and RX each contain two 10 fF shunt pads and one series bump surrounding a 5 mm RDL](results/fig01_bump_model.png)

The [notebook](02_package_cascade.ipynb) builds the distributed line with [channel.py](../../src/channel.py) and the mirrored transitions with [package.py](../../src/package.py). At each frequency it multiplies the ABCD matrices in signal-path order and converts the result to S-parameters.

$$
T_{\mathrm{pkg}}=T_{\mathrm{TX}}T_{\mathrm{RDL}}T_{\mathrm{RX}}
=\begin{bmatrix}A&B\\C&D\end{bmatrix},
\qquad S_{21}=\frac{2}{A+B/Z_0+CZ_0+D}.
$$

| Model input | Value |
| --- | --- |
| RDL per mm | 6 Ω, 0.3333 nH, 0.1333 pF |
| Dielectric loss | $G'=\omega C'\tan\delta$, $\tan\delta=0.01$, zero DC leakage |
| Each transition | 10 fF die pad, 50 or 100 pH series bump, 10 fF interposer pad, zero bump resistance |
| Ports and sweep | 50 Ω at both ports, 50 MHz to 40 GHz in 50 MHz steps (800 points) |

## 3. Results

![Absolute reflection and transmission above their differences from the bare RDL](results/fig02_bump_magnitude.png)

*Figure 1. The 50 pH transmission curve overlaps the bare response at this scale. The 100 pH curve crosses it several times.*

![Changes in S11 and S21 magnitude and unwrapped phase relative to the bare line](results/module02_delta.png)

*Figure 2. For each S-parameter, the complex ratio of package to bare response gives the magnitude change in dB and the unwrapped phase difference. Phase near a reflection minimum is sensitive to small changes.*

| At 30 GHz | S11 (dB) | S21 (dB) | ΔS21 (dB) | Δ phase of S21 |
| --- | ---: | ---: | ---: | ---: |
| Bare RDL | −39.72 | −2.87388 | 0 | 0° |
| A · 50 pH | −40.83 | −2.87374 | +0.00014 | −21.63° |
| B · 100 pH | −17.81 | −2.97097 | −0.09709 | −32.37° |

**A** stays within 0.0007 dB of bare transmission across the sweep. **B** reaches +0.0552 dB relative to bare at 7.5 GHz and −0.1269 dB at 40 GHz. All three models pass reciprocity and passivity checks at 800/800 points. The largest reciprocity error is below $10^{-15}$ and the maximum singular value is 0.99988983.

## 4. Discussion

**Why the curves start together.** At DC the inductors short and the capacitors open. Only the 30 Ω line resistance remains, so the common limit is $20\log_{10}(100/130)=-2.28$ dB. The sweep starts at 50 MHz. Conductor and dielectric dissipation in the RDL set the broad downward trend.

**Why 50 pH changes phase.** For either lossless transition terminated in $Z_0$, let $C_\Sigma=C_d+C_i$. When $\omega L_b/Z_0\ll1$ and $\omega Z_0C_\Sigma\ll1$,

$$
S_{11,\mathrm{tr}}\approx\frac{j\omega}{2}\left(\frac{L_b}{Z_0}-Z_0C_\Sigma\right),
\qquad
S_{21,\mathrm{tr}}\approx1-\frac{j\omega}{2}\left(\frac{L_b}{Z_0}+Z_0C_\Sigma\right).
$$

At $L_b=Z_0^2C_\Sigma=50$ pH the first-order reflection cancels. The delay terms add to about 1 ps per transition, predicting 21.6° of lag at 30 GHz. A common phase shift preserves the relative phases of transmitted paths, so their combined magnitude barely changes. The RDL still reflects.

**Why 100 pH produces ripple.** The bare line already supports multiple reflections. Its reflection minima near 15 and 30 GHz occur close to integer half-wavelengths. The 100 pH transitions change the amplitude and phase of the waves reflected back into the line. Each extra round trip adds propagation phase, so contributions reinforce or cancel as frequency changes. The new reflection minima lie near 12.9, 21.6 and 35.8 GHz. At 21.6 GHz, reflection falls by 10.39 dB relative to bare. At 30 GHz it rises by 21.91 dB because the bare reflection is exceptionally small.

**Why a large reflection change can accompany a small transmission change.** With port 2 matched, $|S_{11}|^2+|S_{21}|^2+P_{\mathrm{diss}}/P_{\mathrm{in}}=1$. At 30 GHz, moving from bare to B raises reflected power from 0.011% to 1.657% of incident power. Transmitted power falls from 51.60% to 50.45%, while dissipation falls from 48.39% to 47.89%. A positive ΔS21 elsewhere means less insertion loss relative to bare. The channel remains passive.

**Design implication.** Check phase alongside magnitude when evaluating a compensated transition. The 50 pH result depends on pad capacitance and port impedance. This model assumes an ideal return path and omits skin effect, proximity effect and coupling to neighboring lines.
