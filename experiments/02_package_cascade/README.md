# Module 02 — Micro-bump inductance in a 2.5D RDL channel

## 1. Introduction

Can a package transition add delay while leaving transmission magnitude almost unchanged? We compare the 5 mm high-resistance redistribution layer (RDL) from [Module 01](../01_rlgc_rdl_channel/) with two versions of the same link. Each end adds a micro-bump and two pads. Only the bump inductance changes between **A (50 pH)** and **B (100 pH)**.

## 2. Implementation

![TX and RX each contain two 10 fF shunt pads and one series bump surrounding a 5 mm RDL](results/fig01_bump_model.png)

The [notebook](02_package_cascade.ipynb) builds the distributed line with [channel.py](../../src/channel.py) and the mirrored transitions with [package.py](../../src/package.py). At each frequency it multiplies the ABCD matrices in signal-path order and converts the result to S-parameters.

```math
T_{\mathrm{pkg}}=T_{\mathrm{TX}}T_{\mathrm{RDL}}T_{\mathrm{RX}}
=\begin{bmatrix}
A & B \\
C & D
\end{bmatrix},
\qquad S_{21}=\frac{2}{A+B/Z_0+CZ_0+D}.
```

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

**Why the three S11 curves share one starting point and the three S21 curves share another.**

At DC, inductors act as shorts and capacitors as open circuits. With zero bump resistance, each 50 pH or 100 pH transition has $S_{11,\mathrm{tr}}(0)=0$ and $S_{21,\mathrm{tr}}(0)=1$. These values are exact for both inductances, independent of first-order compensation.

The bare RDL and both package channels therefore reduce to the same series resistance $R_{\mathrm{dc}}=30\,\Omega$. With port 2 terminated in $Z_0=50\,\Omega$, port 1 sees $80\,\Omega$. For all three channels, the DC coefficients are

$$
S_{11}(0)=\frac{R_{\mathrm{dc}}}{2Z_0+R_{\mathrm{dc}}}=\frac{30}{130},
\qquad
S_{21}(0)=\frac{2Z_0}{2Z_0+R_{\mathrm{dc}}}=\frac{100}{130}.
$$

The common DC magnitudes are **−12.74 dB for S11** and **−2.28 dB for S21**. At the first simulated point, 50 MHz, the spread within each group is below 0.00001 dB, so the three traces appear to coincide in each plot. Conductor and dielectric losses in the RDL account for the broad decline in transmission as frequency increases.

### 4.1 Experiment A · 50 pH

**Why the S11 magnitude follows the bare RDL.** Consider either pad–bump–pad transition on its own, terminated in $Z_0$. Let $C_\Sigma=C_d+C_i=20$ fF. When $\omega L_b/Z_0\ll1$ and $\omega Z_0 C_\Sigma\ll1$, the first-order responses are

$$
S_{11,\mathrm{tr}}\approx\frac{j\omega}{2}
\left(\frac{L_b}{Z_0}-Z_0C_\Sigma\right),
\qquad
S_{21,\mathrm{tr}}\approx1-\frac{j\omega}{2}
\left(\frac{L_b}{Z_0}+Z_0C_\Sigma\right).
$$

At $L_b=Z_0^2C_\Sigma=50$ pH, the first-order reflection cancels. Equal pad capacitances leave a leading reflection term proportional to $\omega^3$. Both transitions therefore add little reflection over this sweep. The RDL still reflects, and its minima near 15 and 30 GHz remain visible. Near the second minimum, even a small change in reflected amplitude produces a 1.12 dB decrease at 30 GHz.

**Why the S21 magnitude barely changes.** Only the two transitions are lossless here. Each contains ideal capacitors and an ideal inductor with $R_b=0$, while the high-resistance RDL dissipates power. For a single transition with a matched output,

$$
|S_{11,\mathrm{tr}}|^2+|S_{21,\mathrm{tr}}|^2=1,\qquad
|S_{11,\mathrm{tr}}|\ll1\ \Rightarrow\ |S_{21,\mathrm{tr}}|\approx1.
$$

Each end passes almost all incident power and sends very little back for another round trip. The lossy RDL still sets the transmission magnitude. Across 800 points, the largest absolute change in $S_{21}$ magnitude is **0.00069 dB**.

**Why the S21 phase still changes.** The inductive and capacitive terms add in transmission. Each transition contributes approximately $(L_b/Z_0+Z_0C_\Sigma)/2=1$ ps of delay. The two ends predict 21.6° of lag at 30 GHz, close to the simulated **21.63°**. To first order, the transmitted paths share this extra delay. Their relative phases, and hence the magnitude of their sum, barely change.

### 4.2 Experiment B · 100 pH

**Why the S11 minima move.** Doubling $L_b$ leaves a first-order inductive reflection. The bare RDL already has reflections at both interfaces that partially cancel near integer multiples of a half-wavelength. The transitions change the amplitudes and phases of the waves returning to port 1. The new minima occur near **12.9, 21.6 and 35.8 GHz**. Relative to bare, $S_{11}$ falls by 10.39 dB at 21.6 GHz and rises by 21.91 dB at 30 GHz. Increasing inductance can therefore improve matching at one frequency and worsen it at another.

**Why S21 develops ripple.** At port 2, the direct wave combines with waves that have made extra round trips. Each trip contributes the propagation factor $e^{-2\alpha\ell}e^{-j2\beta\ell}$ as well as reflections at both ends. The stronger mismatch changes the weight and relative phase of these paths. As frequency varies, they reinforce or weaken the transmitted wave. Relative to bare, $S_{21}$ changes by **+0.0552 dB at 7.5 GHz** and **−0.1269 dB at 40 GHz**. A positive difference means lower insertion loss at that frequency. All three channels pass the passivity check at every sampled frequency.

### 4.3 At 30 GHz, why does S11 rise by 21.91 dB while S21 falls by only 0.097 dB?

**Experiment B (100 pH) vs. bare RDL at 30 GHz.** With port 2 matched, the complete channel obeys $|S_{11}|^2+|S_{21}|^2+P_{\mathrm{diss}}/P_{\mathrm{in}}=1$.

| Channel at 30 GHz | Reflected | Transmitted | Dissipated |
| --- | ---: | ---: | ---: |
| Bare RDL | 0.011% | 51.596% | 48.394% |
| A · 50 pH | 0.008% | 51.597% | 48.395% |
| B · 100 pH | 1.657% | 50.455% | 47.888% |

*Percentages of incident power, rounded independently. Ratios below use the unrounded values.*

A dB difference measures a ratio. For reflection ($i=1$) and transmission ($i=2$),

$$
\Delta S_{i1,\mathrm{dB}}
=20\log_{10}\frac{|S_{i1}^{(\mathrm{B})}|}{|S_{i1}^{(\mathrm{bare})}|}
=10\log_{10}\frac{|S_{i1}^{(\mathrm{B})}|^2}{|S_{i1}^{(\mathrm{bare})}|^2}.
$$

The bare RDL is near a reflection minimum. Experiment B reflects **155.2 times** as much power (+21.91 dB), yet still reflects only 1.657% of the incident power. It transmits **97.79%** of the power transmitted by the bare line (−0.097 dB).

From bare to B, reflection rises by 1.646 percentage points and dissipation falls by 0.506 points. Transmission therefore falls by about 1.14 points. The RDL parameters are unchanged, but the wave pattern inside it changes the power dissipated.

### 4.4 Design implications and model limitations

Check both magnitude and phase when selecting a bump inductance. The 50 pH compensation point depends on the 10 fF pads and 50 Ω reference. This model assumes an ideal return path and omits skin effect, proximity effect and coupling to neighboring lines.
