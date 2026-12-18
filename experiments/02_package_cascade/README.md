# Module 02 — How Micro-Bump Inductance Affects a 2.5D RDL Channel

## 1. Introduction

In Module 01, we characterized the S-parameter response of a bare 5 mm redistribution layer (RDL). In practical advanced packaging, however, signals must also traverse pad–bump–pad micro-bump transitions at both the transmitter and receiver ends. This module demonstrates how to model multi-section interconnects via ABCD matrix cascading and investigates a key question: can a micro-bump transition preserve transmission magnitude while adding delay? We compare the bare 5 mm RDL with the same line terminated at both ends by symmetric pad–bump–pad transitions. Experiment A uses 50 pH per bump. Experiment B doubles the inductance to 100 pH while keeping both pad capacitances fixed.

## 2. Implementation

All simulations reuse the Model C high-R RDL parameters from Module 01 (`src/channel.py`) together with the ABCD cascade and S-parameter verification engine (`src/package.py`).

| Parameter | Value |
|---|---|
| RDL series resistance and inductance | 6 Ω/mm and 0.3333 nH/mm |
| RDL shunt capacitance and loss tangent | 0.1333 pF/mm and 0.01 |
| Shunt conductance per unit length | $G' = \omega C' \tan\delta$ |
| RDL length | 5 mm |
| Die and interposer pad capacitors | 10 fF each, 20 fF total per transition |
| Bump resistance | 0 Ω |
| Reference impedance | 50 Ω at both ports |
| Frequency grid | 50 MHz to 40 GHz in 50 MHz steps, 800 points |

Each transition consists of two shunt capacitors separated by a series inductor. The RDL uses the distributed transmission-line model. We cascade the ABCD matrices in physical order and convert the result to S-parameters at each frequency.

$$
T_{\mathrm{pkg}} = T_{\mathrm{TX}} T_{\mathrm{RDL}} T_{\mathrm{RX}},
\qquad
S_{21} = \frac{2}{A + B/Z_0 + C Z_0 + D}.
$$

For each response we inspect both the absolute S-parameter magnitudes and the complex package-to-bare ratio (reporting 20 times the base-10 logarithm of its magnitude and unwrapping its phase across frequency).

## 3. Results

### Absolute Magnitude Comparison (Bare RDL vs. 50 pH vs. 100 pH)

![Impact of micro-bump inductance on S11 and S21 magnitude](../../results/module02_bump_magnitude.png)



### Relative Magnitude & Unwrapped Phase Differences

![Magnitude and unwrapped phase differences relative to the bare RDL](../../results/module02_delta.png)



**Experiment A** tracks the bare transmission magnitude to within 0.0007 dB throughout the sweep. At 30 GHz the phase lags by 21.63° despite a magnitude change of only +0.00014 dB.

**Experiment B** increases transmission magnitude by 0.0552 dB at 7.5 GHz and reduces it by 0.1269 dB at 40 GHz. At 30 GHz, the reflected magnitude rises by 21.91 dB relative to a deep minimum in the bare response. The absolute reflection remains below −17 dB at that frequency.

| Channel at 30 GHz | S11 (dB) | S21 (dB) | Change in S21 phase |
|---|---:|---:|---:|
| Bare RDL | −39.72 | −2.87388 | 0° |
| A · 50 pH | −40.83 | −2.87374 | −21.63° |
| B · 100 pH | −17.81 | −2.97097 | −32.37° |

Across all three models and 800 frequencies, the largest reciprocity error $|S_{12} - S_{21}|$ was below $10^{-15}$. The largest singular value of the scattering matrix stayed below 1, consistent with passivity on this grid.

## 4. Discussion

For a single transition with its output matched, let $C_\Sigma = C_d + C_i$. Neglecting bump resistance, the first-order reflection is

$$
S_{11,\mathrm{TX}} \approx \frac{j\omega}{2}
\left(\frac{L_b}{Z_0} - Z_0 C_\Sigma\right).
$$

At 50 pH, $L_b = Z_0^2 C_\Sigma$, so the first-order reflection vanishes locally. Because the remaining higher-order mismatch is extremely small across the band (and negligible at low frequencies where $\omega L_b$ and $\omega C_\Sigma$ are tiny), the transition introduces minimal perturbation to both $|S_{11}|$ and $|S_{21}|$; the RDL still contributes its own reflection. Each transition adds approximately $(L_b/Z_0 + Z_0 C_\Sigma)/2 = 1\text{ ps}$ of delay. Together they predict a 21.6° lag at 30 GHz, close to the calculated 21.63°. A common delay rotates the transmitted phasor without changing its magnitude. **This directly explains why the 50 pH $|S_{11}|$ and $|S_{21}|$ magnitude curves nearly overlap the bare RDL across the entire sweep—a well-compensated micro-bump adds phase delay without degrading insertion loss.**

At 100 pH the first-order reflection term remains. The observed ripple is consistent with stronger reflected paths interfering with the direct signal. A path that traverses the RDL twice more accumulates additional propagation phase, so its contribution can reinforce or weaken transmission as frequency changes. The magnitude plots alone cannot isolate individual paths. A positive change in S21 indicates less insertion loss relative to the bare line at that frequency. **This is why doubling the micro-bump inductance to 100 pH introduces pronounced ripples in both $|S_{11}|$ and $|S_{21}|$—and degrades return loss by 21.91 dB at 30 GHz—rather than tracking the smooth bare-RDL curve.**

The model assumes an ideal return path and omits skin effect, proximity effect, and coupling to adjacent lines. The compensation condition depends on pad capacitance and reference impedance. It does not establish a universal optimum bump inductance. **Overall, matching micro-bump inductance to pad capacitance ($L_b \approx Z_0^2 C_\Sigma$) is critical for preserving broadband return loss and preventing ripple-induced signal integrity degradation in 2.5D RDL interconnects.**
