# Module 03 — Locating package reflections with TDR

[中文版](README.zh-CN.md)

## 1. Introduction

Can reflections at Port 1 locate the two transitions on a 5 mm redistribution layer (RDL)? We first check time-domain reflectometry (TDR) against a component at a known position, then test how line loss, rise time and bandwidth affect peak height and location.

## 2. Implementation

The [notebook](03_tdr_impedance.ipynb) multiplies complex $S_{11}$ at Port 1 by the spectrum of a 1 V Gaussian step. The inverse FFT gives the reflected voltage, which we convert to apparent impedance below. We measure round-trip time from the incident midpoint, multiply by 0.15 mm/ps and divide by two to estimate distance.

$$
\rho(t)=\frac{\mathrm{IFFT}\{S_{11}(f)V_{\mathrm{inc}}(f)\}}{\Delta V_{\mathrm{inc}}},
\qquad
Z_{\mathrm{TDR}}(t)=Z_0\frac{1+\rho(t)}{1-\rho(t)}.
$$

| Experiment | Fixed conditions | Comparison |
| --- | --- | --- |
| 1 · Location check | 5 mm lossless 50 Ω line, 25 ps, 40 GHz | Test series 5 Ω, series 100 pH and shunt 40 fF separately at 2.50 mm |
| 2 · Package reflections | Module 02 π model, 10 fF per pad, same excitation as Experiment 1 | Compare bare, A and B on lossless and lossy RDLs. Only the series inductance per bump changes between A (50 pH) and B (100 pH) |
| 3 · Bandwidth | Lossy B and bare RDL | Vary rise time at 40 GHz, then vary cutoff at a 1 ps target |

**Reproduce the results.** After running the notebook, run `%run -i report_metrics.py` to update Figures 2 and 3 and the [sweep table](results/sweep_metrics.csv).

## 3. Results

### 3.1 Experiment 1 · One component at a known location

![(a) Series L, (b) shunt C and (c) series R](results/fig06_tdr_position.png)

*Figure 1. The dotted line marks the true position of 2.50 mm. Each dot marks the estimated position.*

| Figure 1 | Marker | Estimate | Apparent impedance |
| --- | --- | ---: | --- |
| (a) · series 100 pH | Peak | 2.563 mm | Peaks at 54.18 Ω, returns to 50 Ω |
| (b) · shunt 40 fF | Dip | 2.563 mm | Dips to 46.14 Ω, returns to 50 Ω |
| (c) · series 5 Ω | Reflected voltage midpoint | 2.500 mm | 52.44 Ω at the marker, settles at 55 Ω |

### 3.2 Experiment 2 · Bare RDL versus two π-network packages

**Key to Figures 2 and 3.** Blue denotes the bare RDL. A (dashed orange) and B (solid green) use the Module 02 π model. Only the **series inductance of each micro-bump** changes, from 50 pH in A to 100 pH in B at both TX and RX. Each pad stays at 10 fF.

![Absolute impedance on lossless and lossy lines](results/fig08_rdl_loss.png)

*Figure 2. Package impedance for (a) a lossless RDL and (b) a lossy RDL at 25 ps and 40 GHz. The vertical scales differ.*

![A minus bare and B minus bare on the lossy line](results/fig09_tdr_delta.png)

*Figure 3. Subtract the blue trace in Figure 2(b) from the orange and green traces separately. Zero means agreement with the lossy bare line.*

### 3.3 Experiment 3 · Rise time and bandwidth for lossy package B

Figures 4 and 5 show (a) the reconstructed incident edge, (b) the apparent impedance of Package B and (c) the impedance difference between B and the bare RDL. Each bump in B is 100 pH.

![Four target rise times at 40 GHz](results/fig10_rise_time.png)

*Figure 4. At 40 GHz, targets of 50, 25, 10 and 1 ps reconstruct as 50.00, 24.92, 13.30 and 11.17 ps.*

![Four frequency cutoffs for a 1 ps target](results/fig11_bandwidth.png)

*Figure 5. The target stays at 1 ps. The blue 40 GHz trace repeats the dashed 1 ps case in Figure 4. The inset in (a) shows ±2 ps around the midpoint.*

| Cutoff | Reconstructed rise | Incident overshoot | TX ΔZ peak | RX ΔZ peak | TX / RX peak positions |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 40 GHz | 11.17 ps | 8.90% | +3.51 Ω | +3.10 Ω | 0.026 / 5.501 mm |
| 200 GHz | 2.33 ps | 7.79% | +26.65 Ω | +14.69 Ω | 0.116 / 5.359 mm |
| 500 GHz | 1.17 ps | 3.28% | +64.99 Ω | +16.63 Ω | 0.101 / 5.348 mm |
| 1000 GHz | 1.00 ps | 0.13% | +67.02 Ω | +16.56 Ω | 0.090 / 5.344 mm |

Peaks are the largest samples in Figure 5(c) within ±1.5 mm of 0 and 5 mm. Overshoot uses the highest incident voltage in the first 200 ps after the midpoint, relative to 1 V.

## 4. Discussion

### 4.1 Experiment 1 · What produces the peak, dip and step in Figure 1?

**Figure 1(a) · Why does a series inductor produce a peak?** As the current rises, the inductor develops a voltage drop $v_L=L\,di/dt$ that opposes the increase in current. The resulting positive reflection raises the apparent impedance. Once the current settles, the voltage drop vanishes and the trace returns to 50 Ω.

**Figure 1(b) · Why does a shunt capacitor produce a dip?** As the node voltage rises, the capacitor draws charging current $i_C=C\,dv/dt$. The extra path to ground lowers the node voltage relative to the bare line. The resulting negative reflection lowers the apparent impedance. Once the voltage settles, charging stops and the trace returns to 50 Ω.

**Figure 1(c) · Why does the series resistor produce a lasting step?** The voltage drop $v_R=Ri$ persists after the current settles. The trace rises from 50 Ω to 55 Ω and stays there.

**Figure 1(c) · Why does the resistor marker land at 2.50 mm?** On this matched, lossless line the 5 Ω resistor has a frequency-independent reflection coefficient $R/(2Z_0+R)=1/21$. The [reflected edge](results/fig04_reflection_domains.png) keeps the incident shape at 1/21 of the amplitude. Only the round trip delays it. The incident edge reaches 0.50 V (half of 1 V) at 0 ps. The reflected edge reaches 23.81 mV (half of 47.62 mV) at 33.33 ps. The interval between those two crossings gives the round-trip delay.

$$
x=\frac{v_{\mathrm{eff}}\Delta t_{50}}{2}
=\frac{0.15\,\mathrm{mm/ps}\times33.33\,\mathrm{ps}}{2}
\approx 2.50\,\mathrm{mm}.
$$

The [resistor marker](results/fig05_tdr_resistor.png) gives the location **2.50 mm** on the horizontal axis and the apparent impedance **52.44 Ω** at that instant on the vertical axis.

**Figures 1(a) and 1(b) · Why do both extrema arrive late?** Building the magnetic field in the inductor and charging the capacitor take time. The current through the inductor and the voltage across the capacitor therefore reach their steepest slopes just after the incident midpoint. The reflection peak and dip follow those slopes. The series inductor sees the two 50 Ω lines in series, while the shunt capacitor sees them in parallel. With 100 pH and 40 fF, the two time constants coincide.

$$
\tau_L=\frac{L}{2Z_0}=1\,\mathrm{ps},\qquad
\tau_C=\frac{Z_0C}{2}=1\,\mathrm{ps}.
$$

In Figures 1(a) and 1(b), the sampled peak and dip both occur at **2.563 mm**, about 0.063 mm beyond the actual component position of 2.50 mm.

### 4.2 Experiment 2 · Package transitions and RDL loss

**Figure 2(a) · Where do the two peaks on the lossless line come from?** The green trace for B peaks at about 52.05 Ω near both 0 and 5 mm. The first reflection comes directly from the TX transition. The second returns to Port 1 from the RX transition. The two π networks are identical and the line has no attenuation, so the peaks are nearly equal.

**Figure 2(a) · Why does B show peaks while A follows the bare line?** Each peak reflects the combined effect of one micro-bump and two pads. On a rising edge, the series inductance produces a positive reflection and the shunt capacitances produce a negative one. The first-order compensation condition from Module 02 gives

$$
L_{\mathrm{comp}}=Z_0^2(C_d+C_i)=(50\,\Omega)^2\times20\,\mathrm{fF}=50\,\mathrm{pH}.
$$

Each 50 pH bump in A meets this condition, cancelling the first-order reflection. B increases only the bump inductance to 100 pH. With the pad capacitances unchanged, both transitions produce a net positive reflection.

**Figure 2(b) · Why are the peaks harder to see with loss?** The bare trace rises along the resistive RDL, obscuring the small features at either end of B. At steady state the inductors act as shorts and the capacitors as opens. All three traces approach 80 Ω, the sum of the 30 Ω line resistance and the 50 Ω termination.

**Figure 3 · Subtracting the bare trace reveals both peaks in B.** Subtracting blue from green in Figure 2(b) gives +1.53 Ω near TX and +1.43 Ω near RX. The lossless comparison in Figure 2(a) associates these peaks with the residual inductive response of each π network. The RX echo traverses the lossy RDL twice, contributing to the smaller far-end peak.

**Figure 3 · Why do both difference traces dip in the middle?** At 2.50 mm, A and B fall 0.88 Ω and 1.24 Ω below bare, respectively. The transitions delay the returning wave. A delayed trace reads lower at the same instant wherever the bare baseline rises. Neither model adds a midpoint capacitor.

**Quantitative check for package A.** First-order reflection cancels in A, yet each TX crossing adds $\tau_{\mathrm{TX}}\approx[L_b/Z_0+Z_0(C_d+C_i)]/2=1$ ps. The round trip through TX adds about 2 ps. Delaying the bare trace by 2 ps and subtracting the original predicts **−0.8776 Ω** at 2.50 mm, close to the simulated **−0.8773 Ω** for A minus bare. The maximum absolute residual over 0–5 mm is 4.65 mΩ. The delay accounts for the dip in A. B also has residual reflections at both ends.

### 4.3 Experiment 3 · Varying target rise time at 40 GHz

**Figure 4(a) · Why do the 10 ps and 1 ps edges look similar?** The 50 and 25 ps edges closely follow their targets. The 10 and 1 ps targets reconstruct as 13.30 and 11.17 ps. The Gaussian relation $f_{3\mathrm{dB}}\approx0.34/t_r$ gives about 34 and 340 GHz for the latter two. A hard cutoff at 40 GHz removes high-frequency content needed by both edges.

**Figures 4(b) and 4(c) · Why do faster edges reveal both transitions?** Reducing the target from 50 to 25 ps raises the B-minus-bare peak from 0.56 to 1.53 Ω at TX and from 0.52 to 1.43 Ω at RX. The same voltage change takes less time, producing a stronger, narrower net inductive response at each end. The DC resistance stays fixed, so all traces in Figure 4(b) still approach 80 Ω.

**Figures 4(a) and 4(c) · Do the extra ripples in the 10 ps and 1 ps traces indicate additional impedance discontinuities?** The incident edges in Figure 4(a) already show ringing, and the package geometry is unchanged. The ripples in Figure 4(c) therefore provide insufficient evidence of a new discontinuity. To check how much the cutoff contributes, Figure 5 keeps the 1 ps target and changes only the cutoff.

### 4.4 Experiment 3 · Bandwidth, waveform fidelity and localization at a 1 ps target

**Figure 5(a) · Ringing decreases as bandwidth increases.** Raising the cutoff from 40 to 1000 GHz shortens the reconstructed rise time from 11.17 to 1.00 ps and reduces incident overshoot from 8.90% to 0.13%. The spectrum has decayed further by the higher cutoff, so truncation produces less ringing.

**Figures 5(b) and 5(c) · Why is the TX peak much larger than the RX peak?** At 1000 GHz, Figure 5(c) shows difference peaks of 67.02 Ω at TX and 16.56 Ω at RX. The TX reflection returns directly to Port 1. The RX echo crosses the entire RDL twice. The round-trip line factor $e^{-2\alpha(f)\ell}$ attenuates high frequencies more strongly, reducing the sharp far-end peak. Figure 5(b) shows the apparent impedance of B. Figure 5(c) subtracts the bare value at each position.

**Figure 5(c) and the peak-location table · How accurate is the location once the peak settles?** Raising the cutoff from 500 to 1000 GHz moves the RX peak only from 5.348 to 5.344 mm, yet it remains 0.344 mm beyond RX. The distance conversion includes transition delay. A first-order estimate of 1.5 ps per TX crossing alone corresponds to 0.225 mm round trip. Dispersion and peak shape also shift the extrema. Resolving two echoes therefore does not guarantee accurate component locations.

The search uses known TX and RX neighborhoods. The sweep to 1 THz tests bandwidth sensitivity. The physical accuracy of the lumped package and constant-resistance RDL model at that frequency remains unverified.
