# Module 04 — Eye diagrams and margin analysis

## 1. Introduction

An eye diagram overlays received bit patterns to show how much room the receiver has to make a correct decision. We measure the voltage margin at a chosen sampling time and the timing margin at a chosen threshold, then examine how data rate, channel loss, package transitions and rise time affect both.

## 2. Implementation

The [notebook](04_eye_diagram.ipynb) maps a repeating 511-bit PRBS9 sequence to a 0–1 V non-return-to-zero (NRZ) waveform with Gaussian edges. Each bit lasts one unit interval, $T_{\mathrm{UI}}=1/R_b$. With a 50 Ω source, load and reference impedance, the incident swing is 0.5 V. We use the complex transmission coefficient of the complete channel at every FFT bin.

$$
V_{\mathrm{inc}}(f)=V_s(f)/2,\qquad
v_{\mathrm{RX}}(t)=\mathrm{IFFT}\left\lbrace S_{21}(f)V_{\mathrm{inc}}(f)\right\rbrace.
$$

**Constructing the eye.** We remove one common delay per waveform using the median threshold-crossing offset, then overlay 2 UI windows spaced 1 UI apart. Individual edges retain their pattern-dependent timing.

**Reading the eye.** We sample at $t_s=0.5$ UI and set $V_{\mathrm{th}}$ to half the channel’s DC high level. Eye height (EH) spans the lowest 1 and highest 0 at the sample. Eye width (EW) runs from the latest left crossing to the earliest right crossing of either edge at the threshold.

| Measurement | Full opening | Smaller one-sided margin |
| --- | --- | --- |
| Voltage at the sample | $EH=V_{1,\min}-V_{0,\max}$ | $\min(V_{1,\min}-V_{\mathrm{th}},V_{\mathrm{th}}-V_{0,\max})$ |
| Time at the threshold | $EW=t_R-t_L$ | $\min(t_s-t_L,t_R-t_s)$ |

A one-sided margin equals half the opening only along an axis where the decision point is centered.

**Channel models.** The ideal 5 mm redistribution layer (RDL) adds 33.33 ps of delay. The lossy RDL uses 6 Ω/mm, 0.3333 nH/mm, 0.1333 pF/mm and a loss tangent of 0.01. We cascade the Module 02 TX and RX π sections with the lossy RDL. Each section contains two 10 fF pads and one 50 pH (A) or 100 pH (B) bump.

| Experiment | Fixed conditions | Comparison |
| --- | --- | --- |
| 0 · DC validation | 1 V source, 50 Ω terminations | Compare voltage division with zero-frequency transmission |
| 1 · Eye construction | Ideal RDL, 25 ps rise time | Trace the waveform from source to receiver, then compare 10, 20, 32, 40 and 64 Gbps |
| 2 · Channel comparison | 32 Gbps, 25 ps | Compare received waveforms, delay and aligned eyes for all four channels |
| 3 · Data rate | Four channels, 25 ps | Sweep 10, 20, 32, 40, 56, 64 and 70 Gbps |
| 4 · Rise time | A and B, same seven rates | Vary the 10–90% rise time from 25 to 1 ps in 1 ps steps and refine the crossings at 64 Gbps |

**Reproduce the results.** Run the notebook, then run `%run -i report_metrics.py` in the module directory to regenerate the figures and CSV tables in [results](results/).

## 3. Results

### 3.1 Experiment 0 · DC validation

At DC each pad acts as an open circuit and each bump as a short. The 5 mm lossy line contributes 30 Ω of series resistance.

| Channel | $S_{21}(0)$ | $V_{\mathrm{RX}}$ by voltage division | $V_{\mathrm{RX}}$ by $S_{21}(0)V_{\mathrm{inc}}$ |
| --- | ---: | ---: | ---: |
| Ideal RDL | 1.0000 | 0.5000 V | 0.5000 V |
| Lossy RDL, A and B | 0.7692 | 0.3846 V | 0.3846 V |

### 3.2 Experiment 1 · From an NRZ waveform to an eye diagram

![PRBS9 source, incident and delayed receiver waveforms beside the aligned 10 Gbps eye](results/fig01a_read_eye.png)

**Figure 1.** At the centered decision point, the one-sided margins are 250 mV and 50 ps.

![Ideal receiver eyes at 10, 40 and 64 Gbps with eye-height markers](results/fig01_ideal_eyes.png)

**Figure 2.** The orange segment spans the worst-case voltage separation at the sample.

| Rate (Gbps) | UI (ps) | EH (mV) | EW (ps) | EW (UI) |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 100 | 500.0 | 100.00 | 1.000 |
| 20 | 50 | 489.7 | 50.00 | 1.000 |
| 32 | 31.25 | 390.9 | 31.22 | 0.999 |
| 40 | 25 | 300.0 | 24.74 | 0.990 |
| 64 | 15.625 | 76.9 | 11.63 | 0.744 |

### 3.3 Experiment 2 · Channel comparison at 32 Gbps

![Common input, four received waveforms and a magnified rising edge before alignment](results/fig02a_waveforms.png)

**Figure 3.** The shaded interval isolates the same rising edge before delay alignment.

![Four aligned receiver eyes at 32 Gbps on the same voltage scale](results/fig02b_aligned_eyes.png)

**Figure 4.** The black dots mark each channel’s decision point after alignment.

| Channel | Delay (ps) | EH (mV) | EW (ps) | Voltage margin (mV) | Timing margin (ps) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ideal RDL | 33.333 | 390.858 | 31.2180 | 195.43 | 15.609 |
| Lossy RDL | 33.539 | 281.578 | 30.8625 | 140.74 | 15.431 |
| Package A | 35.540 | 281.577 | 30.8625 | 140.74 | 15.431 |
| Package B | 36.539 | 283.382 | 30.9058 | 141.64 | 15.453 |

### 3.4 Experiment 3 · Data rate sweep at 25 ps rise time

![Receiver eyes for seven rates and four channels](results/fig02_eye_grid.png)

**Figure 5.** Each row holds data rate fixed. Each column holds the channel fixed.

![Eye height and width versus data rate and changes from the lossy RDL](results/fig03_eye_metrics.png)

**Figure 6.** The lower panels subtract the bare lossy RDL from each package. The table compares B directly with A using the [same sweep](results/rate_sweep.csv).

| Rate (Gbps) | EH, B − A (mV) | EW, B − A (ps) |
| ---: | ---: | ---: |
| 10 | +2.280 | +0.0012 |
| 20 | +2.513 | +0.0758 |
| 32 | +1.805 | +0.0432 |
| 40 | +0.583 | +0.0883 |
| 56 | −0.065 | +0.0494 |
| 64 | +0.175 | −0.0199 |
| 70 | −0.307 | −0.0655 |

### 3.5 Experiment 4 · Rise time at fixed and varying data rates

Figures 7–9 use **Package B minus Package A**. The main sweep uses 200 samples/UI, compared with 100 in Experiment 3.

![Differences in isolated pulse, surrounding-bit contribution and eye height at 64 Gbps](results/fig04_rise_time.png)

**Figure 7.** The [isolated pulse](results/rise_time_check.csv) is sampled at the PRBS9 decision phase. The surrounding-bit contribution equals EH minus this isolated sample.

![Eye height and eye width differences at 64 Gbps from 25 ps to 1 ps](results/fig05_edge_sweep.png)

**Figure 8.** At 64 Gbps, the [refined sweep](results/exp4_refined.csv) brackets the eye-height crossovers at 22.2–22.3, 8.6–8.7 and 4.4–4.5 ps using 400 samples/UI.

| Rise time (ps) | EH A (mV) | EH B (mV) | EH, B − A (mV) | EW, B − A (ps) |
| ---: | ---: | ---: | ---: | ---: |
| 25 | 44.524 | 44.698 | +0.174 | −0.0199 |
| 15 | 218.658 | 217.853 | −0.805 | −0.0372 |
| 10 | 317.471 | 316.865 | −0.606 | −0.0344 |
| 8 | 342.128 | 342.524 | +0.396 | −0.0234 |
| 6 | 351.760 | 352.897 | +1.138 | −0.0135 |
| 4 | 353.319 | 352.558 | −0.761 | −0.0151 |
| 1 | 350.024 | 346.590 | −3.434 | −0.0282 |

![Two maps of B minus A at seven rates and 25 rise times](results/fig06_edge_map.png)

**Figure 9.** Across [175 operating points](results/exp4_grid.csv), teal favors B and orange favors A. The panels use separate scales for voltage and time.

## 4. Discussion

### 4.1 Experiment 1 — Data Rate and Eye Closure

**Why does the eye become smaller as the data rate increases?**

Increasing the data rate shortens the time available for each bit, while the rise and fall times remain unchanged.

Consider an isolated 1 in `010`. At a higher data rate, the signal may start falling before it reaches its full voltage. Similarly, an isolated 0 in `101` may not have enough time to reach zero.

As a result, the high and low voltage levels move closer together. Neighboring bits also begin to affect each other, introducing intersymbol interference (ISI).

**Why does eye height decrease faster than normalized eye width?**

A signal can cross the decision threshold on time even if it never reaches its full voltage.

Therefore, the eye can lose a significant amount of height while its width remains close to one UI. As the data rate increases further, ISI also shifts the threshold crossings and reduces the eye width.

### 4.2 Experiment 2 — Channel Loss and Package Transitions

**Why do the lossy channels have smaller eye heights but similar eye widths?**

The RDL resistance reduces the received voltage through voltage division. Additional high-frequency loss also makes it harder for the signal to reach its full voltage.

However, each channel uses a decision threshold equal to half its own DC swing. If both the signal amplitude and threshold decrease proportionally, the signal still crosses the threshold at the same time. This explains why attenuation alone has little effect on eye width.

**Why does Package A behave almost like the bare lossy RDL?**

Package A satisfies the first-order compensation condition from Module 02.

$$
L_b=Z_0^2(C_d+C_i)=50\,\mathrm{pH}
$$

The positive reflection from the bump inductance and the negative reflection from the pad capacitances approximately cancel each other.

Each transition therefore behaves like a short additional section of 50 Ω transmission line. It mainly delays the signal while introducing very little additional distortion.

**Why do Package A and Package B look so similar?**

1. Both packages share the same lossy RDL, which accounts for most of the signal attenuation.
2. The additional 50 pH in Package B introduces extra reflections, but its effect on the transmitted amplitude is relatively small under these conditions.
3. Package B introduces a slightly longer delay. This difference is removed when the eye diagrams are aligned.

### 4.3 Experiment 3 — Data Rate Sensitivity

**Why does Package A remain close to the bare RDL across the entire data rate sweep?**

At low frequencies, both the inductive and capacitive reflections increase approximately in proportion to frequency. Since Package A balances these two contributions, their first-order cancellation remains effective over a range of frequencies.

The fixed rise time limits the high-frequency content of the signal, allowing this approximation to remain effective across the tested data rates.

**Why can Package B produce a larger eye height despite introducing more reflections?**

At lower frequencies, the loaded lossy RDL can exhibit capacitive behavior. The additional inductance in Package B may partially compensate for this behavior and improve the received waveform.

Reflected waves can also combine with the directly transmitted signal. Depending on their arrival time and polarity, they may either improve or reduce the received voltage separation.

**Why does the ranking between Package A and Package B change with data rate?**

The physical delay of a reflected wave remains approximately constant, but the duration of each bit changes with data rate.

An echo that affects the next bit at a lower data rate may affect a bit several positions later at a higher data rate.

For example, a positive reflected voltage helps the receiver detect a 1 but makes it harder to detect a 0. A negative reflected voltage has the opposite effect.

The resulting ISI depends on the surrounding bit pattern and the arrival time of the reflections. This explains why the eye-height ranking can reverse more than once.

**Why can one package have a larger eye height but a smaller eye width?**

Eye height measures the voltage separation at the sampling instant. Eye width measures the time available for correct detection.

A signal may cross the threshold later but still reach a higher voltage by the sampling instant. Therefore, improving one metric does not necessarily improve the other.

**Would the same conclusions hold for a different rise time?**

Changing the rise time changes the frequency content of the input signal. Since the two packages respond differently to different frequencies, their relative performance may also change. Experiment 4 investigates this effect.

### 4.4 Experiment 4 — Rise Time Sensitivity

**Why does a shorter rise time generally improve eye opening?**

Faster transitions allow the signal to reach its intended voltage sooner, reducing the overlap between neighboring bits and leaving more time for sampling.

However, very fast edges can also introduce stronger ringing and reflections, which may reduce the eye opening again.

**Why can changing rise time alone reverse the package ranking?**

Recall the relationship between the incident and received signals.

$$
V_{\mathrm{RX}}(f)=S_{21}(f)V_{\mathrm{inc}}(f)
$$

When the rise time changes, the channel response $S_{21}(f)$ remains unchanged, but the incident signal spectrum $V_{\mathrm{inc}}(f)$ changes.

1. A shorter rise time introduces more high-frequency content into the incident signal.
2. Package A and Package B have different transmission magnitudes and phases across frequency.
3. Changing the frequency content therefore changes how the transmitted and reflected waves combine at the receiver.

Even with the same data rate and physical channel, the resulting waveform and ISI can change. Both packages may improve as the rise time decreases, but one may improve faster than the other.

**What can we learn from the two-dimensional heatmaps?**

- **Eye height:** Package B generally performs better at lower data rates. At higher data rates, the preferred package becomes more sensitive to rise time.
- **Eye width:** Package A provides a more consistent timing advantage at the highest tested data rates.
- **Overall:** A smaller bump inductance does not always produce a better eye diagram. The appropriate package depends on the data rate, rise time and whether voltage or timing margin is more important.

These conclusions apply to the simulated channels and input conditions. The model excludes random noise and jitter, and its accuracy at extremely short rise times requires further validation.
