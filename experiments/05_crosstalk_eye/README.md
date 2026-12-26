# Module 05: Coupled-Line Crosstalk & Eye Degradation

## 1. Introduction

As chiplet-to-chiplet and HBM interconnects scale to denser wiring pitches and higher per-lane data rates (32 Gbps NRZ and beyond), signal integrity is no longer limited by single-line insertion loss alone. Electromagnetic coupling between adjacent traces introduces **Near-End Crosstalk (NEXT)**, **Far-End Crosstalk (FEXT)**, and **data-dependent modal timing skew**—often closing the receiver eye even when an isolated trace still has ample margin.

This module builds a progressive, physics-first investigation of coupled-line crosstalk in two parts:

- **Part I — Low-Resistance Organic Package Substrate (5 cm, Exp 0–5):** Establishes fundamental coupled-line physics (NEXT plateau vs. FEXT spike, frequency-domain $S$-parameters, Even/Odd modal skew, 32 Gbps Microstrip eye collapse, Stripline co-directional recovery, and counter-directional NEXT near-far limits).
- **Part II — High-Resistance RDL (5 mm, Exp 6–7):** Extends the 5 mm high-R RDL channel from Modules 01–04 ($`R' = 6\,\Omega/\mathrm{mm}`$) to coupled pairs, showing how series resistance breaks stripline FEXT cancellation and quantifying 32 Gbps eye-height and eye-width penalties up to a strong-coupling stress test ($k = 0.25$).

**4-Port Convention**

| Port | Index | Physical Location & Role |
| :--- | :---: | :--- |
| **Port 1** | `0` | Line 1 Left — TX1 (Aggressor Near-End) |
| **Port 2** | `1` | Line 1 Right — RX1 (Through Far-End; primary eye observation port) |
| **Port 3** | `2` | Line 2 Left — Victim Near-End (NEXT / TX2 in co-directional / RX2 in counter-directional) |
| **Port 4** | `3` | Line 2 Right — Victim Far-End (FEXT / TX2 in counter-directional) |

## 2. Implementation

All simulations are powered by the reusable 4-port coupled-line engine in [`src/crosstalk.py`](../../src/crosstalk.py):

1. **Even/Odd Modal Decomposition (`CoupledLineParams`):** Parameterizes a symmetric coupled pair by its per-unit-length $R_{\mathrm{dc}}$, $R_{\mathrm{skin}}$, $L'$, $C'$, $\tan\delta$, and inductive/capacitive coupling coefficients $(k_L, k_C)$. Each eigenmode $`m \in \{e, o\}`$ is modeled as an independent lossy transmission line with:

   ```math
   \begin{aligned}
   L'_e &= L'(1+k_L), \quad C'_e = C'(1-k_C), \\
   L'_o &= L'(1-k_L), \quad C'_o = C'(1+k_C).
   \end{aligned}
   ```

2. **4-Port $S$-Parameter Reconstruction (`coupled_line_s4p`):** Solves the 2-port ABCD matrix and scattering parameters $(S_{11m}, S_{21m})$ for each mode across 0–40 GHz, then reconstructs the full symmetric $4 \times 4$ scattering matrix:

   ```math
   \begin{aligned}
   S_{11} &= \frac{S_{11e}+S_{11o}}{2}, \quad S_{21} = \frac{S_{21e}+S_{21o}}{2}, \\
   S_{31} &= \frac{S_{11e}-S_{11o}}{2}, \quad S_{41} = \frac{S_{21e}-S_{21o}}{2},
   \end{aligned}
   ```

   with automated **reciprocity** ($`\|\mathbf{S} - \mathbf{S}^T\|_\infty`$) and **passivity** ($`\sigma_{\max}(\mathbf{S}) \le 1`$) verification.
3. **Multi-Port Time-Domain Solver (`simulate_4port_time_domain`):** Computes $\mathbf{b}(f) = \mathbf{S}(f)\mathbf{a}(f)$ via Hermitian-symmetric FFT/IFFT so arbitrary simultaneous excitations (Quiet, Even, Odd, Random Co-Directional, Random Counter-Directional) run with exact frequency-dependent dispersion and loss.
4. **Eye margin extraction.** In Part I, `measure_eye_metrics` selects the sampling phase separately for each case. With 32 samples per UI at 32 Gbps, each time step spans about 0.98 ps. At each time step, the algorithm groups samples by their position above or below the threshold. The eye width is the contiguous interval around the selected phase where the voltage gap exceeds 2% of the waveform swing. The reported jitter estimate is $`1\,\mathrm{UI}-\mathrm{EW}`$, so its resolution and value depend on the sampling grid and opening criterion. In Exp 7, the receiver keeps each channel's `Quiet` sampling phase and sets the threshold to half the DC output for a 1 V incident step, $`V_{\mathrm{th}}=0.5\,\mathrm{Re}[S_{21}(0)]\,\mathrm{V}`$. The penalty is the Quiet value minus the value with the neighbor active. A positive penalty means less opening.

### Reproducing All Figures & Metrics

From the repository root, run the following command to generate all 9 PNG figures and 3 CSV tables in `experiments/05_crosstalk_eye/results/`. From the module directory, run `python report_metrics.py` instead.

```bash
python experiments/05_crosstalk_eye/report_metrics.py
```

Alternatively, open [`05_crosstalk_eye.ipynb`](05_crosstalk_eye.ipynb) to explore each experiment interactively.

## 3. Results

### 3.1 Exp 0: Single-Step Crosstalk Verification (`0→1` and `1→0`, Quiet Victim)

![Exp 0 Single-Step Crosstalk](results/exp0_single_step_crosstalk.png)

| Channel (5 cm, Lossless, $t_r = 40\text{ ps}$) | Transition | Peak NEXT (Port 3) | Peak FEXT (Port 4) | Reciprocity / Passivity |
| :--- | :---: | :---: | :---: | :---: |
| Microstrip ($k_L = 0.14 > k_C = 0.06$) | `0 → 1` | `+50.2 mV` | `-278.1 mV` | Verified ($0.0$, $\sigma_{\max}=1.0$) |
| Microstrip ($k_L = 0.14 > k_C = 0.06$) | `1 → 0` | `-50.2 mV` | `+278.1 mV` | Verified ($0.0$, $\sigma_{\max}=1.0$) |
| Stripline ($k_L = k_C = 0.10$) | `0 → 1` | `+50.1 mV` | `2.75e-13 mV` ($\approx 0$) | Verified ($0.0$, $\sigma_{\max}=1.0$) |
| Stripline ($k_L = k_C = 0.10$) | `1 → 0` | `-50.1 mV` | `3.01e-13 mV` ($\approx 0$) | Verified ($0.0$, $\sigma_{\max}=1.0$) |

### 3.2 Exp 1: 0–40 GHz Frequency-Domain Crosstalk (5 cm Lossy Package Substrate)

![Exp 1 4-Port Frequency Response](results/exp1_s4p_freq_comparison.png)

| Frequency | Microstrip IL ($\lvert S_{21}\rvert$) | Microstrip NEXT ($\lvert S_{31}\rvert$) | Microstrip FEXT ($\lvert S_{41}\rvert$) | Stripline IL ($\lvert S_{21}\rvert$) | Stripline NEXT ($\lvert S_{31}\rvert$) | Stripline FEXT ($\lvert S_{41}\rvert$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `8 GHz` | `-2.98 dB` | `-25.57 dB` | `-6.23 dB` | `-1.31 dB` | `-35.61 dB` | `-42.51 dB` |
| `16 GHz` (32G Nyquist) | `-11.02 dB` | `-31.33 dB` | `-2.69 dB` | `-2.16 dB` | `-31.41 dB` | `-40.51 dB` |
| `32 GHz` (64G Nyquist) | `-6.12 dB` | `-26.37 dB` | `-7.07 dB` | `-3.67 dB` | `-27.65 dB` | `-39.15 dB` |

### 3.3 Exp 2: Co-Directional Two-Line Time-Domain Waveforms (Even vs. Odd Mode Skew)

![Exp 2 Co-Directional Even vs Odd Waveforms](results/exp2_codir_even_odd_waveforms.png)

| Channel (5 cm, Lossless, $t_r = 25\text{ ps}$) | Odd 50% Crossing | Quiet 50% Crossing | Even 50% Crossing | Even–Odd Skew ($\Delta T_d$) |
| :--- | :---: | :---: | :---: | :---: |
| Microstrip ($k_L = 0.14 > k_C = 0.06$) | `1684.0 ps` (`-12.0 ps`) | `1696.0 ps` | `1708.0 ps` (`+12.0 ps`) | **`24.0 ps`** |
| Stripline ($k_L = k_C = 0.10$) | `1714.0 ps` (`0.0 ps`) | `1714.0 ps` | `1714.0 ps` (`0.0 ps`) | **`0.0 ps`** |

### 3.4 Exp 3: 32 Gbps Microstrip Co-Directional 4-Mode Eye Degradation

In Part I, the notebook uses two independently generated pseudorandom bit streams (512 bits, NumPy seed 42).

![Exp 3 Microstrip 4-Mode Eye Diagrams](results/exp3_eye_microstrip_4mode.png)

| Microstrip Mode (5 cm Lossy, 32 Gbps NRZ) | Eye Height (mV) | Eye Width (UI) | Eye Width (ps) | Estimated jitter (ps) |
| :--- | :---: | :---: | :---: | :---: |
| `Quiet (No Aggressor)` | `477.7` | `0.625` | `19.53` | `11.72` |
| `Even Mode (Co-Dir Same)` | `796.1` | `0.969` | `30.27` | `0.98` |
| `Odd Mode (Co-Dir Anti)` | `783.5` | `0.969` | `30.27` | `0.98` |
| `Random data (Co-Dir)` | **`287.1`** | **`0.188`** | **`5.86`** | **`25.39`** |

### 3.5 Exp 4: 32 Gbps Stripline Co-Directional 4-Mode Eye Recovery (vs. Microstrip)

![Exp 4 Stripline 4-Mode Eye Diagrams](results/exp4_eye_stripline_4mode.png)

| Stripline Mode (5 cm Lossy, 32 Gbps NRZ) | Eye Height (mV) | Eye Width (UI) | Eye Width (ps) | Estimated jitter (ps) | Gain vs. Microstrip random data |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Quiet (No Aggressor)` | `783.8` | `0.969` | `30.27` | `0.98` | — |
| `Even Mode (Co-Dir Same)` | `794.7` | `0.969` | `30.27` | `0.98` | — |
| `Odd Mode (Co-Dir Anti)` | `773.0` | `0.969` | `30.27` | `0.98` | — |
| `Random data (Co-Dir)` | **`776.2`** | **`0.969`** | **`30.27`** | **`0.98`** | **EH +2.7×, EW +5.2×** |

### 3.6 Exp 5: 32 Gbps Co-Directional vs. Counter-Directional Crosstalk

![Exp 5 Co-Directional vs. Counter-Directional Crosstalk](results/exp5_codir_vs_counter_32g.png)

| Channel (5 cm Lossy, 32 Gbps NRZ) | Routing Direction | Eye Height (mV) | Eye Width (UI) | Eye Width (ps) | Estimated jitter (ps) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `Stripline` | `Co-Dir (FEXT)` | `776.2` | `0.969` | `30.27` | `0.98` |
| `Stripline` | `Counter-Dir (NEXT)` | **`696.9`** | `0.938` | `29.30` | `1.95` |
| `Microstrip` | `Co-Dir (FEXT)` | `287.1` | `0.188` | `5.86` | `25.39` |
| `Microstrip` | `Counter-Dir (NEXT)` | **`407.7`** | `0.500` | `15.62` | `15.62` |

*Steady-state peak `|NEXT|` coupled onto Stripline RX1: **`48.7 mV`**.*

### 3.7 Exp 6: Single-Step & 0–40 GHz Crosstalk in High-Resistance RDL (5 mm)

![Exp 6: Crosstalk in High-Resistance 5 mm RDL](results/exp6_rdl_crosstalk.png)

| RDL Model (5 mm, $`L'=0.3333\,\mathrm{nH/mm}`$, $`C'=0.1333\,\mathrm{pF/mm}`$, $\tan\delta=0.01$) | $k_L$ | $k_C$ | $S_{21}$ (16 GHz) | $S_{31}$ (16 GHz) | $S_{41}$ (16 GHz) | $V_{\mathrm{RX1}}$ DC | Peak NEXT | Peak FEXT |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Stripline RDL (R = 0)` | 0.10 | 0.10 | −0.15 dB | −34.45 dB | −80.62 dB | 1.0000 V | +48.24 mV | −0.16 mV (≈ 0) |
| `High-R Stripline RDL (6 Ω/mm)` | 0.10 | 0.10 | −2.75 dB | −30.95 dB | −33.54 dB | 0.7692 V | +38.20 mV | +11.46 mV |
| `High-R Microstrip RDL (6 Ω/mm)` | 0.14 | 0.06 | −2.84 dB | −29.53 dB | −20.34 dB | 0.7692 V | +34.86 mV | −17.96 mV (then ≈ +5.6 mV) |

### 3.8 Exp 7: 32 Gbps Eye Margin & Crosstalk Penalty in High-Resistance RDL (5 mm)

![Exp 7a: 32 Gbps RDL Eye Margin & Crosstalk Penalty](results/exp7_rdl_eye_penalty.png)

![Exp 7b: Strong-Coupling High-R Stripline RDL Eye Diagrams](results/exp7_rdl_strong_coupling_eyes.png)

| Channel (5 mm RDL, 32 Gbps NRZ, Fixed Quiet Clock) | Quiet EH / EW | Co-Dir EH ($\Delta\mathrm{EH}$) | Co-Dir EW ($\Delta\mathrm{EW}$) | Counter-Dir EH ($\Delta\mathrm{EH}$) | Counter-Dir EW ($\Delta\mathrm{EW}$) |
|---|---:|---:|---:|---:|---:|
| `Stripline RDL (R = 0, k = 0.10)` | 982.0 mV / 31.21 ps | 982.1 mV (−0.1 mV) | 31.21 ps (0.00 ps) | 882.7 mV (+99.3 mV) | 30.41 ps (+0.80 ps) |
| `High-R Stripline RDL (6 Ω/mm, k = 0.10)` | 727.8 mV / 31.13 ps | 701.9 mV (+25.9 mV) | 30.92 ps (+0.22 ps) | 646.4 mV (+81.4 mV) | 30.31 ps (+0.82 ps) |
| `High-R Microstrip RDL (6 Ω/mm, 0.14 / 0.06)` | 727.8 mV / 31.13 ps | 703.0 mV (+24.8 mV) | 28.50 ps (+2.63 ps) | 652.3 mV (+75.5 mV) | 30.29 ps (+0.84 ps) |
| `Strong-Coupling High-R SL (6 Ω/mm, k = 0.25)` | 706.9 mV / 31.03 ps | 643.6 mV (+63.4 mV) | 30.47 ps (+0.56 ps) | 501.1 mV (+205.8 mV) | 28.87 ps (+2.16 ps) |

*Strong-Coupling High-R SL* ($`k=0.25`$) *modal extremes:* **Even Mode** `EH = 754.0 mV` (`+47.0 mV` wider than Quiet), `EW = 31.11 ps`; **Odd Mode** `EH = 642.4 mV` (`−64.5 mV` vs. Quiet), `EW = 30.74 ps`.

## 4. Discussion

### 4.1 Exp 0: Single-Step Verification (`0→1` & `1→0`, Quiet Victim)

1. **Why is NEXT a $2T_d$ flat plateau starting at $t_0$, while FEXT is a sharp spike at $t_0 + T_d$?**
   When a `1 V` step launches at $t_0$, backward-coupled capacitive and inductive currents add constructively at Port 3 immediately, forming a flat $\pm 50\text{ mV}$ ($\approx \frac{k_L + k_C}{4}V_{\text{swing}}$) plateau. Because the final coupled wavelet generated as the aggressor reaches the far end ($t_0 + T_d$) takes another $T_d$ to travel back to Port 3, the NEXT plateau spans $2T_d \approx 0.60\text{ ns}$. In contrast, forward-coupled energy co-propagates with the aggressor edge and snowballs into a single sharp FEXT spike arriving at $t_0 + T_d \approx 0.40\text{ ns}$.

2. **Why does Stripline cancel FEXT to `0 mV` while leaving NEXT unchanged at `+50 mV`?**
   At the near end (NEXT), capacitive ($C_m'$) and inductive ($L_m'$) coupling always add with the same polarity, so changing from microstrip to stripline cannot cancel NEXT ($\pm 50.1\text{ mV}$). At the far end (FEXT), capacitive and inductive contributions oppose each other: in inhomogeneous microstrip ($k_L = 0.14 > k_C = 0.06$), inductive coupling dominates, creating a $-278.1\text{ mV}$ dip for `0 → 1` (and an exact mirror $+278.1\text{ mV}$ peak for `1 → 0`). In homogeneous stripline ($k_L = k_C = 0.10$), forward capacitive and inductive contributions cancel to numerical zero ($\sim 10^{-13}\text{ mV}$).

3. **Why does the Microstrip NEXT falling tail show a small two-step shoulder, whereas Stripline drops cleanly?**
   Even under single-line `(1, 0)` excitation, the coupled line propagates the signal as half even mode `(+0.5, +0.5)` plus half odd mode `(+0.5, -0.5)`. Both modes launch simultaneously at $x = 0$ (zero separation, so the rising edge is clean), but in microstrip the odd mode ($v_{po} > v_0$, electric field partially in air) completes its round trip $2T_{do}$ roughly $48\text{ ps}$ ahead of the slower even mode ($v_{pe} < v_0$, field concentrated in dielectric), carving a small two-step shoulder on the falling tail. In stripline ($v_{pe} = v_{po} = v_0/\sqrt{1-k^2}$), both modes return together and the falling edge is single and sharp.
### 4.2 Exp 1: 0–40 GHz Frequency-Domain Crosstalk (5 cm Lossy Package Substrate)

1. **Why does the plot focus on transmission, NEXT and FEXT?**
   The two nominal modal impedances lie on opposite sides of the nominal $`50\,\Omega`$ reference. Their reflections partially cancel in $S_{11}=(S_{11e}+S_{11o})/2$. Across the 0–40 GHz sweep, the largest values of $20\log_{10}|S_{11}|$ are −28.46 dB for microstrip and −34.82 dB for stripline. In both cases, less than 0.15% of incident power returns to Port 1. The three plotted responses show how the signal reaches the other ports.

2. **Why does Microstrip $|S_{21}|$ plunge into a deep null near `21 GHz` while FEXT $|S_{41}|$ peaks there?**
   In the 5 cm microstrip ($k_L = 0.14, k_C = 0.06$), the even mode ($T_{de} = 308.9\text{ ps}$) lags the odd mode ($T_{do} = 284.9\text{ ps}$) by $\Delta T_d = 24.0\text{ ps}$. At $f = \frac{1}{2\Delta T_d} \approx 20.83\text{ GHz}$, `24 ps` equals exactly half a sine-wave period ($180^\circ$ phase shift), so when the slow even mode arrives at a crest (`+1`), the fast odd mode has already swung to a trough (`-1`), i.e., $S_{21o} \approx -S_{21e}$. In $S_{21} = \frac{S_{21e} + S_{21o}}{2}$ they cancel destructively (creating the `<-25 dB` null), while in $S_{41} = \frac{S_{21e} - S_{21o}}{2}$ subtraction turns into constructive addition, transferring nearly all forward energy to the victim line. Because attenuation increases with frequency, the actual FEXT peak sits slightly below `20.83 GHz` (near `~19–20 GHz`, around `-2.5 dB`); above `21 GHz`, the phase gap continues toward $360^\circ$ and energy rotates back to Line 1.

3. **Why does NEXT $|S_{31}|$ oscillate like a comb capped near `-20 dB`, and why don't the nulls reach $-\infty\text{ dB}$?**
   At Port 3, the prompt coupled wave (`+50 mV` per `1 V`) interferes with the inverted round-trip wave returning `0.60 ns` ($2T_d$) later. When `0.60 ns` spans an integer number of sine periods, the two waves oppose each other into periodic nulls; when it spans a half-integer number of periods, they add up to the coupling ceiling (`100 mV` per `1 V` $\Rightarrow 20\log_{10}(k) = -20\text{ dB}$). The nulls never reach exact zero (`-∞ dB`) because the returning wave has traveled `10 cm` and been attenuated by conductor/dielectric loss, so it can no longer fully cancel the full-strength prompt wave (`+50 mV`)—and as loss grows with frequency, the comb teeth grow progressively shallower from `-45 dB` to `-30 dB`.

4. **Why is lossy Stripline FEXT around `-40 dB` instead of exact zero, and why is Microstrip FEXT ~38 dB higher at the `16 GHz` (32 Gbps Nyquist) benchmark?**
   In $S_{41} = \frac{S_{21e} - S_{21o}}{2}$, the two modes can be viewed as complex vectors:
   - **Lossy Stripline (`-40.5 dB` at `16 GHz`)**: Equal coupling ($k_L=k_C$) gives equal lossless modal velocities. With the small losses in this substrate, the vectors remain nearly aligned. However, because the odd mode has lower impedance ($`Z_{co} = 45.2\,\Omega < Z_{ce} = 55.3\,\Omega`$), it carries slightly higher current ($I = V/Z$) and suffers slightly more $I^2 R$ conductor loss. The residual $|S_{41}|$ is about 1% of the incident wave amplitude.
   - **Lossy Microstrip (`-2.69 dB` at `16 GHz`, peaking near `-2.5 dB` at `~20 GHz`)**: Velocity skew rotates the two vectors apart toward $180^\circ$, turning vector subtraction into addition without needing any magnitude change—explaining why Microstrip FEXT is nearly `38 dB` worse than Stripline at the 32 Gbps Nyquist frequency (`16 GHz`).
### 4.3 Exp 2: Co-Directional Two-Line Time-Domain Waveforms

1. **What timing violations do Even-mode delay and Odd-mode speedup trigger at RX1?**
   In the 5 cm microstrip, co-directional switching splits the RX1 transition by `24.0 ps`: the faster odd mode arrives `12.0 ps` early—threatening to overwrite the previous bit before the latch finishes sampling (**Hold-time violation**)—while the slower even mode arrives `12.0 ps` late—risking missing the receiver clock edge (**Setup-time violation**). In the homogeneous stripline ($k_L = k_C$), all three transitions overlap with `0.0 ps` skew.

2. **Why does the Quiet baseline edge show a `0.5 V` staircase kink and look slower than pure Even or Odd modes?**
   A single-line `(1, 0)` Quiet transition is not an eigenmode of the coupled microstrip; it propagates as 50% fast odd mode plus 50% slow even mode. At RX1, the odd-mode half arrives first and pulls the voltage halfway to `0.5 V`, followed `24.0 ps` later by the even-mode half completing the transition to `1.0 V` (or `0.0 V`), visibly kinking and stretching the edge. In contrast, pure Even or pure Odd excitations travel at a single modal velocity, so their edges remain crisp and steep despite being shifted in time.

3. **How will this `24.0 ps` Even–Odd skew impact a 32 Gbps random-data eye diagram?**
   At 32 Gbps, one unit interval is only `31.25 ps`. Under random traffic, transitions randomly switch between Odd (`-12 ps`), Quiet (kinked), and Even (`+12 ps`) patterns; superimposing hundreds of bits spreads the crossings across much of the UI because the `24.0 ps` modal skew already occupies about `0.77 UI`, severely collapsing the horizontal eye opening in Exp 3.
### 4.4 Exp 3: 32 Gbps Microstrip Co-Directional 4-Mode Eye Degradation

1. **Why is the Quiet baseline eye (`478 mV / 0.62 UI`) significantly worse than pure Even or Odd modes (`796 / 784 mV, 0.97 UI`)?**
   - **Pure `Even` or `Odd` mode**: Propagates at a single modal velocity—each bit arrives intact without edge splitting, kinks, or a second arrival at RX1 (`~790 mV`, `0.97 UI`).
   - **`Quiet` `(1, 0)` mode**: Splits into 50% fast odd mode + 50% slow even mode separated by `24.0 ps` (`~77%` of a `31.25 ps` UI at 32 Gbps):
     - **Eye Width shrinkage (`0.97 → 0.62 UI`)**: Every transition carries the `0.5 V` staircase kink, widening the crossing region.
     - **Eye Height drop (`796 → 478 mV`)**: On isolated single-bit pulses (`010` or `101`, lasting only `31.25 ps`), the two pulse components overlap for only about `31.25 − 24 = 7.25 ps` between their corresponding edge midpoints. With finite rise and fall times, the combined pulse has little time to settle, pulling the inner eye lobes down to `0.74 V` / `0.26 V` (consistent with the `-11.0 dB` insertion-loss dip at `16 GHz` in Exp 1). At lower data rates (e.g., 10 Gbps, `1 UI = 100 ps`), the slow even half still has ample time to catch up and reach full amplitude.

2. **Why can't we simply shift the sampling clock to fix the Even/Odd horizontal offset?**
   A clock adjustment can absorb a fixed delay. Here, the neighbor’s bit pattern changes the arrival time from one transition to the next. Moving the sample later gives the slow even mode more setup margin but reduces hold margin for the fast odd mode. Sampling earlier reverses that trade-off. An ideal differential pair drives the odd mode consistently and avoids this source of data-dependent skew.

3. **Why does random traffic reduce the eye width to `5.9 ps` (`25.4 ps` estimated jitter) while producing `> 1.2 V` / `< -0.2 V` spikes?**
   - **Horizontal closure (`EW = 5.9 ps`, `Estimated jitter = 25.4 ps`)**: Under random traffic, each transition randomly encounters three neighbor states:
     - Neighbor switches opposite (`Odd`) $\Rightarrow$ edge arrives **`12 ps` early**;
     - Neighbor stays still (`Quiet`) $\Rightarrow$ edge lands at center;
     - Neighbor switches same (`Even`) $\Rightarrow$ edge arrives **`12 ps` late**.

     The measured opening spans 6 of the 32 sample positions, or `5.86 ps`. The remaining `31.25 − 5.86 ≈ 25.4 ps` is the horizontal closure reported as estimated jitter.
   - **Vertical spikes & closure (`EH = 287 mV`)**: An illustrative estimate using Exp 0 (`±278 mV` microstrip FEXT spikes per neighbor transition):
     - When Line 1 holds steady at `1` (`0.95 V`) and Line 2 switches `1→0` (`+278 mV` FEXT) $\Rightarrow$ `0.95 + 0.28 = +1.23 V` (**overshoot above `1.2 V`**); when Line 2 switches `0→1` (`-278 mV` FEXT) $\Rightarrow$ `0.95 - 0.28 = 0.67 V` (**pushes upper eye lid down**).
     - When Line 1 holds steady at `0` (`0.05 V`) and Line 2 switches `0→1` (`-278 mV` FEXT) $\Rightarrow$ `0.05 - 0.28 = -0.23 V` (**undershoot below `-0.2 V`**); when Line 2 switches `1→0` (`+278 mV` FEXT) $\Rightarrow$ `0.05 + 0.28 = 0.33 V` (**pushes lower eye lid up**).
### 4.5 Exp 4: 32 Gbps Stripline Co-Directional 4-Mode Eye Recovery

1. **Why does switching to Stripline ($k_L = k_C$) keep the four co-directional eye openings close together?**
   - **Zero lossless modal skew ($\Delta T_d = 0$)**: When $k_L = k_C = k$, $L_e C_e = L_o C_o = LC(1-k^2)$, so even and odd modes have equal lossless delays ($T_{de} = T_{do}$). `Quiet` no longer has a `0.5 V` kink or split `010` pulses (`EH: 478 → 784 mV`), and `Even`, `Odd`, and `Random data` all stay centered on the `1.0 UI` clock (`EW = 0.97 UI`, `Estimated jitter = 1.0 ps`).
   - **Forward capacitive & inductive cancellation (behaves like an isolated line)**: For co-directional transmission, RX1 only sees FEXT. Because $k_L = k_C$, the forward current pushed in by mutual capacitance ($C_m'$) and pulled out by mutual inductance ($L_m'$) largely cancel, leaving a small residual (`-40.5 dB` at `16 GHz`). From RX1's perspective, all four co-directional modes behave almost identically to a single isolated trace with no crosstalk, boosting `Random data` Eye Height **2.7×** (`287 → 776 mV`) and Eye Width **5.2×** (`5.9 → 30.3 ps`).

2. **Why is Stripline `Odd Mode` Eye Height (`773.0 mV`) still `21.7 mV` lower than `Even Mode` (`794.7 mV`)?**
   Eye height is the voltage gap between the lowest high and the highest low at the sampling instant. Greater attenuation reduces that gap.
   - Because $I = V / Z_{cm}$ ($Z_{cm}$ in the denominator), the lower-impedance **odd mode** ($`Z_{co} = 45.2\,\Omega \Rightarrow I_o \approx 22.1\text{ mA}`$) carries more current than the higher-impedance **even mode** ($`Z_{ce} = 55.3\,\Omega \Rightarrow I_e \approx 18.1\text{ mA}`$).
   - For weak loss, conductor attenuation scales as $\alpha_m\approx R'/(2Z_{cm})$. The lower odd-mode impedance increases attenuation, which helps explain its smaller eye height. The same modal imbalance also contributes to residual FEXT through $S_{41}=(S_{21e}-S_{21o})/2$. The eye-height difference depends on the full waveform, so it cannot be converted directly into $S_{41}$ at one frequency.

3. **When does homogeneous Stripline fail to protect the eye diagram?**
   - **Counter-directional routing (Exp 5)**: When Line 2 transmits opposite to Line 1 (TX2 adjacent to RX1), RX1 is directly hit by **NEXT** ($\propto k_L + k_C$), which stripline cannot cancel.
   - **High-R RDL interconnects**: When trace resistance $R'$ becomes very large, modal attenuation differences widen and stripline FEXT cancellation degrades further (explored in the High-R RDL comparison later).
### 4.6 Exp 5: 32 Gbps Counter-Directional Crosstalk (When Stripline Fails)

1. **Why does Stripline Eye Height drop under counter-directional routing, why is Eye Width barely affected, and why is NEXT a wide flat plateau instead of sharp spikes?**
   - **NEXT vs. FEXT is defined relative to the aggressor, not the victim**: Whether a port sees NEXT or FEXT depends on whether it sits at the **aggressor's** transmitting end (near end) or receiving end (far end). When victim and aggressor transmit in opposite directions, the victim's **receiver (RX1)** sits right beside the aggressor's transmitter (TX2)—so **RX1 sees NEXT**, while the victim's transmitter (TX1) sees FEXT.
   - **Eye Height drops (NEXT cannot be canceled)**: In the backward direction, capacitive and inductive coupling add constructively ($\propto k_L + k_C$), so Stripline cannot cancel NEXT. This pushes the `0` rail up and pulls the `1` rail down, shrinking the vertical gap between the lowest `1` and highest `0` (`776 → 697 mV`).
   - **Eye Width barely changes**: Stripline has negligible modal skew ($\Delta T_d \approx 0$), so edges do not split in time. The tiny extra jitter mainly reflects vertical NEXT noise nudging sloped edges slightly earlier or later across the threshold.
   - **Wide flat plateau instead of sharp spikes**: Because RX1 is seeing **NEXT** (not FEXT), TX2's edge continuously sends backward crosstalk wavelets toward RX1 as it travels down the line—arriving like train cars for a full round trip ($2T_d$) and merging into wide flat-top plateaus.

2. **Why is Microstrip counter-directional actually more open than Microstrip co-directional here?**
   - **Co-directional microstrip takes a double hit**: Under random traffic, two destructive patterns alternate—when Line 1 holds steady and Line 2 switches, RX1 gets hit by giant FEXT spikes that snowball with trace length and edge rate (crushing **Eye Height**); when both lines switch together, Even/Odd speed mismatch creates severe early/late timing jitter (crushing **Eye Width**).
   - **Counter-directional trades both for bounded NEXT**: Flipping Line 2 removes those giant forward spikes and Even/Odd switching jitter from RX1, replacing them with smaller, bounded NEXT plateaus that do not snowball with length—leaving a visibly more open eye (`408` vs. `287 mV`).

3. **If Stripline and Microstrip have the same NEXT strength, why is Microstrip counter-directional still much worse than Stripline counter-directional?**
   - **Microstrip's own signal still splits into fast and slow halves**: Even without forward FEXT, Line 1's own signal ($S_{21}$) on microstrip still travels as half fast odd mode and half slow even mode. On fast pulses, the fast odd half has already started falling back before the slow even half finishes arriving—creating the `0.5 V` staircase kink and already cutting the baseline eye nearly in half before NEXT even shows up.
   - Stacking TX2's NEXT on top of that already-degraded baseline drags Microstrip counter-directional down to `408 mV`, whereas Stripline's baseline has no speed split and only pays the NEXT penalty (`697 mV`).

### 4.7 Exp 6: How Series Resistance Affects Crosstalk in a 5 mm RDL Pair

1. **Why do both high-R channels settle at the same Port 2 voltage?**
   Once the step settles, the mutual inductance and capacitance no longer induce voltage or current on the quiet line. Both channels have the same DC series resistance, $`R_{DC}=6\,\Omega/\mathrm{mm}\times5\,\mathrm{mm}=30\,\Omega`$. With a 1 V **incident wave** and equal port impedances, the final voltage is

   ```math
   V_2(\infty)=V_{\mathrm{inc}}\frac{2Z_0}{2Z_0+R_{DC}}
   =1\,\mathrm{V}\times\frac{100}{130}\approx0.769\,\mathrm{V}.
   ```

   The coupling balance changes the transition, while the shared DC path sets the final level.

2. **Why does microstrip have lower high-frequency transmission? Where does the power go?**
   Conductor and dielectric losses reduce transmission in both channels. In the microstrip model, because $k_L > k_C$ breaks the $`L'_e C'_e = L'_o C'_o`$ speed balance, the even and odd modes travel at different velocities and build up a larger relative phase shift as frequency rises. As those two modal waves drift further out of phase, they add less effectively at Port 2 ($S_{21} = \frac{T_e + T_o}{2}$) and cancel less effectively at Port 4 ($S_{41} = \frac{T_e - T_o}{2}$). At 40 GHz, $S_{21}$ is about −3.50 dB for microstrip and −3.00 dB for stripline.

   The four-port power balance separates dissipation from redistribution. With only Port 1 excited, each port carries a fraction $|S_{i1}|^2$ of the incident power.

   | Incident power at 16 GHz | Port 1 reflected | Port 2 through | Port 3 NEXT | Port 4 FEXT | Dissipated |
   |---|---:|---:|---:|---:|---:|
   | High-R stripline | 0.05% | 53.06% | 0.08% | 0.04% | 46.77% |
   | High-R microstrip | 0.03% | 52.00% | 0.11% | 0.92% | 46.93% |

   Microstrip delivers **1.06 percentage points less** power to Port 2. Port 4 accounts for about **0.88 percentage points** of that difference. Most of the extra reduction in through power therefore appears on the quiet line rather than turning into extra heat.

3. **Why do the Port 2 step responses nearly overlap despite the high-frequency difference?**
   The 40 ps edge gives little weight to the highest frequencies, where the two channels differ most. At 16 GHz the transmission gap is only 0.09 dB, compared with 0.50 dB at 40 GHz. Across the frequencies that contribute most to this edge, the two complex through responses are close. A Gaussian-edge simulation gives a maximum Port 2 difference of approximately **1 mV** during the transition. A faster edge would make the high-frequency difference easier to see.

4. **Why does resistance reduce NEXT, and why are the two high-R peaks similar?**
   Each section of the pair contributes a small backward wave. The incident edge loses amplitude on its way to that section, and the coupled wave loses more on its way back to Port 3. This particularly weakens contributions from distant sections, dropping the balanced NEXT peak from 48.24 to 38.20 mV.

   At the near end, inductive and capacitive contributions reinforce each other. The weak-coupling estimate depends on their sum, which is identical in both models, $0.10+0.10=0.14+0.06=0.20$. This explains why the peaks are close (38.20 vs. 34.86 mV in the full lossy responses).

5. **Why does high-R stripline produce FEXT even when $k_L=k_C$?**
   At Port 4, the even and odd contributions have opposite signs. They cancel only when the two transmitted waveforms match in amplitude and timing. For modal transmission coefficients $T_e$ and $T_o$,

   ```math
   \begin{aligned}
   S_{21}=\frac{T_e+T_o}{2}, \\
   S_{41}=\frac{T_e-T_o}{2}.
   \end{aligned}
   ```

   Balanced coupling gives $`L'_e C'_e=L'_o C'_o`$, so the lossless modal velocities match. To isolate the effect of series resistance, temporarily neglect dielectric conductance. For either mode $m$,

   ```math
   \gamma_m^2=-\omega^2 L'_m C'_m+j\omega R'C'_m.
   ```

   The first term remains balanced. The second differs because the odd mode has larger capacitance, $`C'_o>C'_e`$, even though both modes share the same $R'$. Their attenuation and phase therefore diverge. In this model, the odd mode attenuates more strongly: its lower impedance means that the same wave voltage drives more current through the same copper resistance. The resulting mismatch leaves a measurable voltage at Port 4.

6. **Why is the stripline pulse positive while microstrip goes negative, then positive?**
   For this **rising edge**, the quiet line receives a positive even-mode contribution and a negative odd-mode contribution. Their instantaneous sum sets the FEXT polarity.

   - **Stripline.** The even-mode edge crosses its midpoint 0.876 ps earlier. Its positive contribution also remains larger through most of the transition, producing a +11.46 mV peak.
   - **Microstrip.** The odd-mode edge crosses its midpoint 1.809 ps earlier, so the negative contribution initially dominates. As the even-mode response catches up, it briefly exceeds the magnitude of the odd-mode response, producing the smaller positive lobe.

   Two samples show the reversal (time is measured from the incident midpoint):

   | Microstrip sample | Even contribution | Odd contribution | Port 4 sum |
   |---|---:|---:|---:|
   | 30 ps | +148.18 mV | −166.13 mV | −17.95 mV |
   | 70 ps | +379.19 mV | −373.63 mV | +5.56 mV |

   Both contributions settle to equal and opposite values, so FEXT returns to zero. Reversing the input edge reverses the waveform polarity. The reported midpoint differences describe the 40 ps edge and include waveform distortion; they do not directly measure phase velocity.

### 4.8 Exp 7: 32 Gbps Eye Margin and Crosstalk Penalty in High-Resistance RDL

1. **Why does adding resistance shrink the extra counter-directional eye-height penalty ($\Delta\mathrm{EH}$) while still making the final eye much smaller?**
   Adding conductor resistance first shrinks the **absolute eye height across every mode**, because the victim's own through signal ($S_{21}$) loses voltage along the resistive RDL. Comparing the two cases side by side explains why their gap narrows: the `Quiet` baseline takes a pure loss from resistance with no upside, whereas `Random Counter-Directional` loses the same main-signal amplitude *but also* gets partial relief because the same resistance weakens the interfering NEXT wave ($S_{24}$) along the line (as shown in Experiment 6). Because the interferer is damped alongside the signal, the **relative gap** ($\Delta\mathrm{EH}$) between `Random Counter-Dir` and `Quiet` becomes smaller—even though the net absolute eye height still drops sharply. That is why both absolute eye height and the `Quiet`-referenced penalty must be read together.

2. **Why do High-R Stripline and High-R Microstrip lose almost the same co-directional eye height, yet Microstrip loses far more eye width?**
   Eye height and eye width sample the waveform at two different moments in a bit period. On High-R Microstrip, the modal velocity mismatch ($k_L > k_C$) produces a sharp negative FEXT spike concentrated right on the fast 32 Gbps switching edge, pushing the threshold crossing left or right and creating substantial timing jitter that severely narrows the horizontal eye width. By the time the receiver samples half a UI later at the center of the bit, that brief edge spike has already passed, leaving both High-R Stripline and High-R Microstrip on nearly the same positive resistive-loss tail. Because both channels share the same conductor resistance and the same average coupling strength, their vertical eye-height penalties at the sampling center turn out almost identical.

3. **In the strong-coupling ($k = 0.25$) high-R stripline, why does Even Mode open wider than Quiet while Odd Mode shrinks below it?**
   Even though $k_L = k_C$ keeps the lossless modal velocities matched ($`L'_e C'_e = L'_o C'_o`$), coupling pushes the modal characteristic impedances in opposite directions:

   ```math
   Z_{ce} = \sqrt{\frac{L'(1+k)}{C'(1-k)}} > Z_0 > Z_{co} = \sqrt{\frac{L'(1-k)}{C'(1+k)}}.
   ```

   For the same wave voltage $V$, the current carried by each mode is inversely proportional to its impedance ($I \approx V / Z_{cm}$), so the **even mode carries less current** and the **odd mode carries more current** ($I_e < I_o$). Because both modes travel through the same high conductor resistance $R'$, the resistive voltage drop per unit length ($\Delta V / \Delta x \approx I R'$) is smallest in **Even Mode** and largest in **Odd Mode**. The single-line `Quiet` case is an equal superposition of both modes ($\frac{1}{2}\text{Even} + \frac{1}{2}\text{Odd}$), so its loss sits right in the middle—giving `Even > Quiet > Odd` in received eye height.

4. **Under realistic random traffic at $k = 0.25$, why is Random Co-Directional pinned to Odd Mode, whereas Random Counter-Directional is over three times worse and splits the rails into distinct bands?**
   With **random co-directional** traffic, forward capacitive and inductive coupling largely cancel. Opposite transitions still excite the more strongly attenuated odd mode. These bit combinations set the inner eye boundary, bringing the random eye height (643.6 mV) close to the odd-mode value (642.4 mV).

   With **random counter-directional** traffic, TX2 sits next to RX1. Capacitive and inductive contributions reinforce each other at this near end. Depending on the neighboring pattern, the resulting NEXT can raise a low level, lower a high level or leave it nearly unchanged. The three visible bands reflect these different interference levels. In this simulation the eye-height penalty rises from 63.4 mV to 205.8 mV. For this geometry, grouping lanes by direction or shielding opposite-direction neighbors is worth investigating.
