# Module 01: Distributed RLGC Modeling & High-R RDL Channel Analysis

**PyPackageSI Technical Report — Advanced Package Interconnect Fundamentals**

## 1. Introduction

* **Project Goal**: Build an open-source Python Signal & Power Integrity (SI/PI) modeling framework (`scikit-rf`, `NumPy`, `Matplotlib`) tailored to advanced packaging interconnects (2.5D/3D, RDL, Silicon Interposer, Chiplet), laying the groundwork for integrating HFSS/SIwave full-wave EM simulations and VNA measurements.
* **Module Objective**: Establish first-principles transmission-line intuition by fixing the lossless impedance baseline ($Z_0 = \sqrt{L'/C'} = 50\ \Omega$) and trace length ($l = 5\ \text{mm}$), then comparing an ideal lossless line (**Model A**), a low-loss organic package trace (**Model B**), and a high-resistance micron-scale RDL (**Model C**) across $50\ \text{MHz} - 40\ \text{GHz}$ in terms of characteristic impedance $\vert{}Z_c(f)\vert{}$, attenuation constant $\alpha(f)$, and $50\ \Omega$-referenced $S_{21}/S_{11}$.

## 2. Implementation

The codebase separates the reusable physics engine from the experiment notebook:

* **Core Physics Engine (`src/channel.py`)**
  * `RLGCParams`: Dataclass encapsulating per-unit-length resistance $R'\ (\Omega/\text{mm})$, inductance $L'\ (\text{nH/mm})$, capacitance $C'\ (\text{pF/mm})$, dielectric loss tangent $\tan\delta$, and DC substrate leakage conductance $G'_{\text{dc}}$.
  * `compute_rlgc_properties`: Converts inputs to SI units, computes frequency-dependent shunt conductance $G'(\omega) = \omega C'\tan\delta + G'_{\text{dc}}$, and evaluates characteristic impedance, propagation constant, and the RC-to-LC crossover frequency:

    ```math
    Z_c(\omega) = \sqrt{\frac{R' + j\omega L'}{G' + j\omega C'}}, \qquad \gamma(\omega) = \sqrt{(R' + j\omega L')(G' + j\omega C')} = \alpha(\omega) + j\beta(\omega), \qquad f_{\text{cross}} = \frac{R'}{2\pi L'}
    ```

  * `build_rlgc_network`: Instantiates a 2-port network via `scikit-rf`'s `DefinedGammaZ0(z0_port=50.0, z0=zc, gamma=gamma)`. Locking the port reference impedance to $50\ \Omega$ (emulating standard VNA ports) while keeping the line's native $Z_c(\omega)$ accurately captures port mismatch reflections ($S_{11}$) for non-50 $\Omega$ interconnects.
* **Experiment Workflow (`01_rlgc_rdl_channel.ipynb`)**
  * **Controlled Sweep**: Fix $L' = 0.3333\ \text{nH/mm}$, $C' = 0.1333\ \text{pF/mm}$ ($Z_0 = 50\ \Omega$, $v_p = 150\ \text{mm/ns}$), and $l = 5\ \text{mm}$; vary only $R'$ and $\tan\delta$ across Models A, B, and C.
  * **Extraction & Unit Conversion**: Extract $\vert{}Z_c(f)\vert{}$, attenuation $\alpha$ ($\alpha_{\text{dB/mm}} = \alpha_{\text{Np/m}} \times 8.686 / 1000$), and $S_{21}/S_{11}$.
  * **Unified Visualization**: Plot all three models with consistent color encoding (blue = Model A, orange = Model B, green = Model C; solid = $S_{21}$, dashed = $S_{11}$) and export the 3-panel figure.

## 3. Results

<img src="./results/rlgc_rdl_comparison.png" alt="RLGC and S-Parameter Comparison" width="100%">

*Figure 1–3: Comparison of characteristic impedance $\vert{}Z_c(f)\vert{}$, attenuation constant $\alpha(f)$, and $50\ \Omega$-referenced $S_{21}/S_{11}$ for a $5\ \text{mm}$ trace across Model A (blue), Model B (orange), and Model C (green).*

| Model | Key Parameters ($R',\ \tan\delta$) | $f_{\text{cross}}$ | $0\ \text{GHz}\ S_{21} / S_{11}$ | $10\ \text{GHz}\ S_{21}$ | Key Electrical Behavior |
| ----- | ----- | ----- | ----- | ----- | ----- |
| **Model A (Ideal 50Ω TL)** | $0\ \Omega/\text{mm},\ 0$ | $0.00\ \text{GHz}$ | $0.00\ \text{dB}\ /\ -\infty\ \text{dB}$ | $0.00\ \text{dB}$ | Flat $\vert{}Z_c\vert{} = 50\ \Omega$; zero loss, zero reflection |
| **Model B (Low-loss Package)** | $0.2\ \Omega/\text{mm},\ 0.005$ | $0.10\ \text{GHz}$ | $-0.09\ \text{dB}\ /\ -40\ \text{dB}$ | $-0.13\ \text{dB}$ | Enters LC regime above $0.1\ \text{GHz}$; gentle linear $\alpha$ rise |
| **Model C (High-R RDL, 2×1μm)** | $6.0\ \Omega/\text{mm},\ 0.01$ | $2.87\ \text{GHz}$ | $-2.28\ \text{dB}\ /\ -12.74\ \text{dB}$ | $-2.62\ \text{dB}$ | Strong low-frequency RC mismatch; $0.52\ \text{dB/mm}$ plateau; $15/30\ \text{GHz}$ $S_{11}$ notches |

## 4. Discussion

### 4.1 Figure 1: Why Does $\vert{}Z_c(f)\vert{}$ Spike at Low Frequency and Decay Rapidly?

* **Physical Meaning**: $Z_c(\omega)$ is the input impedance looking into an infinitely long uniform ladder network (the differential length $\Delta z$ cancels out, leaving pure $\Omega$ independent of trace length).
* **Origin of High Resistance**: By $R' = \frac{\rho}{A} = \frac{\rho}{w \cdot t}$, a micron-scale RDL ($2 \times 1\ \mu\text{m}$) has a cross-sectional area orders of magnitude smaller than an organic substrate trace, making Model C's $R'$ $30\times$ higher than Model B's.
* **Regime Boundary ($f_{\text{cross}}$)**: The crossover frequency $f_{\text{cross}} = \frac{R'}{2\pi L'}$ marks where $R' = \omega L'$ (mathematically identical to a $3\ \text{dB}$ Bode corner):
  * **Low-Frequency RC Regime** ($f \ll f_{\text{cross}},\ R' \gg \omega L'$): $\vert{}Z_c(\omega)\vert{} \approx \sqrt{\frac{R'}{\omega C'}} \propto \frac{1}{\sqrt{f}}$, rising steeply toward $\infty$ as $f \to 0$.
  * **High-Frequency LC Regime** ($f \gg f_{\text{cross}},\ \omega L' \gg R'$): $Z_c \approx Z_0 = \sqrt{\frac{L'}{C'}} = 50\ \Omega$ (broadband port-matching baseline).
* **Model B vs. Model C**: Model B crosses over at just $0.10\ \text{GHz}$ and settles immediately to $50\ \Omega$, whereas Model C's $f_{\text{cross}} = 2.87\ \text{GHz}$ causes severe deviation from $50\ \Omega$ across $0 - 5\ \text{GHz}$.

### 4.2 Figure 2: Why Does $\alpha(f)$ Show a Steep-Then-Flat Two-Stage Profile?

* Model A has no dissipative elements ($\alpha = 0$), and Model B operates almost entirely in the high-frequency LC regime with a gentle linear slope.
* For Model C, two asymptotic approximations of $\gamma = \sqrt{(R' + j\omega L')(G' + j\omega C')}$ (with $G' = \omega C'\tan\delta \ll \omega C'$) explain the curve quantitatively:
  * **Low-Frequency RC Regime** ($f \ll 2.87\ \text{GHz}$, neglecting $j\omega L'$ and $G'$):

    ```math
    \gamma \approx \sqrt{R' \cdot j\omega C'} = \frac{1 + j}{\sqrt{2}}\sqrt{\omega R' C'} \implies \alpha(\omega) \approx \sqrt{\frac{\omega R' C'}{2}} \propto \sqrt{f}
    ```

    The infinite initial slope of $\sqrt{f}$ produces the rapid climb across $0 - 5\ \text{GHz}$.
  * **High-Frequency LC Regime** ($f \gg 2.87\ \text{GHz}$, first-order Taylor expansion):

    ```math
    \alpha(\omega) \approx \frac{R'}{2 Z_0} + \frac{G' Z_0}{2} = \frac{R'}{2 Z_0} + \frac{1}{2}\omega\sqrt{L'C'}\tan\delta
    ```

* **Quantitative Agreement**: Model C's conductor-loss plateau $\frac{R'}{2 Z_0} = \frac{6000}{2 \times 50} = 60\ \text{Np/m} \approx 0.52\ \text{dB/mm}$ matches the $10\ \text{GHz}$ level in Figure 2; the gradual upward slope over $10 - 40\ \text{GHz}$ is driven by linear dielectric loss ($G' \propto \omega$).

### 4.3 Figure 3: Three Core $S_{21}$ / $S_{11}$ Phenomena

* **General Closed-Form Equations**: For a uniform line of length $l$, characteristic impedance $Z_c(\omega)$, and propagation constant $\gamma(\omega)$ terminated in $Z_0 = 50\ \Omega$ ports (Port 2 matched, $V_2^+ = 0$), let the single-interface reflection coefficient be $\Gamma_0 = \frac{Z_c - Z_0}{Z_c + Z_0}$. The input impedance and voltage-wave $S$-parameters hold across all frequencies regardless of matching:

  ```math
  Z_{\text{in}}(\omega) = Z_c \frac{Z_0 + Z_c \tanh(\gamma l)}{Z_c + Z_0 \tanh(\gamma l)}
  ```

  ```math
  S_{11}(\omega) = \left.\frac{V_1^-}{V_1^+}\right\vert_{V_2^+=0} = \frac{\Gamma_0\left(1 - e^{-2\gamma l}\right)}{1 - \Gamma_0^2 e^{-2\gamma l}}, \qquad S_{21}(\omega) = \left.\frac{V_2^-}{V_1^+}\right\vert_{V_2^+=0} = \frac{\left(1 - \Gamma_0^2\right)e^{-\gamma l}}{1 - \Gamma_0^2 e^{-2\gamma l}}
  ```

  When the load equals $Z_c(\omega)$ (e.g., at high frequency where $Z_c \to Z_0$ and $\Gamma_0 \to 0$), these simplify cleanly to $Z_{\text{in}} \to Z_c$, $S_{11} \to 0$, and $S_{21} \to e^{-\gamma l}$.

* **Phenomenon 1: Non-Zero DC Insertion & Return Loss ($0\ \text{GHz}$)**
  * Distinguish infinite-line $Z_c$ ($\to \infty$ at DC) from the finite $5\ \text{mm}$ input impedance $Z_{\text{in}}$. At $0\ \text{Hz}$ ($l \ll \lambda$, $\tanh(\gamma l) \approx \gamma l$), shunt capacitance is open and series inductance is shorted, reducing the $5\ \text{mm}$ copper trace to a lumped series resistor $R_{\text{line}} = R' \cdot l = 6.0 \times 5 = 30\ \Omega$.
  * In series with the $50\ \Omega$ termination, $Z_{\text{in}}(0) = 30 + 50 = 80\ \Omega$. Using $S_{11} = \frac{Z_{\text{in}} - Z_0}{Z_{\text{in}} + Z_0}$ and $`|S|_{\text{dB}} = 20\log_{10}|S|`$ (or expanding the general equations as $f \to 0$):

    ```math
    S_{11}(0) = \frac{80 - 50}{80 + 50} = \frac{30}{130} \approx -12.74\ \text{dB}, \qquad S_{21}(0) = \frac{2 Z_0}{2 Z_0 + R_{\text{line}}} = \frac{100}{130} \approx -2.28\ \text{dB}
    ```

  * Above $10\ \text{GHz}$, the matched $50\ \Omega$ load behaves as an infinite continuation of a $50\ \Omega$ line ($Z_c \approx Z_0$), so $Z_{\text{in}} \to 50\ \Omega$ (not lumped $50 + 50 = 100\ \Omega$).

* **Phenomenon 2: Why $S_{21}$ Drops Gently Across $0 - 10\ \text{GHz}$ Despite Surging $\alpha$**
  * Because $S$-parameters are **voltage-wave** ratios while power scales with voltage squared ($P = \frac{\vert{}V\vert{}^2}{2 Z_0} \propto \vert{}V\vert{}^2$), energy conservation takes the squared form $\vert{}S_{11}\vert{}^2 + \vert{}S_{21}\vert{}^2 + P_{\text{loss}} = 1$ (which also explains why dB uses $20\log_{10}\vert{}S\vert{} = 10\log_{10}\vert{}S\vert{}^2$):
    * **At $0\ \text{Hz}$**: Reflected power $\vert{}S_{11}\vert{}^2 = 5.3\%$, DC ohmic heat $P_{\text{loss}} = 35.5\%$, transmitted power $\vert{}S_{21}\vert{}^2 = 59.2\%$ ($-2.28\ \text{dB}$).
    * **At $10\ \text{GHz}$**: Impedance convergence drops reflection to $< 0.3\%$, while traveling-wave dissipation (conductor + dielectric) rises to $45.0\%$, yielding $54.7\%$ transmission ($-2.62\ \text{dB}$, matching $-\alpha l \approx -2.60\ \text{dB}$).
  * The $\sim 5\%$ reduction in reflection partially offsets the $\sim 9.5\%$ increase in thermal loss, leaving a smooth $0.34\ \text{dB}$ drop in $S_{21}$.

* **Phenomenon 3: Deep $S_{11}$ Notches at $15\ \text{GHz}$ and $30\ \text{GHz}$ Without $S_{21}$ Dips**
  * The entrance reflection ($50\ \Omega \to$ high-Z RDL, $0^\circ$ phase shift) and exit reflection (high-Z RDL $\to 50\ \Omega$, $180^\circ$ phase inversion) are two distinct reflected waves represented by the $1 - e^{-2\gamma l}$ factor in $S_{11}(\omega)$.
  * With phase velocity $v_p = \frac{\omega}{\beta} \approx \frac{1}{\sqrt{L'C'}} \approx 150\ \text{mm/ns}$, half-wavelength resonance occurs at:

    ```math
    f_n = n \cdot \frac{v_p}{2 l} = n \cdot \frac{150}{2 \times 5} = 15n\ \text{GHz} \quad (n = 1, 2, \dots)
    ```

    At these frequencies, the round-trip phase is $360^\circ$ ($e^{-j2\beta l} = 1$), so the $180^\circ$ exit inversion causes destructive interference between the two reflections, carving deep notches in $S_{11}$ while $S_{21}$ exhibits no dip (only a slight transmission peak).

### 4.4 Model Limitations & Next Module

* **Skin Effect Omission**: High-frequency eddy-current skin effect ($R'(\omega) = R_{\text{dc}} + k_s\sqrt{f}$) is not yet included and will be added in high-frequency refinement.
* **Next Step (Module 02 — 2.5D Package Cascade)**: Introduce micro-bump series inductance and pad shunt capacitance to cascade a realistic 2.5D package channel, along with ABCD matrix cascading and passivity/reciprocity verification.
