"""
Module 05: Coupled-Line Crosstalk & Eye Degradation — Reproducible Report Script
================================================================================
Generates all 9 publication-grade figures (Exp 0–7) and 3 summary CSV tables
into `experiments/05_crosstalk_eye/results/` so README.md renders identically
on GitHub and locally.

Usage (from repository root or module directory):
    python experiments/05_crosstalk_eye/report_metrics.py
"""

from __future__ import annotations

import sys
from pathlib import Path

# Resolve repo root cleanly whether run from repo root or module folder
MODULE_DIR = Path(__file__).resolve().parent
REPO_ROOT = next(
    (p for p in [MODULE_DIR, *MODULE_DIR.parents] if (p / "src" / "crosstalk.py").exists()),
    MODULE_DIR.parent.parent,
)
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src import crosstalk as xt

RESULTS_DIR = MODULE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "figure.dpi": 130,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "font.size": 10,
})
print(f"Loaded: {xt.__file__}")

# ======================================================================
# Notebook Cell 3
# ======================================================================
# 1. Lossless 5 cm Microstrip vs. Stripline
LENGTH_M = 0.05
ms_ideal = xt.make_microstrip_coupled(length=LENGTH_M, k_L=0.14, k_C=0.06, lossy=False)
sl_ideal = xt.make_stripline_coupled(length=LENGTH_M, k=0.10, lossy=False)

# Background sanity check: 4x4 S-matrix reciprocity & passivity
f_chk = np.linspace(0, 40e9, 401)
for cfg in [ms_ideal, sl_ideal]:
    chk = xt.verify_s4p_properties(xt.coupled_line_s4p(cfg, f_chk))
    assert chk["is_reciprocal"] == 1.0 and chk["is_passive"] == 1.0
print("4-port S-matrix check passed: strictly reciprocal & passive.")

# 2. Clean wide pulse: 0->1 at t=0.20 ns, 1->0 at t=1.60 ns (tr = 40 ps)
dt = 1e-12
n_pts = 3000
t = np.arange(n_pts) * dt
t_ns = t * 1e9

ideal_pulse = np.where((t >= 0.20e-9) & (t < 1.60e-9), 1.0, 0.0)
tr = 40e-12
sigma_s = (tr / dt) / 2.5631
hw = int(np.ceil(4.5 * sigma_s))
k_idx = np.arange(-hw, hw + 1)
kern = np.exp(-0.5 * (k_idx / sigma_s) ** 2)
kern /= kern.sum()
v_tx = np.convolve(np.pad(ideal_pulse, hw, mode="edge"), kern, mode="valid")

# Drive Port 1 only; Line 2 remains quiet
a_in = np.zeros((4, n_pts))
a_in[0] = v_tx

b_ms = xt.simulate_4port_time_domain(ms_ideal, a_in, dt)
b_sl = xt.simulate_4port_time_domain(sl_ideal, a_in, dt)

# 3. 2x2 plot: Left = 0->1, Right = 1->0; Top = Microstrip, Bottom = Stripline
fig, axes = plt.subplots(2, 2, figsize=(12.2, 6.8), sharey=True)
windows = [
    ("Single Step: 0 -> 1 (Victim Quiet)", 0.10, 1.10),
    ("Single Step: 1 -> 0 (Victim Quiet)", 1.50, 2.50),
]
datasets = [
    ("Microstrip (k_L=0.14 > k_C=0.06)", b_ms),
    ("Stripline  (k_L=k_C=0.10)", b_sl),
]

for r, (row_title, b_out) in enumerate(datasets):
    for c, (col_title, t0, t1) in enumerate(windows):
        ax = axes[r, c]
        m = (t_ns >= t0) & (t_ns <= t1)
        ax.plot(t_ns[m] - t0, b_out[2, m] * 1e3, color="#AB4827", lw=2.0, label="NEXT (Port 3, Near-End)")
        ax.plot(t_ns[m] - t0, b_out[3, m] * 1e3, color="#006F70", lw=2.0, label="FEXT (Port 4, Far-End)")
        ax.axhline(0, color="#4A6273", lw=0.8, ls="--", alpha=0.6)
        if r == 0:
            ax.set_title(col_title, fontweight="bold")
        if c == 0:
            ax.set_ylabel(f"{row_title}\nVictim Voltage (mV)")
        if r == 1:
            ax.set_xlabel("Time relative to window start (ns)")
        ax.legend(fontsize=8.5, loc="upper right" if c == 0 else "lower right")

axes[0, 0].set_ylim(-330, 330)
fig.suptitle("Exp 0: Single-Step Crosstalk Verification (5 cm Lossless Coupled Pair, tr = 40 ps)", fontsize=12, fontweight="bold")
fig.tight_layout()
fig.savefig(RESULTS_DIR / "exp0_single_step_crosstalk.png", dpi=180, bbox_inches="tight")
plt.close("all")

w_r = (t_ns >= 0.10) & (t_ns <= 1.10)
w_f = (t_ns >= 1.50) & (t_ns <= 2.50)
print(f"[0->1] Microstrip: NEXT = {b_ms[2, w_r].max()*1e3:+.1f} mV, FEXT = {b_ms[3, w_r].min()*1e3:+.1f} mV")
print(f"[0->1] Stripline : NEXT = {b_sl[2, w_r].max()*1e3:+.1f} mV, FEXT = {np.abs(b_sl[3, w_r]).max()*1e3:.2e} mV")
print(f"[1->0] Microstrip: NEXT = {b_ms[2, w_f].min()*1e3:+.1f} mV, FEXT = {b_ms[3, w_f].max()*1e3:+.1f} mV")
print(f"[1->0] Stripline : NEXT = {b_sl[2, w_f].min()*1e3:+.1f} mV, FEXT = {np.abs(b_sl[3, w_f]).max()*1e3:.2e} mV")

# ======================================================================
# Notebook Cell 5
# ======================================================================
def to_db(x):
    return 20.0 * np.log10(np.maximum(np.abs(x), 1e-15))

freqs = np.linspace(0.0, 40e9, 801)
f_ghz = freqs * 1e-9

# Realistic lossy 5 cm coupled lines (skin effect + dielectric loss)
ms_lossy = xt.make_microstrip_coupled(length=LENGTH_M, k_L=0.14, k_C=0.06, lossy=True)
sl_lossy = xt.make_stripline_coupled(length=LENGTH_M, k=0.10, lossy=True)

S_ms = xt.coupled_line_s4p(ms_lossy, freqs)
S_sl = xt.coupled_line_s4p(sl_lossy, freqs)

fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.2), sharex=True)

# (a) Insertion Loss |S21|
axes[0].plot(f_ghz, to_db(S_ms[:, 1, 0]), color="#AB4827", lw=2.0, label="Microstrip ($k_L > k_C$)")
axes[0].plot(f_ghz, to_db(S_sl[:, 1, 0]), color="#006F70", lw=2.0, label="Stripline ($k_L = k_C$)")
axes[0].axvline(16, color="#4A6273", ls="--", lw=1.0, alpha=0.7, label="16 GHz (32G Nyquist)")
axes[0].set_title("(a) Insertion Loss $|S_{21}|$", fontweight="bold")
axes[0].set_ylabel("Magnitude (dB)")
axes[0].set_ylim(-25, 1)
axes[0].legend(fontsize=8.5)

# (b) NEXT |S31|
axes[1].plot(f_ghz, to_db(S_ms[:, 2, 0]), color="#AB4827", lw=1.8, label="Microstrip NEXT")
axes[1].plot(f_ghz, to_db(S_sl[:, 2, 0]), color="#006F70", lw=1.8, ls="--", label="Stripline NEXT")
axes[1].axvline(16, color="#4A6273", ls="--", lw=1.0, alpha=0.7)
axes[1].set_title("(b) Near-End Crosstalk $|S_{31}|$ (NEXT)", fontweight="bold")
axes[1].set_ylim(-60, 0)
axes[1].legend(fontsize=8.5)

# (c) FEXT |S41|
axes[2].plot(f_ghz, to_db(S_ms[:, 3, 0]), color="#AB4827", lw=2.0, label="Microstrip FEXT")
axes[2].plot(f_ghz, to_db(S_sl[:, 3, 0]), color="#006F70", lw=2.0, label="Stripline FEXT")
axes[2].axvline(16, color="#4A6273", ls="--", lw=1.0, alpha=0.7)
axes[2].set_title("(c) Far-End Crosstalk $|S_{41}|$ (FEXT)", fontweight="bold")
axes[2].set_ylim(-60, 0)
axes[2].legend(fontsize=8.5)

for ax in axes:
    ax.set_xlabel("Frequency (GHz)")
    ax.set_xlim(0, 40)

fig.suptitle("Exp 1: 4-Port Coupled-Line Frequency Response (5 cm Lossy, $Z_0 = 50\\,\\Omega$)", fontsize=12, fontweight="bold")
fig.tight_layout()
fig.savefig(RESULTS_DIR / "exp1_s4p_freq_comparison.png", dpi=180, bbox_inches="tight")
plt.close("all")

for f_chk in [8e9, 16e9, 32e9]:
    idx = int(np.argmin(np.abs(freqs - f_chk)))
    print(f"@ {f_chk*1e-9:2.0f} GHz | MS: IL={to_db(S_ms[idx,1,0]):6.2f} dB, NEXT={to_db(S_ms[idx,2,0]):6.2f} dB, FEXT={to_db(S_ms[idx,3,0]):6.2f} dB"
          f"  ||  SL: IL={to_db(S_sl[idx,1,0]):6.2f} dB, NEXT={to_db(S_sl[idx,2,0]):6.2f} dB, FEXT={to_db(S_sl[idx,3,0]):6.2f} dB")

# ======================================================================
# Notebook Cell 7
# ======================================================================
def run_codir_3modes(cfg, w1, w2_even, w2_odd, dt_sim):
    out = {}
    for label, w2 in [("Quiet (Baseline)", np.zeros_like(w1)), ("Even (Same-Phase)", w2_even), ("Odd (Anti-Phase)", w2_odd)]:
        a = np.zeros((4, len(w1)))
        a[0] = w1   # Port 1 (Line 1 TX1)
        a[2] = w2   # Port 3 (Line 2 TX2, co-directional)
        out[label] = xt.simulate_4port_time_domain(cfg, a, dt_sim)[1]  # RX1 at Port 2
    return out

# --- Part A: Single 1->0 edge (clean wide pulse: rises at 0.15 ns, falls 1->0 at 1.40 ns) ---
dt_a = 1e-12
n_a = 2400
t_a = np.arange(n_a) * dt_a
p_pos = np.where((t_a >= 0.15e-9) & (t_a < 1.40e-9), 1.0, 0.0)
tr_a = 25e-12
sig_a = (tr_a / dt_a) / 2.5631
hw_a = int(np.ceil(4.5 * sig_a))
k_a = np.arange(-hw_a, hw_a + 1)
kern_a = np.exp(-0.5 * (k_a / sig_a) ** 2); kern_a /= kern_a.sum()
w_pos = np.convolve(np.pad(p_pos, hw_a, mode="edge"), kern_a, mode="valid")

rx_ms_a = run_codir_3modes(ms_ideal, w_pos, w_pos, -w_pos, dt_a)
rx_sl_a = run_codir_3modes(sl_ideal, w_pos, w_pos, -w_pos, dt_a)

# --- Part B: Short 16 Gbps bit pattern (0 1 0 1 1 0 1 0) ---
bits_short = np.array([0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 0, 0])
br_short = 16e9
sps_s = 64
t_b, w_b1 = xt.generate_nrz_waveform(bits_short, br_short, sps=sps_s, tr_ui=0.25)
dt_b = t_b[1] - t_b[0]

rx_ms_b = run_codir_3modes(ms_ideal, w_b1, w_b1, -w_b1, dt_b)
rx_sl_b = run_codir_3modes(sl_ideal, w_b1, w_b1, -w_b1, dt_b)

# --- 2x2 Plot: Left = Part A (Single 1->0 Edge), Right = Part B (Short Pattern) ---
fig, axes = plt.subplots(2, 2, figsize=(13.0, 6.8), sharey=True)
colors = {"Quiet (Baseline)": ("#4A6273", "--", 1.8), "Even (Same-Phase)": ("#AB4827", "-", 2.0), "Odd (Anti-Phase)": ("#006F70", "-", 2.0)}

m_fall = (t_a >= 1.62e-9) & (t_a <= 1.78e-9)
t_a_ps = (t_a[m_fall] - 1.62e-9) * 1e12

m_b = (t_b >= 0.35e-9) & (t_b <= 0.95e-9)
t_b_ns = (t_b[m_b] - 0.35e-9) * 1e9

for r, (row_lbl, d_a, d_b) in enumerate([
    ("Microstrip (k_L=0.14 > k_C=0.06)", rx_ms_a, rx_ms_b),
    ("Stripline  (k_L=k_C=0.10)", rx_sl_a, rx_sl_b),
]):
    for label, (col, ls, lw) in colors.items():
        axes[r, 0].plot(t_a_ps, d_a[label][m_fall], color=col, ls=ls, lw=lw, label=label)
        axes[r, 1].plot(t_b_ns, d_b[label][m_b], color=col, ls=ls, lw=lw, label=label)
    axes[r, 0].axhline(0.5, color="#B5CBD0", ls=":", lw=1.0)
    axes[r, 0].set_ylabel(f"{row_lbl}\nRX1 Voltage (V)")
    axes[r, 0].legend(fontsize=8.5, loc="upper right")
    axes[r, 1].legend(fontsize=8.5, loc="upper right")

axes[0, 0].set_title("Part A: Single 1 -> 0 Edge at RX1 (tr = 25 ps)", fontweight="bold")
axes[0, 1].set_title("Part B: Short 16 Gbps Pattern (01011010) at RX1", fontweight="bold")
axes[1, 0].set_xlabel("Time relative to window start (ps)")
axes[1, 1].set_xlabel("Time relative to window start (ns)")
axes[0, 0].set_ylim(-0.12, 1.15)

fig.suptitle("Exp 2: Co-Directional Even vs. Odd Mode Timing Skew (5 cm Lossless Pair)", fontsize=12, fontweight="bold")
fig.tight_layout()
fig.savefig(RESULTS_DIR / "exp2_codir_even_odd_waveforms.png", dpi=180, bbox_inches="tight")
plt.close("all")

for name, d in [("Microstrip", rx_ms_a), ("Stripline ", rx_sl_a)]:
    tc = {k: t_a[m_fall][np.argmin(np.abs(v[m_fall] - 0.5))] * 1e12 for k, v in d.items()}
    print(f"[{name}] 50% crossing: Odd={tc['Odd (Anti-Phase)']:.1f} ps, Quiet={tc['Quiet (Baseline)']:.1f} ps, "
          f"Even={tc['Even (Same-Phase)']:.1f} ps | Even-Odd Skew = {tc['Even (Same-Phase)'] - tc['Odd (Anti-Phase)']:.1f} ps")

# ======================================================================
# Notebook Cell 9
# ======================================================================
BIT_RATE = 32e9
SPS = 32
N_BITS = 512
TR_UI = 0.25

rng = np.random.default_rng(42)
bits_v = rng.integers(0, 2, size=N_BITS)
bits_a = rng.integers(0, 2, size=N_BITS)

t_eye, w_v = xt.generate_nrz_waveform(bits_v, BIT_RATE, sps=SPS, tr_ui=TR_UI)
_, w_a_rand = xt.generate_nrz_waveform(bits_a, BIT_RATE, sps=SPS, tr_ui=TR_UI)
_, w_a_odd = xt.generate_nrz_waveform(1 - bits_v, BIT_RATE, sps=SPS, tr_ui=TR_UI)
dt_eye = t_eye[1] - t_eye[0]

eye_modes = {
    "Quiet (No Aggressor)": np.zeros_like(w_v),
    "Even Mode (Co-Dir Same)": w_v,
    "Odd Mode (Co-Dir Anti)": w_a_odd,
    "Random PRBS (Co-Dir)": w_a_rand,
}

def plot_4mode_eye(params, filename, title_prefix, color):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0), sharex=True, sharey=True)
    axes = axes.ravel()
    records = []
    ref_shift = None
    t_ui = np.linspace(0.0, 2.0, 2 * SPS, endpoint=False)

    for ax, (mode_name, w_agg) in zip(axes, eye_modes.items()):
        a_ports = np.zeros((4, len(t_eye)))
        a_ports[0] = w_v
        a_ports[2] = w_agg  # Port 3: co-directional aggressor
        b_ports = xt.simulate_4port_time_domain(params, a_ports, dt_eye)
        rx = b_ports[1]     # Port 2: RX1
        m = xt.measure_eye_metrics(rx, SPS, BIT_RATE, skip_ui=40)

        # 对齐到 Module 04 习惯：Quiet 最佳采样点落在 1.0 UI 正中央，左右各留 0.5 UI
        if ref_shift is None:
            ref_shift = SPS - int(m["best_sample_idx"])

        start = 40 * SPS
        n_traces = min((len(rx) - start) // SPS - 2, 160)
        segs = np.array([rx[start + i * SPS - ref_shift : start + (i + 2) * SPS - ref_shift] for i in range(n_traces)])
        for seg in segs:
            ax.plot(t_ui, seg, color=color, alpha=0.14, lw=0.85)

        # 水平判定线 V_mid 与居中采样时钟线 1.0 UI
        v_mid = m["v_mid_v"]
        ax.axhline(v_mid, color="#4A6273", ls=":", lw=1.1, alpha=0.85)
        ax.axvline(1.0, color="#4A6273", ls="--", lw=1.1, alpha=0.8)
        ax.text(
            1.0, 1.17, "Sampling Clock (1.0 UI)",
            color="#4A6273", fontsize=7.8, fontweight="bold", ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#B5CBD0", alpha=0.92),
        )
        ax.text(
            1.98, v_mid + 0.04, "V_mid",
            color="#4A6273", fontsize=7.8, ha="right", va="bottom",
            bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.8),
        )

        # 在中央区域 [0.45, 1.55] UI 找到主眼睛并清晰标注 EH 与 EW（互不重合）
        heights = np.full(2 * SPS, -1.0)
        y_hi, y_lo = np.zeros(2 * SPS), np.zeros(2 * SPS)
        for k in range(2 * SPS):
            col = segs[:, k]
            ones, zeros = col[col >= v_mid], col[col < v_mid]
            if len(ones) > 0 and len(zeros) > 0:
                y_hi[k], y_lo[k] = np.min(ones), np.max(zeros)
                heights[k] = y_hi[k] - y_lo[k]

        mid_mask = (t_ui >= 0.45) & (t_ui <= 1.55)
        best_k = int(np.where(mid_mask)[0][np.argmax(heights[mid_mask])])
        if heights[best_k] > 0:
            # 竖直青色双箭头：Eye Height (min_1 - max_0)
            ax.annotate(
                "", xy=(t_ui[best_k], y_hi[best_k]), xytext=(t_ui[best_k], y_lo[best_k]),
                arrowprops=dict(arrowstyle="<->", color="#006F70", lw=2.2),
            )
            ax.text(
                t_ui[best_k] + 0.05, y_hi[best_k] - 0.05, "EH",
                color="#006F70", fontsize=8.5, fontweight="bold", ha="left", va="top",
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88),
            )

            # 水平深蓝双箭头：Eye Width (t_right - t_left)
            swing = np.max(segs) - np.min(segs)
            open_mask = heights > 0.02 * swing
            lk = rk = best_k
            while lk > 0 and open_mask[lk - 1]:
                lk -= 1
            while rk < 2 * SPS - 1 and open_mask[rk + 1]:
                rk += 1
            if rk > lk:
                ax.annotate(
                    "", xy=(t_ui[rk], v_mid), xytext=(t_ui[lk], v_mid),
                    arrowprops=dict(arrowstyle="<->", color="#142D42", lw=2.2),
                )
                ew_y = (y_lo[best_k] - 0.09) if (t_ui[rk] - t_ui[lk]) < 0.30 else (v_mid - 0.12)
                ax.text(
                    0.5 * (t_ui[lk] + t_ui[rk]), ew_y, "EW",
                    color="#142D42", fontsize=8.5, fontweight="bold", ha="center", va="top",
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.88),
                )

        ax.set_title(mode_name, fontweight="bold")
        ax.text(
            0.03, 0.05,
            f"EH = {m['eye_height_v']*1e3:.0f} mV\n"
            f"EW = {m['eye_width_ui']:.2f} UI ({m['eye_width_ps']:.1f} ps)\n"
            f"Jitter = {m['jitter_pp_ps']:.1f} ps",
            transform=ax.transAxes,
            fontsize=8.6,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#B5CBD0", alpha=0.92),
        )
        records.append({
            "Channel": title_prefix,
            "Mode": mode_name,
            "Eye Height (mV)": round(m["eye_height_v"] * 1e3, 1),
            "Eye Width (UI)": round(m["eye_width_ui"], 3),
            "Eye Width (ps)": round(m["eye_width_ps"], 2),
            "Jitter pp (ps)": round(m["jitter_pp_ps"], 2),
        })

    for ax in axes[2:]:
        ax.set_xlabel("Time (UI) — aligned to Quiet sampling clock at 1.0 UI")
    for ax in axes[0::2]:
        ax.set_ylabel("RX1 Voltage (V)")
    axes[0].set_ylim(-0.25, 1.28)

    fig.suptitle(f"32 Gbps NRZ 4-Mode Eye Diagrams — {title_prefix}", fontsize=12.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / filename, dpi=180, bbox_inches="tight")
    plt.close("all")
    return records

rec_ms = plot_4mode_eye(ms_lossy, "exp3_eye_microstrip_4mode.png", "Microstrip (k_L=0.14, k_C=0.06)", "#AB4827")
df_exp3 = pd.DataFrame(rec_ms)
display(df_exp3) if "display" in globals() else print(df_exp3.to_string(index=False))

# ======================================================================
# Notebook Cell 11
# ======================================================================
rec_sl = plot_4mode_eye(sl_lossy, "exp4_eye_stripline_4mode.png", "Stripline (k_L=k_C=0.10)", "#006F70")

# 汇总 Exp 3（微带）与 Exp 4（带状）指标并保存 CSV
df_exp34 = pd.DataFrame(rec_ms + rec_sl)
df_exp34.to_csv(RESULTS_DIR / "exp3_4_eye_metrics.csv", index=False)
display(df_exp34) if "display" in globals() else print(df_exp34.to_string(index=False))

# ======================================================================
# Notebook Cell 13
# ======================================================================
# === Exp 5: 32 Gbps Co-Directional vs. Counter-Directional Crosstalk ===

from src.crosstalk import simulate_4port_time_domain, measure_eye_metrics
from matplotlib.gridspec import GridSpec

def run_rx1_mode(params, mode: str) -> np.ndarray:
    """Simulate RX1 (Port 2) under 'quiet', 'codir' (TX2@Port3), or 'counter' (TX2@Port4)."""
    a = np.zeros((4, len(t_eye)))
    a[0] = w_v
    if mode == "codir":
        a[2] = w_a_rand
    elif mode == "counter":
        a[3] = w_a_rand
    return simulate_4port_time_domain(params, a, dt_eye)[1]

rx_sl_quiet   = run_rx1_mode(sl_lossy, "quiet")
rx_sl_codir   = run_rx1_mode(sl_lossy, "codir")
rx_sl_counter = run_rx1_mode(sl_lossy, "counter")
rx_ms_codir   = run_rx1_mode(ms_lossy, "codir")
rx_ms_counter = run_rx1_mode(ms_lossy, "counter")

next_noise_sl = rx_sl_counter - rx_sl_quiet

def draw_centered_eye(ax, rx_wave, title, color):
    m = measure_eye_metrics(rx_wave, SPS, BIT_RATE)
    # Center the open eye at 1.0 UI (0.5 UI left, 0.5 UI right) — Module 04 convention
    ref_shift = SPS - int(m["best_sample_idx"])
    shifted = np.roll(rx_wave, ref_shift)
    n_ui = len(shifted) // SPS
    start_ui, end_ui = 30, n_ui - 10
    t_2ui = np.arange(2 * SPS) / SPS
    for u in range(start_ui, end_ui - 2):
        seg = shifted[u * SPS : (u + 2) * SPS]
        ax.plot(t_2ui, seg, color=color, alpha=0.14, lw=0.8)

    v_mid = m["v_mid_v"]
    eh = m["eye_height_v"]
    ew_ui = m["eye_width_ui"]
    ew_ps = m["eye_width_ps"]
    jit_ps = m["jitter_pp_ps"]

    ax.axvline(1.0, color="#333333", ls="--", lw=1.0, alpha=0.75)
    ax.axhline(v_mid, color="#555555", ls=":", lw=1.0, alpha=0.75)

    if eh > 0.02:
        ax.annotate(
            "", xy=(1.0, v_mid + eh / 2), xytext=(1.0, v_mid - eh / 2),
            arrowprops=dict(arrowstyle="<->", color="#D62728", lw=1.8),
        )
        ax.text(
            1.04, v_mid + 0.08, f"EH = {eh*1e3:.1f} mV",
            color="#D62728", fontsize=9, fontweight="bold", va="bottom",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82),
        )
    if ew_ui > 0.05:
        y_ew = v_mid - 0.14
        ax.annotate(
            "", xy=(1.0 + ew_ui / 2, y_ew), xytext=(1.0 - ew_ui / 2, y_ew),
            arrowprops=dict(arrowstyle="<->", color="#1F77B4", lw=1.8),
        )
        ax.text(
            1.0, y_ew - 0.06, f"EW = {ew_ui:.2f} UI ({ew_ps:.1f} ps)",
            color="#1F77B4", fontsize=8.5, fontweight="bold", ha="center", va="top",
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82),
        )

    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(-0.32, 1.32)
    ax.set_title(title, fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Time [UI]  (Sampling Clock at 1.0 UI)", fontsize=9)
    ax.set_ylabel("RX1 Voltage [V]", fontsize=9)
    ax.grid(True, alpha=0.25)
    ax.text(
        0.03, 0.96,
        f"EH: {eh*1e3:.1f} mV | EW: {ew_ui:.3f} UI | Jitter: {jit_ps:.1f} ps",
        transform=ax.transAxes, fontsize=8.5, va="top",
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#CCCCCC", alpha=0.9),
    )
    return m

fig = plt.figure(figsize=(13.5, 10.5))
gs = GridSpec(3, 2, height_ratios=[0.85, 1.0, 1.0], hspace=0.38, wspace=0.22)

# Top row: 18-UI steady-state window showing Stripline Counter-Dir NEXT noise
ax_top = fig.add_subplot(gs[0, :])
u0, u1 = 40, 58
sl_slice = slice(u0 * SPS, u1 * SPS)
t_ns = (t_eye[sl_slice] - t_eye[u0 * SPS]) * 1e9
ax_top.plot(t_ns, rx_sl_quiet[sl_slice], color="#666666", lw=1.4, ls="--", label="RX1 Quiet (TX2 off)")
ax_top.plot(t_ns, rx_sl_counter[sl_slice], color="#D62728", lw=1.6, label="RX1 Counter-Dir (TX2 active at Port 4)")
ax_top.plot(t_ns, next_noise_sl[sl_slice], color="#1F77B4", lw=1.4, label="Isolated NEXT = RX1_counter - RX1_quiet")
ax_top.axhline(0.0, color="#999999", lw=0.8, ls=":")
ax_top.set_title("(a) 32 Gbps Stripline Counter-Directional Time-Domain Waveform: NEXT Cannot Be Canceled", fontsize=11, fontweight="bold")
ax_top.set_xlabel("Relative Time [ns]  (18 UI window, 1 UI = 31.25 ps)", fontsize=9.5)
ax_top.set_ylabel("Voltage [V]", fontsize=9.5)
ax_top.set_ylim(-0.22, 1.18)
ax_top.grid(True, alpha=0.25)
ax_top.legend(loc="upper right", ncol=3, fontsize=8.5, framealpha=0.92)

# Bottom 2x2: Centered eye diagrams
m_sl_co = draw_centered_eye(fig.add_subplot(gs[1, 0]), rx_sl_codir,   "(b) Stripline — Co-Directional (FEXT Canceled)",      "#2CA02C")
m_sl_ct = draw_centered_eye(fig.add_subplot(gs[1, 1]), rx_sl_counter, "(c) Stripline — Counter-Directional (Hit by NEXT)", "#FF7F0E")
m_ms_co = draw_centered_eye(fig.add_subplot(gs[2, 0]), rx_ms_codir,   "(d) Microstrip — Co-Directional (Hit by FEXT)",       "#D62728")
m_ms_ct = draw_centered_eye(fig.add_subplot(gs[2, 1]), rx_ms_counter, "(e) Microstrip — Counter-Directional (Skew + NEXT)",  "#9467BD")

fig.suptitle("Exp 5: 32 Gbps Co-Directional vs. Counter-Directional Crosstalk (5 cm Lossy Package Substrate)", fontsize=12.5, fontweight="bold", y=0.955)
fig_path = RESULTS_DIR / "exp5_codir_vs_counter_32g.png"
plt.savefig(fig_path, dpi=200, bbox_inches="tight")
plt.close("all")

# Print clean summary table
rows = [
    ("Stripline",  "Co-Dir (FEXT)",      m_sl_co),
    ("Stripline",  "Counter-Dir (NEXT)", m_sl_ct),
    ("Microstrip", "Co-Dir (FEXT)",      m_ms_co),
    ("Microstrip", "Counter-Dir (NEXT)", m_ms_ct),
]
print(f"{'Channel':<12} | {'Routing':<20} | {'EH [mV]':>8} | {'EW [UI]':>8} | {'EW [ps]':>8} | {'Jitter [ps]':>11}")
print("-" * 80)
for ch, rt, m in rows:
    print(f"{ch:<12} | {rt:<20} | {m['eye_height_v']*1e3:8.1f} | {m['eye_width_ui']:8.3f} | {m['eye_width_ps']:8.2f} | {m['jitter_pp_ps']:11.2f}")
print(f"\nPeak |NEXT| on Stripline RX1 (steady state): {np.max(np.abs(next_noise_sl[30*SPS:-10*SPS]))*1e3:.1f} mV")

# ======================================================================
# Notebook Cell 15
# ======================================================================
# Exp 6: Crosstalk in High-Resistance RDL

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.special import erf
from src import crosstalk as xt



# ============================================================
# 1. Coupled RDL model — consistent with Modules 01–04
# ============================================================

rdl6 = xt.CoupledLineParams(
    length=5e-3,          # 5 mm
    R_dc=6000.0,          # 6 ohm/mm
    R_skin=0.0,
    L=0.3333e-6,          # 0.3333 nH/mm
    C=0.1333e-9,          # 0.1333 pF/mm
    tan_d=0.01,
    k_L=0.10,
    k_C=0.10,
    z0=50.0,
    name="High-R Stripline RDL"
)

cases6 = [
    replace(
        rdl6,
        R_dc=0.0,
        name="Stripline RDL (R = 0)"
    ),

    rdl6,

    replace(
        rdl6,
        k_L=0.14,
        k_C=0.06,
        name="High-R Microstrip RDL"
    )
]


# ============================================================
# 2. Frequency grid and single-step excitation
# ============================================================

f6 = np.linspace(0, 40e9, 801)

# 16 GHz: Nyquist frequency of 32 Gbps NRZ
i16 = np.argmin(abs(f6 - 16e9))

dt_ps = 0.25
tr_ps = 40.0

t6 = np.arange(-300, 1700, dt_ps)

win6 = (t6 >= -50) & (t6 <= 160)

# Initialize all four incident waves to zero
a6 = np.zeros((4, len(t6)))

# Line 1: 0 -> 1 V incident step at Port 1
# Gaussian edge with 40 ps rise time (10-90%)

a6[0] = 0.5 * (
    1 + erf(
        t6 / (np.sqrt(2) * tr_ps / 2.5631)
    )
)

# Port 2: No incident wave
# Port 3: Quiet victim
# Port 4: Quiet victim


# ============================================================
# 3. Frequency-domain and time-domain simulation
# ============================================================

fig, axes = plt.subplots(
    2, 3,
    figsize=(15, 7.5),
    sharex="row"
)

styles6 = [
    ("#74808C", "--"),
    ("#00746F", "-"),
    ("#B74C2C", "-")
]

rows6 = []


def signed_peak6(v):
    """Signed peak voltage within the observation window."""

    x = v[win6] * 1e3

    return x[np.argmax(np.abs(x))]


for cfg, (color, ls) in zip(cases6, styles6):

    # Calculate full 4-port S-parameter matrix
    S = xt.coupled_line_s4p(cfg, f6)

    # Time-domain simulation: b(f) = S(f) @ a(f)
    b = xt.simulate_4port_time_domain(
        cfg,
        a6,
        dt_ps * 1e-12
    )

    # Frequency-domain responses
    # Column 0: S21 — Transmission
    # Column 1: S31 — NEXT
    # Column 2: S41 — FEXT

    db = 20 * np.log10(
        np.maximum(
            np.abs(S[:, 1:4, 0]),
            1e-15
        )
    )

    style = dict(
        color=color,
        ls=ls,
        lw=2,
        label=cfg.name
    )

    # Plot frequency and time responses
    for j in range(3):

        # Top row: S21, S31, S41
        # Omit DC from dB plots because NEXT and FEXT vanish at DC

        axes[0, j].plot(
            f6[1:] / 1e9,
            db[1:, j],
            **style
        )

        # Bottom row: Port 2, Port 3, Port 4
        # Transmission in V; NEXT and FEXT in mV

        scale = 1 if j == 0 else 1e3

        axes[1, j].plot(
            t6[win6],
            scale * b[j + 1, win6],
            **style
        )

    # Store numerical results
    rows6.append([
        cfg.name,

        db[i16, 0],                     # S21 at 16 GHz
        db[i16, 1],                     # S31 at 16 GHz
        db[i16, 2],                     # S41 at 16 GHz

        S[0, 1, 0].real * 1.0,          # DC received voltage

        signed_peak6(b[2]),             # Peak NEXT
        signed_peak6(b[3])              # Peak FEXT
    ])


# ============================================================
# 4. Plot formatting — 2 rows x 3 columns
# ============================================================

top6 = [
    "(a) S21 | Transmission",
    "(b) S31 | NEXT",
    "(c) S41 | FEXT"
]

bottom6 = [
    "(d) Port 2 | Transmission",
    "(e) Port 3 | NEXT",
    "(f) Port 4 | FEXT"
]

for j in range(3):

    upper, lower = axes[:, j]

    # Frequency domain
    upper.set(
        title=top6[j],
        xlabel="Frequency (GHz)",
        ylabel="Magnitude (dB)",
        xlim=(0, 40)
    )

    upper.axvline(
        16,
        color="gray",
        ls=":",
        lw=1.2
    )

    # Time domain
    lower.set(
        title=bottom6[j],
        xlabel="Time from incident midpoint (ps)",
        ylabel=(
            "RX1 voltage (V)"
            if j == 0
            else "Victim voltage (mV)"
        ),
        xlim=(-50, 160)
    )

    lower.axhline(
        0,
        color="gray",
        lw=0.8
    )

    for panel in (upper, lower):

        panel.grid(True, alpha=0.25)
        panel.title.set_fontweight("bold")


# Add incident waveform for comparison at Port 2

axes[1, 0].plot(
    t6[win6],
    a6[0, win6],
    "k:",
    lw=1.4,
    label="Incident at Port 1"
)

axes[1, 0].legend(
    handles=[axes[1, 0].lines[-1]],
    loc="lower right",
    fontsize=9
)


# Figure title and shared legend

fig.suptitle(
    "Exp 6 | 5 mm Coupled RDL | "
    "Line 1: 0 to 1 V (40 ps) | Line 2: Quiet",
    fontsize=14,
    fontweight="bold"
)

fig.legend(
    *axes[0, 0].get_legend_handles_labels(),
    loc="upper center",
    bbox_to_anchor=(0.5, 0.94),
    ncol=3,
    frameon=False
)

fig.tight_layout(
    rect=(0, 0, 1, 0.89),
    h_pad=2
)

fig.savefig(
    RESULTS_DIR / "exp6_rdl_crosstalk.png",
    dpi=180,
    bbox_inches="tight"
)

plt.close("all")


# ============================================================
# 5. Numerical results
# ============================================================

table6 = pd.DataFrame(
    rows6,
    columns=[
        "Channel",
        "S21 (dB)",
        "S31 (dB)",
        "S41 (dB)",
        "V_RX1 DC (V)",
        "NEXT peak (mV)",
        "FEXT peak (mV)"
    ]
)

print(
    "S-parameters at 16 GHz | "
    "DC and peaks for a 1 V incident step"
)

print(table6.round(4).to_string(index=False))

table6.to_csv(
    RESULTS_DIR / "exp6_rdl_crosstalk.csv",
    index=False
)

# ======================================================================
# Exp 7: 32 Gbps Eye Margin & Crosstalk Penalty in High-Resistance RDL
# ======================================================================

from dataclasses import replace as _replace7
from src import crosstalk as _xt7

rdl7_base = _xt7.CoupledLineParams(
    length=5e-3,          # 5 mm
    R_dc=6000.0,          # 6 ohm/mm
    R_skin=0.0,
    L=0.3333e-6,          # 0.3333 nH/mm
    C=0.1333e-9,          # 0.1333 pF/mm
    tan_d=0.01,
    k_L=0.10,
    k_C=0.10,
    z0=50.0,
    name="High-R Stripline RDL (k = 0.10)",
)

cases7 = [
    (_replace7(rdl7_base, R_dc=0.0, name="Stripline RDL (R = 0, k = 0.10)"), "SL (R = 0)\n(k = 0.10)"),
    (rdl7_base, "High-R SL\n(k = 0.10)"),
    (_replace7(rdl7_base, k_L=0.14, k_C=0.06, name="High-R Microstrip RDL (kL=0.14, kC=0.06)"), "High-R MS\n(0.14 / 0.06)"),
    (_replace7(rdl7_base, k_L=0.25, k_C=0.25, name="Strong-Coupling High-R SL (k = 0.25)"), "Strong High-R SL\n(k = 0.25)"),
]

BIT_RATE_7 = 32e9
UI_PS_7 = 1e12 / BIT_RATE_7
SPS_7 = 128
N_BITS_7 = 512
SKIP_LEFT_7, SKIP_RIGHT_7 = 32, 16

rng7 = np.random.default_rng(42)
bits_v7 = rng7.integers(0, 2, size=N_BITS_7)
bits_a7 = rng7.integers(0, 2, size=N_BITS_7)

t7, w_v7 = _xt7.generate_nrz_waveform(
    bits_v7, bit_rate=BIT_RATE_7, sps=SPS_7, tr_ui=0.25, v_low=0.0, v_high=1.0
)
_, w_a7 = _xt7.generate_nrz_waveform(
    bits_a7, bit_rate=BIT_RATE_7, sps=SPS_7, tr_ui=0.25, v_low=0.0, v_high=1.0
)
dt7 = float(t7[1] - t7[0])


def run_rx1_exp7(cfg, mode: str) -> np.ndarray:
    a = np.zeros((4, len(w_v7)))
    a[0] = w_v7
    if mode == "Quiet":
        pass
    elif mode == "Even":
        a[2] = w_v7
    elif mode == "Odd":
        a[2] = 1.0 - w_v7
    elif mode == "Random Co-Dir":
        a[2] = w_a7
    elif mode == "Random Counter-Dir":
        a[3] = w_a7
    else:
        raise ValueError(f"Unknown mode: {mode}")
    return _xt7.simulate_4port_time_domain(cfg, a, dt7)[1]


def lock_quiet_clock(rx_quiet, tx_wave, bits):
    s0, s1 = SKIP_LEFT_7 * SPS_7, (len(bits) - SKIP_RIGHT_7) * SPS_7
    x = tx_wave[s0:s1] - np.mean(tx_wave[s0:s1])
    y = rx_quiet[s0:s1] - np.mean(rx_quiet[s0:s1])
    max_lag = 10 * SPS_7
    corr = [np.dot(x[: len(x) - lag], y[lag:]) for lag in range(max_lag)]
    coarse_lag = int(np.argmax(corr))

    valid_u = np.arange(SKIP_LEFT_7, len(bits) - SKIP_RIGHT_7)
    ones = bits[valid_u] == 1
    zeros = ~ones

    best_eh = -1e9
    best_center = coarse_lag + SPS_7 // 2
    for offset in range(-SPS_7 // 2, SPS_7 // 2 + 1):
        center = coarse_lag + SPS_7 // 2 + offset
        samples = rx_quiet[valid_u * SPS_7 + center]
        eh = np.min(samples[ones]) - np.max(samples[zeros])
        if eh > best_eh:
            best_eh = eh
            best_center = center
    return int(best_center)


def measure_fixed_clock_eye(rx_wave, bits, v_th, center_offset):
    valid_u = np.arange(SKIP_LEFT_7, len(bits) - SKIP_RIGHT_7)
    ones = bits[valid_u] == 1
    zeros = ~ones

    segs = np.array([
        rx_wave[u * SPS_7 + center_offset - SPS_7 : u * SPS_7 + center_offset + SPS_7]
        for u in valid_u
    ])

    v_one_min = float(np.min(segs[ones, SPS_7]))
    v_zero_max = float(np.max(segs[zeros, SPS_7]))
    eh_mv = max(0.0, (v_one_min - v_zero_max) * 1e3)

    inner_upper = np.min(segs[ones], axis=0)
    inner_lower = np.max(segs[zeros], axis=0)

    t_ui = np.arange(2 * SPS_7) / SPS_7
    left_crossings, right_crossings = [], []

    for seg in segs:
        d = seg - v_th
        for k in range(SPS_7, 0, -1):
            if d[k] == 0.0:
                left_crossings.append(t_ui[k])
                break
            if d[k] * d[k - 1] < 0.0:
                frac = abs(d[k]) / (abs(d[k]) + abs(d[k - 1]))
                left_crossings.append(t_ui[k] - frac / SPS_7)
                break
        for k in range(SPS_7, 2 * SPS_7 - 1):
            if d[k] == 0.0:
                right_crossings.append(t_ui[k])
                break
            if d[k] * d[k + 1] < 0.0:
                frac = abs(d[k]) / (abs(d[k]) + abs(d[k + 1]))
                right_crossings.append(t_ui[k] + frac / SPS_7)
                break

    t_left = max(left_crossings) if left_crossings else 1.0
    t_right = min(right_crossings) if right_crossings else 1.0
    ew_ui = max(0.0, t_right - t_left)
    ew_ps = ew_ui * UI_PS_7

    return {
        "v_th": v_th,
        "eh_mv": eh_mv,
        "ew_ui": ew_ui,
        "ew_ps": ew_ps,
        "v_one_min": v_one_min,
        "v_zero_max": v_zero_max,
        "segs": segs,
        "t_ui": t_ui,
        "inner_upper": inner_upper,
        "inner_lower": inner_lower,
    }


modes7 = ["Quiet", "Even", "Odd", "Random Co-Dir", "Random Counter-Dir"]
records7 = []
strong_results7 = {}

for cfg, short_lbl in cases7:
    s_dc = _xt7.coupled_line_s4p(cfg, np.array([0.0]))[0, 1, 0].real
    v_th = 0.5 * s_dc

    rx_quiet = run_rx1_exp7(cfg, "Quiet")
    locked_center = lock_quiet_clock(rx_quiet, w_v7, bits_v7)
    m_quiet = measure_fixed_clock_eye(rx_quiet, bits_v7, v_th, locked_center)

    if "Strong-Coupling" in cfg.name:
        strong_results7["Quiet"] = m_quiet

    records7.append({
        "Channel": cfg.name,
        "ShortLabel": short_lbl,
        "Mode": "Quiet",
        "EH (mV)": m_quiet["eh_mv"],
        "EW (ps)": m_quiet["ew_ps"],
        "dEH (mV)": 0.0,
        "dEW (ps)": 0.0,
    })

    for mode in modes7[1:]:
        rx = run_rx1_exp7(cfg, mode)
        m = measure_fixed_clock_eye(rx, bits_v7, v_th, locked_center)
        if "Strong-Coupling" in cfg.name:
            strong_results7[mode] = m
        records7.append({
            "Channel": cfg.name,
            "ShortLabel": short_lbl,
            "Mode": mode,
            "EH (mV)": m["eh_mv"],
            "EW (ps)": m["ew_ps"],
            "dEH (mV)": m_quiet["eh_mv"] - m["eh_mv"],
            "dEW (ps)": m_quiet["ew_ps"] - m["ew_ps"],
        })

df7 = pd.DataFrame(records7)

short_labels = [lbl for _, lbl in cases7]
x = np.arange(len(short_labels))


def _get_vals7(mode, col):
    sub = df7[df7["Mode"] == mode].set_index("ShortLabel")
    return [sub.loc[lbl, col] for lbl in short_labels]


fig1, axes1 = plt.subplots(1, 3, figsize=(15.5, 4.8))
c_quiet, c_codir, c_ctdir = "#74808C", "#00746F", "#B74C2C"

w = 0.25
b1 = axes1[0].bar(x - w, _get_vals7("Quiet", "EH (mV)"), w, color=c_quiet, label="Quiet")
b2 = axes1[0].bar(x, _get_vals7("Random Co-Dir", "EH (mV)"), w, color=c_codir, label="Random Co-Dir")
b3 = axes1[0].bar(x + w, _get_vals7("Random Counter-Dir", "EH (mV)"), w, color=c_ctdir, label="Random Counter-Dir")
for bars in (b1, b2, b3):
    for bar in bars:
        h = bar.get_height()
        axes1[0].text(
            bar.get_x() + bar.get_width() / 2, h + 14, f"{h:.0f}",
            ha="center", va="bottom", fontsize=7.8, fontweight="bold"
        )
axes1[0].set_title("(a) Absolute Eye Height", fontweight="bold")
axes1[0].set_ylabel("Eye Height (mV)")
axes1[0].set_ylim(0, 1140)
axes1[0].legend(frameon=False, fontsize=8.5, loc="upper right")

w2 = 0.34
b4 = axes1[1].bar(x - w2 / 2, _get_vals7("Random Co-Dir", "dEH (mV)"), w2, color=c_codir, label="Random Co-Dir")
b5 = axes1[1].bar(x + w2 / 2, _get_vals7("Random Counter-Dir", "dEH (mV)"), w2, color=c_ctdir, label="Random Counter-Dir")
for bars in (b4, b5):
    for bar in bars:
        h = bar.get_height()
        axes1[1].text(
            bar.get_x() + bar.get_width() / 2, max(h, 0) + 4, f"{h:.1f}",
            ha="center", va="bottom", fontsize=8.2, fontweight="bold"
        )
axes1[1].set_title("(b) Vertical Penalty (ΔEH vs. Quiet)", fontweight="bold")
axes1[1].set_ylabel("Eye Height Lost (mV)")
axes1[1].set_ylim(0, 245)
axes1[1].legend(frameon=False, fontsize=8.5, loc="upper left")

b6 = axes1[2].bar(x - w2 / 2, _get_vals7("Random Co-Dir", "dEW (ps)"), w2, color=c_codir, label="Random Co-Dir")
b7 = axes1[2].bar(x + w2 / 2, _get_vals7("Random Counter-Dir", "dEW (ps)"), w2, color=c_ctdir, label="Random Counter-Dir")
for bars in (b6, b7):
    for bar in bars:
        h = bar.get_height()
        axes1[2].text(
            bar.get_x() + bar.get_width() / 2, max(h, 0) + 0.06, f"{h:.2f}",
            ha="center", va="bottom", fontsize=8.2, fontweight="bold"
        )
axes1[2].set_title("(c) Horizontal Penalty (ΔEW vs. Quiet)", fontweight="bold")
axes1[2].set_ylabel("Eye Width Lost (ps)")
axes1[2].set_ylim(0, 3.15)
axes1[2].legend(frameon=False, fontsize=8.5, loc="upper left")

for ax in axes1:
    ax.set_xticks(x)
    ax.set_xticklabels(short_labels, fontsize=8.5)
    ax.grid(axis="y", alpha=0.25)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig1.suptitle(
    "Exp 7a | 32 Gbps RDL Eye Margin & Crosstalk Penalty (5 mm, Fixed Quiet Clock)",
    fontsize=13, fontweight="bold"
)
fig1.tight_layout(rect=(0, 0, 1, 0.94))
fig1.savefig(RESULTS_DIR / "exp7_rdl_eye_penalty.png", dpi=180, bbox_inches="tight")
plt.close("all")

fig2, axes2 = plt.subplots(2, 2, figsize=(13.0, 8.6), sharex=True, sharey=True)
q_ref = strong_results7["Quiet"]
t_ui = q_ref["t_ui"]
q_open = q_ref["inner_upper"] > q_ref["inner_lower"]

eye_specs = [
    ("Even",               "(a) Even Mode (Co-Dir, Same Polarity)",      "#2B5B84"),
    ("Odd",                "(b) Odd Mode (Co-Dir, Opposite Polarity)",   "#8A3B6A"),
    ("Random Co-Dir",      "(c) Random Co-Directional (FEXT)",           "#00746F"),
    ("Random Counter-Dir", "(d) Random Counter-Directional (NEXT)",      "#B74C2C"),
]

for ax, (mode, title, color) in zip(axes2.flat, eye_specs):
    m = strong_results7[mode]
    for seg in m["segs"][::2]:
        ax.plot(t_ui, seg, color=color, alpha=0.14, lw=0.75)

    ax.plot(t_ui[q_open], q_ref["inner_upper"][q_open], color="#4B5563", ls="--", lw=1.6, label="Quiet inner eye")
    ax.plot(t_ui[q_open], q_ref["inner_lower"][q_open], color="#4B5563", ls="--", lw=1.6)

    ax.axvline(1.0, color="#374151", ls=":", lw=1.0, alpha=0.7)
    ax.axhline(m["v_th"], color="#374151", ls=":", lw=1.0, alpha=0.7)

    if m["eh_mv"] > 10:
        ax.annotate(
            "", xy=(1.0, m["v_one_min"]), xytext=(1.0, m["v_zero_max"]),
            arrowprops=dict(arrowstyle="<->", color="#111827", lw=1.6)
        )

    deh = q_ref["eh_mv"] - m["eh_mv"]
    dew = q_ref["ew_ps"] - m["ew_ps"]
    sign_eh = "-" if deh > 0 else "+"
    ax.text(
        0.03, 0.96,
        f"EH: {m['eh_mv']:.1f} mV ({sign_eh}{abs(deh):.1f} mV vs Quiet)\n"
        f"EW: {m['ew_ps']:.2f} ps (ΔEW: {dew:+.2f} ps)",
        transform=ax.transAxes, fontsize=8.8, va="top",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#D1D5DB", alpha=0.92),
    )

    ax.set_title(title, fontsize=10.5, fontweight="bold")
    ax.set_xlim(0.0, 2.0)
    ax.set_ylim(-0.18, 0.98)
    ax.grid(True, alpha=0.25)

for ax in axes2[1, :]:
    ax.set_xlabel("Time (UI) — Locked to Quiet Sampling Clock at 1.0 UI")
for ax in axes2[:, 0]:
    ax.set_ylabel("RX1 Voltage (V)")

axes2[0, 0].legend(loc="lower right", fontsize=8.5, framealpha=0.9)

fig2.suptitle(
    "Exp 7b | Strong-Coupling High-R Stripline RDL (5 mm, 6 Ω/mm, k = 0.25) at 32 Gbps",
    fontsize=13, fontweight="bold"
)
fig2.tight_layout(rect=(0, 0, 1, 0.95))
fig2.savefig(RESULTS_DIR / "exp7_rdl_strong_coupling_eyes.png", dpi=180, bbox_inches="tight")
plt.close("all")

table7 = df7.drop(columns=["ShortLabel"])
print("\n=== Exp 7: 32 Gbps NRZ Eye Metrics (5 mm Coupled RDL) ===")
print(table7.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
table7.to_csv(RESULTS_DIR / "exp7_rdl_eye_summary.csv", index=False)

print(f"\nAll Module 05 figures and CSVs saved to: {RESULTS_DIR}")