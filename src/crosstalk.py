"""
PyPackageSI — Module 05: Coupled-Line Crosstalk & Eye Degradation
=================================================================
Even/Odd mode decomposition -> Single-mode ABCD-to-S -> 4-port S-matrix synthesis
-> Multi-port FFT/IFFT time-domain simulation & NRZ eye-diagram metrics.

Port convention (consistent with Formula Handbook Sheets 09–11):
    Port 1 (index 0): Line 1 Left  (TX1 / Aggressor Near-End)
    Port 2 (index 1): Line 1 Right (RX1 / Aggressor Far-End)
    Port 3 (index 2): Line 2 Left  (Victim Near-End / NEXT / RX2 in counter-dir)
    Port 4 (index 3): Line 2 Right (Victim Far-End  / FEXT / TX2 in counter-dir)
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np


@dataclass
class CoupledLineParams:
    """Per-unit-length physical parameters of a symmetric 2-conductor coupled line."""

    L: float              # Self inductance per unit length [H/m]
    C: float              # Self capacitance per unit length [F/m]
    k_L: float            # Inductive coupling coefficient Lm / L (0 <= k_L < 1)
    k_C: float            # Capacitive coupling coefficient Cm / C (0 <= k_C < 1)
    length: float         # Coupled length [m]
    R_dc: float = 0.0     # DC resistance per unit length [Ohm/m]
    R_skin: float = 0.0   # Skin-effect coeff [Ohm / (m * sqrt(Hz))], R(f)=R_dc+R_skin*sqrt(f)
    tan_d: float = 0.0    # Dielectric loss tangent (G_m(f) = 2*pi*f*C_m*tan_d)
    z0: float = 50.0      # Reference port impedance [Ohm]
    name: str = "Coupled Line"

    @property
    def Z_c(self) -> float:
        """Isolated lossless characteristic impedance sqrt(L/C) [Ohm]."""
        return float(np.sqrt(self.L / self.C))

    @property
    def v0(self) -> float:
        """Isolated lossless phase velocity 1/sqrt(L*C) [m/s]."""
        return float(1.0 / np.sqrt(self.L * self.C))

    @property
    def L_e(self) -> float:
        return self.L * (1.0 + self.k_L)

    @property
    def L_o(self) -> float:
        return self.L * (1.0 - self.k_L)

    @property
    def C_e(self) -> float:
        return self.C * (1.0 - self.k_C)

    @property
    def C_o(self) -> float:
        return self.C * (1.0 + self.k_C)

    @property
    def Z_ce_lossless(self) -> float:
        return float(np.sqrt(self.L_e / self.C_e))

    @property
    def Z_co_lossless(self) -> float:
        return float(np.sqrt(self.L_o / self.C_o))

    @property
    def v_pe_lossless(self) -> float:
        return float(1.0 / np.sqrt(self.L_e * self.C_e))

    @property
    def v_po_lossless(self) -> float:
        return float(1.0 / np.sqrt(self.L_o * self.C_o))


def make_microstrip_coupled(
    length: float = 0.05,
    z_c: float = 50.0,
    eps_eff: float = 3.2,
    k_L: float = 0.14,
    k_C: float = 0.06,
    lossy: bool = True,
    z0: float = 50.0,
) -> CoupledLineParams:
    """Create a representative inhomogeneous microstrip coupled pair (k_L > k_C)."""
    c0 = 2.99792458e8
    v0 = c0 / np.sqrt(eps_eff)
    L = z_c / v0
    C = 1.0 / (z_c * v0)
    return CoupledLineParams(
        L=L,
        C=C,
        k_L=k_L,
        k_C=k_C,
        length=length,
        R_dc=12.0 if lossy else 0.0,
        R_skin=1.8e-3 if lossy else 0.0,
        tan_d=0.008 if lossy else 0.0,
        z0=z0,
        name=f"Microstrip (k_L={k_L:.2f}, k_C={k_C:.2f})",
    )


def make_stripline_coupled(
    length: float = 0.05,
    z_c: float = 50.0,
    eps_r: float = 3.6,
    k: float = 0.10,
    lossy: bool = True,
    z0: float = 50.0,
) -> CoupledLineParams:
    """Create a representative homogeneous stripline coupled pair (k_L == k_C)."""
    c0 = 2.99792458e8
    v0 = c0 / np.sqrt(eps_r)
    L = z_c / v0
    C = 1.0 / (z_c * v0)
    return CoupledLineParams(
        L=L,
        C=C,
        k_L=k,
        k_C=k,
        length=length,
        R_dc=12.0 if lossy else 0.0,
        R_skin=1.8e-3 if lossy else 0.0,
        tan_d=0.008 if lossy else 0.0,
        z0=z0,
        name=f"Stripline (k_L=k_C={k:.2f})",
    )


def even_odd_modes(
    params: CoupledLineParams, freqs: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute complex characteristic impedance (Z_ce, Z_co) and propagation constant
    (gamma_e, gamma_o) across frequencies [Hz] (Handbook Sheet 10, §5.5).
    """
    f = np.asarray(freqs, dtype=np.float64)
    w = 2.0 * np.pi * f

    R_f = params.R_dc + params.R_skin * np.sqrt(np.maximum(f, 0.0))
    G_e = w * params.C_e * params.tan_d
    G_o = w * params.C_o * params.tan_d

    Z_e_ser = R_f + 1j * w * params.L_e
    Y_e_sh = G_e + 1j * w * params.C_e

    Z_o_ser = R_f + 1j * w * params.L_o
    Y_o_sh = G_o + 1j * w * params.C_o

    gamma_e = np.sqrt(Z_e_ser * Y_e_sh)
    gamma_o = np.sqrt(Z_o_ser * Y_o_sh)

    # Ensure positive real part for passive attenuation
    gamma_e = np.where(np.real(gamma_e) < 0, -gamma_e, gamma_e)
    gamma_o = np.where(np.real(gamma_o) < 0, -gamma_o, gamma_o)

    # Handle f == 0 cleanly without 0/0
    with np.errstate(divide="ignore", invalid="ignore"):
        Z_ce = np.sqrt(Z_e_ser / Y_e_sh)
        Z_co = np.sqrt(Z_o_ser / Y_o_sh)

    dc_mask = f == 0.0
    if np.any(dc_mask):
        Z_ce = np.where(dc_mask, params.Z_ce_lossless + 0j, Z_ce)
        Z_co = np.where(dc_mask, params.Z_co_lossless + 0j, Z_co)

    return Z_ce, gamma_e, Z_co, gamma_o


def single_mode_s_params(
    Z_cm: np.ndarray,
    gamma_m: np.ndarray,
    length: float,
    z0: float = 50.0,
    R_dc: float = 0.0,
    freqs: np.ndarray | None = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Convert a uniform single-mode line (Z_cm, gamma_m, length) to (S11m, S21m)
    using the numerically stable ABCD -> S transform (Handbook Sheet 10, §5.6).
    """
    u = gamma_m * length
    # Numerically stable form using exp(-u) and exp(-2u) to avoid cosh/sinh overflow
    e_m1 = np.exp(-u)
    e_m2 = np.exp(-2.0 * u)

    r_plus = Z_cm / z0 + z0 / Z_cm
    r_minus = Z_cm / z0 - z0 / Z_cm

    # Multiply numerator & denominator by 2*exp(-u):
    # Delta_scaled = 2*(1 + e^{-2u}) + r_plus*(1 - e^{-2u})
    denom = 2.0 * (1.0 + e_m2) + r_plus * (1.0 - e_m2)
    s11_m = (r_minus * (1.0 - e_m2)) / denom
    s21_m = (4.0 * e_m1) / denom

    # Exact DC series-resistance limit (T = [[1, R_tot], [0, 1]])
    if freqs is not None:
        dc_mask = np.asarray(freqs) == 0.0
        if np.any(dc_mask):
            R_tot = R_dc * length
            s11_dc = R_tot / (R_tot + 2.0 * z0)
            s21_dc = (2.0 * z0) / (R_tot + 2.0 * z0)
            s11_m = np.where(dc_mask, s11_dc + 0j, s11_m)
            s21_m = np.where(dc_mask, s21_dc + 0j, s21_m)

    return s11_m, s21_m


def coupled_line_s4p(params: CoupledLineParams, freqs: np.ndarray) -> np.ndarray:
    """
    Synthesize the full 4x4 symmetric S-parameter matrix S(f) of shape (N_f, 4, 4)
    from even and odd single-mode S-parameters (Handbook Sheet 10, §5.7).
    """
    f = np.asarray(freqs, dtype=np.float64)
    Z_ce, gamma_e, Z_co, gamma_o = even_odd_modes(params, f)

    s11e, s21e = single_mode_s_params(
        Z_ce, gamma_e, params.length, z0=params.z0, R_dc=params.R_dc, freqs=f
    )
    s11o, s21o = single_mode_s_params(
        Z_co, gamma_o, params.length, z0=params.z0, R_dc=params.R_dc, freqs=f
    )

    s11 = 0.5 * (s11e + s11o)
    s21 = 0.5 * (s21e + s21o)
    s31 = 0.5 * (s11e - s11o)  # NEXT
    s41 = 0.5 * (s21e - s21o)  # FEXT

    S = np.zeros((len(f), 4, 4), dtype=np.complex128)
    # Diagonal: reflection
    S[:, 0, 0] = S[:, 1, 1] = S[:, 2, 2] = S[:, 3, 3] = s11
    # Thru: (1<->2), (3<->4)
    S[:, 0, 1] = S[:, 1, 0] = S[:, 2, 3] = S[:, 3, 2] = s21
    # NEXT: (1<->3), (2<->4)
    S[:, 0, 2] = S[:, 2, 0] = S[:, 1, 3] = S[:, 3, 1] = s31
    # FEXT: (1<->4), (2<->3)
    S[:, 0, 3] = S[:, 3, 0] = S[:, 1, 2] = S[:, 2, 1] = s41

    return S


def verify_s4p_properties(S: np.ndarray) -> Dict[str, float]:
    """Verify reciprocity (S == S^T) and passivity (max singular value <= 1)."""
    reciprocity_err = float(np.max(np.abs(S - np.swapaxes(S, 1, 2))))
    sv_max = float(np.max(np.linalg.svd(S, compute_uv=False)))
    return {
        "reciprocity_max_err": reciprocity_err,
        "passivity_max_sv": sv_max,
        "is_reciprocal": float(reciprocity_err < 1e-12),
        "is_passive": float(sv_max <= 1.0 + 1e-10),
    }


def generate_nrz_waveform(
    bits: np.ndarray,
    bit_rate: float,
    sps: int = 32,
    tr_ui: float = 0.25,
    v_high: float = 1.0,
    v_low: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate a band-limited NRZ waveform with Gaussian 20%-80% (or ~10%-90%) rise time.

    Parameters
    ----------
    bits : 1D array of {0, 1}
    bit_rate : Data rate [bps]
    sps : Samples per UI (symbol)
    tr_ui : 10%-90% rise time expressed as a fraction of UI
    """
    bits = np.asarray(bits, dtype=np.float64)
    ui = 1.0 / bit_rate
    dt = ui / sps
    n_samples = len(bits) * sps
    t = np.arange(n_samples) * dt

    ideal = np.repeat(v_low + (v_high - v_low) * bits, sps)

    if tr_ui <= 0.0:
        return t, ideal

    # Gaussian kernel whose step response has 10%-90% rise time = tr_ui * UI
    # For Gaussian step (erf), t_10_90 = 2.5631 * sigma
    sigma_samples = (tr_ui * sps) / 2.5631
    half_w = max(1, int(np.ceil(4.5 * sigma_samples)))
    k_idx = np.arange(-half_w, half_w + 1)
    kernel = np.exp(-0.5 * (k_idx / sigma_samples) ** 2)
    kernel /= np.sum(kernel)

    # Edge-padded convolution to avoid startup wrap-around artifacts
    padded = np.pad(ideal, half_w, mode="edge")
    wave = np.convolve(padded, kernel, mode="valid")
    return t, wave


def simulate_4port_time_domain(
    params: CoupledLineParams,
    a_ports: np.ndarray,
    dt: float,
) -> np.ndarray:
    """
    Simulate arbitrary 4-port time-domain excitation via b(f) = S(f) @ a(f)
    using zero-padded FFT/IFFT to avoid circular wrap-around.

    Parameters
    ----------
    params : CoupledLineParams
    a_ports : ndarray of shape (4, N)
        Incident voltage waves at [Port 1, Port 2, Port 3, Port 4].
    dt : float
        Time step [s].

    Returns
    -------
    b_ports : ndarray of shape (4, N)
        Outgoing voltage waves at [Port 1, Port 2, Port 3, Port 4].
    """
    a_ports = np.asarray(a_ports, dtype=np.float64)
    assert a_ports.ndim == 2 and a_ports.shape[0] == 4, "a_ports must have shape (4, N)"
    n = a_ports.shape[1]

    # Zero-pad by >= 4x propagation delay (rounded to next power of 2)
    td = params.length / params.v0
    pad_samples = max(int(np.ceil(6.0 * td / dt)), 256)
    n_fft = 1 << int(np.ceil(np.log2(n + pad_samples)))

    freqs = np.fft.rfftfreq(n_fft, d=dt)
    S = coupled_line_s4p(params, freqs)  # (N_f, 4, 4)

    A = np.fft.rfft(a_ports, n=n_fft, axis=1)  # (4, N_f)
    # B[p, k] = sum_q S[k, p, q] * A[q, k]
    B = np.einsum("kpq,qk->pk", S, A)
    b_full = np.fft.irfft(B, n=n_fft, axis=1)

    return b_full[:, :n]


def measure_eye_metrics(
    rx_wave: np.ndarray,
    sps: int,
    bit_rate: float,
    skip_ui: int = 30,
) -> Dict[str, float]:
    """
    Fold a received NRZ waveform into a 1-UI eye diagram and extract:
    - eye_height [V]
    - eye_width_ui [UI]
    - eye_width_ps [ps]
    - jitter_pp_ps [ps]
    - optimal_sample_idx [sample offset within 1 UI]
    """
    ui_ps = 1e12 / bit_rate
    wave = np.asarray(rx_wave, dtype=np.float64)
    n_ui = len(wave) // sps
    start_ui = min(skip_ui, max(0, n_ui // 4))
    end_ui = max(start_ui + 10, n_ui - 10)
    traces = wave[start_ui * sps : end_ui * sps].reshape(-1, sps)

    v_mid = 0.5 * (np.percentile(traces, 98) + np.percentile(traces, 2))

    # Find optimal vertical sampling phase (maximizes min_1 - max_0)
    heights = np.zeros(sps)
    for k in range(sps):
        col = traces[:, k]
        ones = col[col >= v_mid]
        zeros = col[col < v_mid]
        if len(ones) > 0 and len(zeros) > 0:
            heights[k] = np.min(ones) - np.max(zeros)
        else:
            heights[k] = -1.0

    best_idx = int(np.argmax(heights))
    eye_height = float(max(0.0, heights[best_idx]))

    # Re-center traces so best_idx sits at sps // 2 for clean horizontal eye-width / jitter
    shift = (sps // 2) - best_idx
    centered = np.roll(traces, shift, axis=1)

    # Horizontal opening at v_mid: find crossing times on left half and right half
    # Using consecutive samples around the center
    open_mask = np.zeros(sps, dtype=bool)
    for k in range(sps):
        col = centered[:, k]
        ones = col[col >= v_mid]
        zeros = col[col < v_mid]
        if len(ones) > 0 and len(zeros) > 0 and (np.min(ones) > v_mid and np.max(zeros) < v_mid):
            # Check vertical margin > 2% of swing
            if (np.min(ones) - np.max(zeros)) > 0.02 * (np.max(traces) - np.min(traces)):
                open_mask[k] = True

    # Contiguous open region around center (sps // 2)
    center = sps // 2
    if not open_mask[center]:
        eye_width_ui = 0.0
    else:
        left = center
        while left > 0 and open_mask[left - 1]:
            left -= 1
        right = center
        while right < sps - 1 and open_mask[right + 1]:
            right += 1
        eye_width_ui = float((right - left + 1) / sps)

    eye_width_ps = eye_width_ui * ui_ps
    jitter_pp_ps = max(0.0, (1.0 - eye_width_ui) * ui_ps)

    return {
        "eye_height_v": eye_height,
        "eye_width_ui": eye_width_ui,
        "eye_width_ps": eye_width_ps,
        "jitter_pp_ps": jitter_pp_ps,
        "v_mid_v": float(v_mid),
        "best_sample_idx": float(best_idx),
    }