from dataclasses import dataclass

import numpy as np


@dataclass
class BumpPadParams:
    l_bump_ph: float = 50.0
    c_die_ff: float = 10.0
    c_int_ff: float = 10.0
    r_bump_ohm: float = 0.0

def compute_bump_pad_properties(
    freq_hz: np.ndarray,
    p: BumpPadParams
):
    """计算 Micro-bump 串联阻抗与两侧 Pad 的并联导纳。"""

    omega = 2 * np.pi * freq_hz

    # Convert to SI units
    L_b = p.l_bump_ph * 1e-12
    C_d = p.c_die_ff * 1e-15
    C_i = p.c_int_ff * 1e-15
    R_b = p.r_bump_ohm

    # Series impedance
    Z_b = R_b + 1j * omega * L_b

    # Shunt admittances
    Y_d = 1j * omega * C_d
    Y_i = 1j * omega * C_i

    return Z_b, Y_d, Y_i

def build_transition_abcd(
    Z_b: np.ndarray,
    Y_d: np.ndarray,
    Y_i: np.ndarray
):
    """构建 TX 和 RX 的 ABCD 传递矩阵。"""

    n_freq = len(Z_b)

    # Initialize identity matrices
    T_b = np.zeros((n_freq, 2, 2), dtype=complex)

    T_b[:, 0, 0] = 1
    T_b[:, 1, 1] = 1

    T_Cd = T_b.copy()
    T_Ci = T_b.copy()

    # Series impedance: Micro-bump
    T_b[:, 0, 1] = Z_b

    # Shunt admittance: Die pad
    T_Cd[:, 1, 0] = Y_d

    # Shunt admittance: Interposer pad
    T_Ci[:, 1, 0] = Y_i

    # Cascade in physical order
    T_tx = T_Cd @ T_b @ T_Ci
    T_rx = T_Ci @ T_b @ T_Cd

    return T_tx, T_rx

def build_rdl_abcd(
    zc: np.ndarray,
    gamma: np.ndarray,
    length_mm: float
) -> np.ndarray:
    """构建分布式 RLGC 传输线的 ABCD 矩阵。"""

    # Convert length to meters
    length_m = length_mm * 1e-3

    # Electrical length (complex)
    u = gamma * length_m

    # Hyperbolic functions
    ch = np.cosh(u)
    sh = np.sinh(u)

    # Initialize ABCD matrix
    T_rdl = np.empty((len(u), 2, 2), dtype=complex)

    # Assign ABCD elements
    T_rdl[:, 0, 0] = ch
    T_rdl[:, 0, 1] = zc * sh
    T_rdl[:, 1, 0] = sh / zc
    T_rdl[:, 1, 1] = ch

    return T_rdl

def abcd_to_s(
    T: np.ndarray,
    z0: float = 50.0
) -> np.ndarray:
    """将 ABCD 矩阵转换为 S 参数矩阵，双端使用相同的正实参考阻抗。"""

    # Extract ABCD elements
    A = T[:, 0, 0]
    B = T[:, 0, 1]
    C = T[:, 1, 0]
    D = T[:, 1, 1]

    # Common denominator
    delta = A + B / z0 + C * z0 + D

    # Initialize S matrix
    S = np.empty_like(T, dtype=complex)

    # Calculate S-parameters
    S[:, 0, 0] = (A + B / z0 - C * z0 - D) / delta
    S[:, 0, 1] = 2 * (A * D - B * C) / delta
    S[:, 1, 0] = 2 / delta
    S[:, 1, 1] = (-A + B / z0 - C * z0 + D) / delta

    return S

def check_s_parameters(
    S: np.ndarray,
    tol: float = 1e-9
):
    """逐频点检查 S 参数的互易性与无源性。"""

    # Reciprocity check
    reciprocity_error = np.abs(S[:, 0, 1] - S[:, 1, 0])

    is_reciprocal = reciprocity_error <= tol

    # Passivity check
    singular_values = np.linalg.svd(S, compute_uv=False)

    sigma_max = singular_values[:, 0]

    is_passive = sigma_max <= 1 + tol

    return reciprocity_error, sigma_max, is_reciprocal, is_passive