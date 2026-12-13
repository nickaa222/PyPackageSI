from dataclasses import dataclass
import numpy as np
import skrf as rf


@dataclass
class RLGCParams:
    name: str
    r_per_mm: float      # 单位长度串联电阻 (Ohm/mm)
    l_per_mm: float      # 单位长度串联电感 (nH/mm)
    c_per_mm: float      # 单位长度并联电容 (pF/mm)
    tan_d: float = 0.0   # 介质损耗角正切 Df
    g_dc_per_mm: float = 0.0  # 直流衬底漏电导 (S/mm)


def compute_rlgc_properties(freq_hz: np.ndarray, p: RLGCParams):
    """计算传输线的特征阻抗 Zc(f)、传播常数 gamma(f) 以及 LC/RC 转折频率。"""
    omega = 2 * np.pi * freq_hz
    R = p.r_per_mm * 1e3             # Ohm/m
    L = p.l_per_mm * 1e-9 * 1e3      # H/m
    C = p.c_per_mm * 1e-12 * 1e3     # F/m
    G = omega * C * p.tan_d + p.g_dc_per_mm * 1e3  # S/m

    Z_series = R + 1j * omega * L
    Y_shunt = G + 1j * omega * C

    gamma = np.sqrt(Z_series * Y_shunt)
    zc = np.sqrt(Z_series / Y_shunt)
    f_cross = R / (2 * np.pi * L) if R > 0 else 0.0  # R = wL 转折频率 (Hz)
    return zc, gamma, f_cross


def build_rlgc_network(freq: rf.Frequency, p: RLGCParams, length_mm: float) -> rf.Network:
    """将 RLGC 参数转为 50 Ohm 端口参考的 2-port scikit-rf Network。"""
    zc, gamma, _ = compute_rlgc_properties(freq.f, p)
    media = rf.media.DefinedGammaZ0(frequency=freq, z0_port=50.0, z0=zc, gamma=gamma)
    return media.line(d=length_mm, unit="mm", name=p.name)