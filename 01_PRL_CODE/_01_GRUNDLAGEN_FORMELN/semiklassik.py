"""Semiklassische Faktorisierung (Benjadi & Egger 2026, Eqs. 16-20, 26-27)."""
from __future__ import annotations

import math

from _01_GRUNDLAGEN_FORMELN.abgeleitete_groessen import AbgeleiteteGroessen, chi_stark, chi_schwach
from _05_INFRASTRUKTUR.konfiguration.config import AntriebsParameter, ModellParameter


def tau_z_thermisch(g: AbgeleiteteGroessen, temperatur: float) -> float:
    """Eq. (17): <tau_z>_ss = -tanh(omega_z / T); T = 0 -> -1."""
    if temperatur == 0.0:
        return -1.0
    return -math.tanh(g.omega_z / temperatur)


def a_semiklassisch_stark(m: ModellParameter, d: AntriebsParameter, g: AbgeleiteteGroessen) -> complex:
    """Eq. (18): <a>_ss = -i sqrt(kappa_in I0) / (-i kappa/2 + Delta_0 - chi_z <tau_z>)."""
    tz = tau_z_thermisch(g, m.temperatur)
    return -1j * math.sqrt(m.kappa_in * d.I0) / (-0.5j * m.kappa + g.Delta_0 - chi_stark(g) * tz)


def amplitude_semiklassisch_stark(m: ModellParameter, g: AbgeleiteteGroessen) -> complex:
    """Eq. (20): A = -i sqrt(kappa_in kappa_out) / (Delta_0 - i kappa/2 - chi_z <tau_z>)."""
    tz = tau_z_thermisch(g, m.temperatur)
    return -1j * math.sqrt(m.kappa_in * m.kappa_out) / (g.Delta_0 - 0.5j * m.kappa - chi_stark(g) * tz)


def amplitude_semiklassisch_schwach(m: ModellParameter, g: AbgeleiteteGroessen) -> complex:
    """Eq. (26), mit chi_z aus Eq. (22) (Vorzeichen +chi_z <tau_z> wie im Paper)."""
    tz = tau_z_thermisch(g, m.temperatur)
    chi = chi_schwach(g, m.omega0)
    return -1j * math.sqrt(m.kappa_in * m.kappa_out) / (g.Delta_0 - 0.5j * m.kappa + chi * tz)


def amplitude_exakt_schwach(m: ModellParameter, g: AbgeleiteteGroessen) -> complex:
    """Eq. (27): exakte lineare Antwort des dispersiven effektiven Modells (Eqs. 23-25), Referenz für Fig. 3(e).

    Aus den stationären Eqs. (24)/(25) für <a> und <a tau_z>:
      [[D, i chi], [i chi + gamma, D + gamma~]] (<a>, <a tau_z>)^T = F (1, s)^T,
      A = sqrt(kappa_in kappa_out) (D + gamma~ - i chi s) / (D (D + gamma~) - i chi (i chi + gamma)),
    D = kappa/2 + i Delta_0, s = <tau_z>_th, gamma~ = (2 n_th + 1) gamma = gamma coth(omega_z / T).
    Ergänzt 2026-11-20 nach externem Gutachten (F01): Fig. 3(e) Sp. 3/5 ist damit auf ~1e-5 reproduziert.
    """
    D = 0.5 * m.kappa + 1j * g.Delta_0
    s = tau_z_thermisch(g, m.temperatur)
    gt = m.gamma if m.temperatur == 0.0 else m.gamma / math.tanh(g.omega_z / m.temperatur)
    chi = chi_schwach(g, m.omega0)
    return (math.sqrt(m.kappa_in * m.kappa_out) * (D + gt - 1j * chi * s)
            / (D * (D + gt) - 1j * chi * (1j * chi + m.gamma)))
