"""Fehlerrate linearer Decoder im reduzierten Telegrafenmodell ohne Monte Carlo (Etappe 7).

Reduziertes Modell auf dem Bin-Raster h (wie die gespeicherten Records, Filterbin 0.4):
  * Parität s_j je Bin j = 1..J, Markovkette mit Kippwahrscheinlichkeit p = (1 - exp(-2 Gamma h)) / 2 je Bin
    (ADR-0006, gleiche Formel wie Simulator und Filter). s_1 = Startparität.
  * Binzuwachs dY_j = mu_{s_j}(t_j) h + sqrt(D_{s_j}(t_j) h) xi_j + A_{s_{j-1} -> s_j} 1{Wechsel vor Bin j},
    xi_j ~ N(0, 1) unabhängig.
      - mu_z(t): quantenmechanischer Mittelwert-Record bei fester Parität (mit Einschwingen).
      - D_z(t): Rauschdichte des Messstroms bei fester Parität, d Var(Y_t)/dt aus der exakten Varianz
        (Homodyn-Einheitsrauschen plus Systemfluktuationen, im Einschwingen zeitabhängig, danach stationär).
      - A_{s -> s'}: zusätzliche Signalfläche der Resonator-/Doppelpunkt-Relaxation nach einem Wechsel
        (score_verteilung.wechsel_flaeche), als Impuls im ersten Bin nach dem Wechsel.
    Näherungen: Systemfluktuationen weiß auf dem Bin-Raster; Relaxation nach Wechseln als Impuls (gültig für
    Wechselabstände >> Relaxationszeit und langsam veränderliche Gewichte); Rauschdichte nach einem Wechsel wie
    bei fester Parität zur selben Zeit.
  * Score Y_J = sum_j w_j dY_j (Boxcar: w = 1).
Charakteristische Funktion über die Vorwärtsrekursion u_j(s) = E[exp(i k Y_j) 1{s_j = s}]:
  u_j(s) = [sum_s' P_{s's} exp(i k w_j A_{s' -> s} 1{s' != s}) u_{j-1}(s')] * exp(i k w_j mu_s h - k^2 w_j^2 D_s h / 2).
Verteilungsfunktion per Gil-Pelaez wie in score_verteilung.py, Fehlerrate an der besten Schwelle.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class TelegrafModell:
    h: float                      # Binbreite
    mu: dict                      # z -> (J,) mittlerer Pegel je Bin
    gamma: np.ndarray             # (J,) Wechselrate je Bin
    rausch: dict | None = None    # z -> Rauschdichte, Skalar oder (J,); Standard 1 (reines Homodynrauschen)
    sprung: dict | None = None    # (s, s') -> Signalfläche A nach Wechsel s -> s'; Standard 0

    @property
    def J(self) -> int:
        return int(self.mu[1].size)

    def p_kipp(self) -> np.ndarray:
        return -0.5 * np.expm1(-2.0 * self.gamma * self.h)

    def D(self, z: int) -> np.ndarray:
        if self.rausch is None:
            return np.ones(self.J)
        return np.broadcast_to(np.asarray(self.rausch[z], dtype=float), (self.J,))

    def A(self, s: int, t: int) -> float:
        return 0.0 if self.sprung is None else float(self.sprung[(s, t)])


@dataclass(frozen=True)
class Ergebnis:
    T: float
    p_err: float
    schwelle: float
    mittel: dict


def _besetzung(m: TelegrafModell, start: int) -> np.ndarray:
    """q_j = P(s_j = start | s_1 = start), j = 1..J."""
    f = 1.0 - 2.0 * m.p_kipp()
    prod = np.concatenate([[1.0], np.cumprod(f[1:])])
    return 0.5 * (1.0 + prod)


def erwarteter_zuwachs(m: TelegrafModell, start: int) -> np.ndarray:
    """E[dY_j | start] / h je Bin, einschließlich der Wechselflächen."""
    q = _besetzung(m, start)
    p = m.p_kipp()
    zw = q * m.mu[start] + (1.0 - q) * m.mu[-start]
    q_vor = np.concatenate([[1.0], q[:-1]])
    impuls = p * (q_vor * m.A(start, -start) + (1.0 - q_vor) * m.A(-start, start))
    impuls[0] = 0.0
    return zw + impuls / m.h


def mittelwert_score(m: TelegrafModell, w: np.ndarray, start: int) -> np.ndarray:
    """E[Y_j | start] für alle j (kumulativ)."""
    return np.cumsum(w * erwarteter_zuwachs(m, start) * m.h)


def mf_gewichte(m: TelegrafModell) -> np.ndarray:
    """Matched-Filter-Gewichte im reduzierten Modell: w_j = E[dY_j | +] - E[dY_j | -] (je Zeiteinheit)."""
    return erwarteter_zuwachs(m, 1) - erwarteter_zuwachs(m, -1)


def _phi(m: TelegrafModell, w: np.ndarray, k: np.ndarray, checks: list[int]) -> dict:
    """phi_z(k) an den Checkpunkten (Binanzahlen). k: (n_T, n_k), Zeile i gehört zu checks[i]. -> z -> (n_T, n_k)."""
    p = m.p_kipp()
    D = {s: m.D(s) for s in (1, -1)}
    A_pm, A_mp = m.A(1, -1), m.A(-1, 1)
    ziel = {c: i for i, c in enumerate(checks)}
    k2 = k * k
    aus = {}
    for z in (1, -1):
        u = {s: (1.0 if s == z else 0.0) * np.ones_like(k, dtype=complex) for s in (1, -1)}
        res = np.zeros_like(k, dtype=complex)
        for j in range(max(checks)):
            if j > 0:
                pj = p[j]
                ph_pm = np.exp(1j * k * (w[j] * A_pm)) if A_pm else 1.0
                ph_mp = np.exp(1j * k * (w[j] * A_mp)) if A_mp else 1.0
                u = {1: (1 - pj) * u[1] + pj * ph_mp * u[-1], -1: pj * ph_pm * u[1] + (1 - pj) * u[-1]}
            for s in (1, -1):
                u[s] = u[s] * np.exp(1j * k * (w[j] * m.mu[s][j] * m.h) - 0.5 * k2 * (w[j] * w[j] * m.h * D[s][j]))
            if (j + 1) in ziel:
                i = ziel[j + 1]
                res[i] = u[1][i] + u[-1][i]
        aus[z] = res
    return aus


def fehlerraten(m: TelegrafModell, w: np.ndarray, T_werte, *, n_k: int = 400, k_sigma: float = 9.0,
                n_s: int = 4001) -> list[Ergebnis]:
    """Minimale Fehlerrate (optimale Schwelle, Richtung aus den Klassenmitteln) je T für Score sum w dY."""
    w = np.asarray(w, dtype=float)
    checks = [int(round(T / m.h)) for T in T_werte]
    if max(checks) > m.J or min(checks) < 1:
        raise ValueError("T außerhalb des Modellrasters")
    Dmax = np.maximum(m.D(1), m.D(-1))
    sig = np.sqrt(np.cumsum(w * w * Dmax) * m.h)              # Rauschstandardabweichung von Y_j (obere Hülle)
    dkap = k_sigma / n_k
    kap = (np.arange(n_k) + 0.5) * dkap
    k = np.array([kap / sig[c - 1] for c in checks])
    phi = _phi(m, w, k, checks)
    mw = {z: mittelwert_score(m, w, z) for z in (1, -1)}
    A_max = max(abs(m.A(1, -1)), abs(m.A(-1, 1)))
    erg = []
    for i, (T, c) in enumerate(zip(T_werte, checks)):
        mz = {z: float(mw[z][c - 1]) for z in (1, -1)}
        unten = np.minimum(w[:c] * m.mu[1][:c], w[:c] * m.mu[-1][:c]).sum() * m.h
        oben = np.maximum(w[:c] * m.mu[1][:c], w[:c] * m.mu[-1][:c]).sum() * m.h
        rand = 8 * sig[c - 1] + 4 * A_max * float(np.max(np.abs(w[:c])))
        s = np.linspace(unten - rand, oben + rand, n_s)
        dk = dkap / sig[c - 1]
        F = {}
        for z in (1, -1):
            integrand = np.imag(np.exp(-1j * np.outer(s, k[i])) * phi[z][i][None, :]) / k[i][None, :]
            F[z] = 0.5 - integrand.sum(axis=1) * dk / math.pi
        plus_oben = mz[1] >= mz[-1]
        R = 0.5 * (F[1] + 1.0 - F[-1]) if plus_oben else 0.5 * (1.0 - F[1] + F[-1])
        j = int(np.argmin(R))
        erg.append(Ergebnis(T=float(T), p_err=float(R[j]), schwelle=float(s[j]), mittel=mz))
    return erg


def simuliere(m: TelegrafModell, w: np.ndarray, start: int, n: int, T_werte, rng: np.random.Generator,
              block: int = 20000) -> np.ndarray:
    """Direkte Monte-Carlo-Simulation desselben reduzierten Modells (unabhängiger Prüfpfad). -> (n, len(T))."""
    checks = [int(round(T / m.h)) for T in T_werte]
    J = max(checks)
    p = m.p_kipp()[:J]
    sd = {s: np.sqrt(m.h * m.D(s)[:J]) for s in (1, -1)}
    aus = []
    for a in range(0, n, block):
        nb = min(block, n - a)
        kipp = rng.random((nb, J)) < p[None, :]
        kipp[:, 0] = False
        s = start * np.where(np.cumsum(kipp, axis=1) % 2 == 0, 1, -1)
        mu = np.where(s == 1, m.mu[1][None, :J], m.mu[-1][None, :J])
        dY = mu * m.h + np.where(s == 1, sd[1][None, :], sd[-1][None, :]) * rng.standard_normal((nb, J))
        if m.sprung is not None:
            dY = dY + kipp * np.where(s == 1, m.A(-1, 1), m.A(1, -1))      # Wechsel nach s: Fläche A_{-s -> s}
        Y = np.cumsum(dY * w[None, :J], axis=1)
        aus.append(Y[:, [c - 1 for c in checks]])
    return np.concatenate(aus)
