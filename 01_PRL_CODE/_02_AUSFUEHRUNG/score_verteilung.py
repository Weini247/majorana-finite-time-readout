"""Fehlerrate linearer Decoder ohne Monte Carlo (Etappe 7, EXP-N1).

Für einen Boxcar-Score Y_T = int_0^T dY gilt für Homodynmessung mit Einheitsrauschen (Itô, dY = <c+c^dag> dt + dW):
    phi_h(k) = E[exp(i k Y_T) | h] = Tr{ exp[(L + i k C - k^2/2) T] rho_h(0) },   C rho = c rho + rho c^dag,
mit dem unbedingten Generator L (alle Lindblad-Kanäle einschließlich des beobachteten c). Mit Paritätswechseln
(ADR-0006, U = 1) ist L blockweise [[L_+ - G, G], [G, L_- - G]], C blockdiagonal, die Spur summiert beide Sektoren.
Die Verteilungsfunktion folgt aus der Gil-Pelaez-Inversion
    F_h(s) = 1/2 - (1/pi) int_0^inf Im[exp(-i k s) phi_h(k)] / k dk,
die Fehlerrate aus der besten Schwelle von R(s) = [F_+(s) + 1 - F_-(s)] / 2 (Plus-Klasse oben).

Unabhängig vom Trajektorien-Code: eigener Generator (zeilenweise Vektorisierung), keine Rouchon-Schritte, keine Records.
Referenz: G. T. Landi et al., PRX Quantum 5, 020201 (2024) (Zählstatistik für Homodyn).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.linalg as sla

from _02_AUSFUEHRUNG.homodyn_trajektorien import Messkanal


def _generator(kanal: Messkanal) -> tuple[np.ndarray, np.ndarray, int]:
    """L und C als d^2 x d^2-Matrizen, zeilenweise Vektorisierung vec(X rho Y) = (X ⊗ Y^T) vec(rho)."""
    H = kanal.H.full(); c = kanal.beobachtet.full(); Ls = [L.full() for L in kanal.unbeobachtet] + [c]
    d = H.shape[0]
    I = np.eye(d, dtype=complex)
    L = -1j * (np.kron(H, I) - np.kron(I, H.T))
    for Lk in Ls:
        LdL = Lk.conj().T @ Lk
        L += np.kron(Lk, Lk.conj()) - 0.5 * (np.kron(LdL, I) + np.kron(I, LdL.T))
    C = np.kron(c, I) + np.kron(I, c.conj())
    return L, C, d


@dataclass(frozen=True)
class Rauschdichte:
    mittel: float     # stationärer Mittelwert <c + c^dag> des Messstroms
    D: float          # Rauschdichte: lim Var(Y_T) / T
    K: float          # Konstante: Var(Y_T) = D T - K + O(exp(-T / tau_c))


def rauschdichte(kanal: Messkanal) -> Rauschdichte:
    """Stationäre Rauschdichte des Homodynstroms I = <x> + Rauschen (Quanten-Regression, ohne Paritätswechsel).

    Zweizeitkorrelation <I(t) I(t')> = delta(t - t') + Tr[C e^{L|t-t'|} (C - m) rho_ss] (normal geordnet), also
    D = 1 + 2 Tr[C (-L)^{-1} b] und K = 2 Tr[C L^{-2} b] mit b = (C - m) rho_ss (spurfrei).
    """
    L, C, d = _generator(kanal)
    spur = np.eye(d).ravel()
    A = np.vstack([L, spur[None, :]])
    rhs = np.zeros(d * d + 1, complex); rhs[-1] = 1.0
    r = np.linalg.lstsq(A, rhs, rcond=None)[0]
    m = spur @ C @ r
    b = C @ r - m * r
    y = np.linalg.lstsq(A, np.concatenate([-b, [0.0]]), rcond=None)[0]       # L y = -b,  y = (-L)^{-1} b
    z = np.linalg.lstsq(A, np.concatenate([-y, [0.0]]), rcond=None)[0]       # L z = -y,  z = L^{-2} b
    return Rauschdichte(mittel=float(np.real(m)), D=float(1.0 + 2.0 * np.real(spur @ C @ y)),
                        K=float(2.0 * np.real(spur @ C @ z)))


def _stationaer(L: np.ndarray, spur: np.ndarray) -> np.ndarray:
    n = L.shape[0]
    rhs = np.zeros(n + 1, complex); rhs[-1] = 1.0
    return np.linalg.lstsq(np.vstack([L, spur[None, :]]), rhs, rcond=None)[0]


def wechsel_flaeche(kanal_von: Messkanal, kanal_nach: Messkanal) -> float:
    """Zusätzliche Signalfläche nach einem Paritätswechsel von 'von' nach 'nach' im stationären Zustand:
    A = int_0^inf (<x>(t) - <x>_nach,ss) dt = Tr[C (-L_nach)^{-1} (rho_von,ss - rho_nach,ss)].
    Der Zustand wird beim Wechsel unverändert übernommen (Blockgenerator mit Einheitsmatrix, ADR-0006)."""
    Lv, _, d = _generator(kanal_von)
    Ln, Cn, _ = _generator(kanal_nach)
    spur = np.eye(d).ravel()
    diff = _stationaer(Lv, spur) - _stationaer(Ln, spur)
    A = np.vstack([Ln, spur[None, :]])
    y = np.linalg.lstsq(A, np.concatenate([-diff, [0.0]]), rcond=None)[0]       # L y = -diff
    return float(np.real(spur @ Cn @ y))


def varianz_verlauf(kanal: Messkanal, zeiten: np.ndarray) -> np.ndarray:
    """Var(Y_t) des Boxcar-Scores bei fester Parität ab rho0 auf einem äquidistanten Zeitgitter (zeiten[0] = 0),
    aus log phi bei kleinem k (zweite Differenz), exakt bis O(k^2)."""
    L, C, d = _generator(kanal)
    dt = float(zeiten[1] - zeiten[0])
    h = 1e-3 / np.sqrt(max(float(zeiten[-1]), 1.0))
    v0 = kanal.rho0.full().ravel().astype(complex)
    spur = np.eye(d).ravel()
    E = np.eye(L.shape[0])
    P = {kk: sla.expm((L + 1j * kk * C - 0.5 * kk * kk * E) * dt) for kk in (h, 2 * h)}
    v = {kk: v0.copy() for kk in P}
    var = np.zeros(zeiten.size)
    for i in range(1, zeiten.size):
        for kk in P:
            v[kk] = P[kk] @ v[kk]
        l1, l2 = np.log(spur @ v[h]), np.log(spur @ v[2 * h])
        var[i] = float(np.real(2 * l1 - l2) / (h * h))
    return var


@dataclass(frozen=True)
class ZweiParitaeten:
    L: np.ndarray            # (2 d^2)^2, Blöcke [+, -]
    C: np.ndarray
    rho0: dict               # z -> Startvektor (2 d^2)
    spur: np.ndarray         # Spurfunktional (2 d^2)


def baue_modell(kanal_plus: Messkanal, kanal_minus: Messkanal, gamma_qp: float) -> ZweiParitaeten:
    Lp, Cp, d = _generator(kanal_plus)
    Lm, Cm, _ = _generator(kanal_minus)
    if np.max(np.abs(Cp - Cm)) > 1e-14:
        raise ValueError("beide Paritäten müssen denselben Messkanal haben")
    n = d * d
    E = np.eye(n)
    L = np.block([[Lp - gamma_qp * E, gamma_qp * E], [gamma_qp * E, Lm - gamma_qp * E]])
    C = np.block([[Cp, np.zeros((n, n))], [np.zeros((n, n)), Cm]])
    spur1 = np.eye(d).ravel()
    spur = np.concatenate([spur1, spur1])
    r_p = np.concatenate([kanal_plus.rho0.full().ravel(), np.zeros(n)])
    r_m = np.concatenate([np.zeros(n), kanal_minus.rho0.full().ravel()])
    return ZweiParitaeten(L=L, C=C, rho0={1: r_p, -1: r_m}, spur=spur)


def charakteristische_funktion(m: ZweiParitaeten, k: np.ndarray, T_werte) -> dict:
    """phi_z(k, T) für alle k und aufsteigende T: dict z -> (len(T_werte), len(k)) complex.

    Je k wird der Propagator für jede vorkommende Schrittweite nur einmal berechnet (Schlüssel auf 1e-9 gerundet;
    ein äquidistantes T-Gitter kostet so eine Matrixexponentielle je k)."""
    T_werte = list(T_werte)
    aus = {z: np.zeros((len(T_werte), k.size), complex) for z in (1, -1)}
    for j, kk in enumerate(k):
        G = m.L + 1j * kk * m.C - 0.5 * kk * kk * np.eye(m.L.shape[0])
        v = {z: m.rho0[z].astype(complex) for z in (1, -1)}
        t_alt = 0.0
        propagatoren: dict[float, np.ndarray] = {}
        for i, T in enumerate(T_werte):
            schritt = round(float(T - t_alt), 9)
            P = propagatoren.get(schritt)
            if P is None:
                P = propagatoren[schritt] = sla.expm(G * (T - t_alt))
            for z in (1, -1):
                v[z] = P @ v[z]
                aus[z][i, j] = m.spur @ v[z]
            t_alt = T
    return aus


def verteilungsfunktion(phi: np.ndarray, k: np.ndarray, dk: float, s: np.ndarray) -> np.ndarray:
    """Gil-Pelaez mit Mittelpunktsregel; k sind die Intervallmitten (k > 0). In Blöcken über s (Speicher)."""
    aus = np.empty(s.size)
    for a in range(0, s.size, 512):
        sb = s[a:a + 512]
        integrand = np.imag(np.exp(-1j * np.outer(sb, k)) * phi[None, :]) / k[None, :]
        aus[a:a + 512] = 0.5 - integrand.sum(axis=1) * dk / np.pi
    return aus


@dataclass(frozen=True)
class BoxcarErgebnis:
    T: float
    p_err: float
    schwelle: float
    mittel: dict
    std: dict


def boxcar_fehlerrate(m: ZweiParitaeten, T_werte, *, n_k: int = 400, k_sigma: float = 9.0, n_s: int = 4001
                      ) -> list[BoxcarErgebnis]:
    """Minimale Boxcar-Fehlerrate je T (Schwelle optimal; Richtung aus den Klassenmitteln wie im Decoder).

    k-Gitter in normierten Einheiten: k = kappa / sqrt(T), kappa in (0, k_sigma] mit n_k Mittelpunkten.
    """
    erg = []
    for T in T_werte:
        dkap = k_sigma / n_k
        kap = (np.arange(n_k) + 0.5) * dkap
        k = kap / np.sqrt(T)
        phi = charakteristische_funktion(m, k, [T])
        # Momente aus kleinem k (für Schwellenbereich und Kontrolle)
        mittel, std = {}, {}
        for z in (1, -1):
            h = 1e-3 / np.sqrt(T)
            pk = charakteristische_funktion(m, np.array([h, 2 * h]), [T])[z][0]
            l1, l2 = np.log(pk[0]), np.log(pk[1])
            # log phi = i mu k - sigma^2 k^2 / 2 + O(k^3): aus zwei Punkten
            mu = np.imag(4 * l1 - l2) / (2 * h)          # Im: mu h (+O(h^3)) bzw. 2 mu h
            var = np.real(2 * l1 - l2) / (h * h)         # Re: -s^2 h^2/2 bzw. -2 s^2 h^2  =>  2 l1 - l2 = s^2 h^2
            mittel[z], std[z] = float(mu), float(np.sqrt(max(var, 0.0)))
        plus_oben = mittel[1] >= mittel[-1]                # wie decoder.kalibriere_schwelle
        lo = min(mittel[1] - 2 * std[1], mittel[-1] - 2 * std[-1])
        hi = max(mittel[1] + 2 * std[1], mittel[-1] + 2 * std[-1])
        s = np.linspace(lo, hi, n_s)
        F = {z: verteilungsfunktion(phi[z][0], k, dkap / np.sqrt(T), s) for z in (1, -1)}
        R = 0.5 * (F[1] + 1.0 - F[-1]) if plus_oben else 0.5 * (1.0 - F[1] + F[-1])
        i = int(np.argmin(R))
        erg.append(BoxcarErgebnis(T=float(T), p_err=float(R[i]), schwelle=float(s[i]), mittel=mittel, std=std))
    return erg


def _momente(phi_h: complex, phi_2h: complex, h: float) -> tuple[float, float]:
    """Mittel und Standardabweichung aus log phi bei k = h und 2h (wie in boxcar_fehlerrate)."""
    l1, l2 = np.log(phi_h), np.log(phi_2h)
    mu = np.imag(4 * l1 - l2) / (2 * h)
    var = np.real(2 * l1 - l2) / (h * h)
    return float(mu), float(np.sqrt(max(var, 0.0)))


def boxcar_fehlerrate_gitter(m: ZweiParitaeten, T_werte, *, n_k_basis: int = 400, k_sigma: float = 9.0,
                             n_s: int = 4001) -> list[BoxcarErgebnis]:
    """Wie boxcar_fehlerrate, aber ein gemeinsames k-Gitter für alle T (EXP-N1-Karten).

    Gitter: Schrittweite dk = k_sigma / (n_k_basis sqrt(T_max)), Bereich bis k_sigma / sqrt(T_min). In normierten
    Einheiten kappa = k sqrt(T) ist das für jedes T mindestens so fein und so weit wie boxcar_fehlerrate mit
    n_k = n_k_basis. Momente aus k = h, 2h mit h = 1e-3 / sqrt(T_max)."""
    T_werte = sorted(float(T) for T in T_werte)
    T_min, T_max = T_werte[0], T_werte[-1]
    dk = k_sigma / (n_k_basis * np.sqrt(T_max))
    n_k = int(np.ceil(k_sigma / np.sqrt(T_min) / dk))
    k = (np.arange(n_k) + 0.5) * dk
    h = 1e-3 / np.sqrt(T_max)
    phi = charakteristische_funktion(m, np.concatenate([[h, 2 * h], k]), T_werte)
    erg = []
    for i, T in enumerate(T_werte):
        mittel, std = {}, {}
        for z in (1, -1):
            mittel[z], std[z] = _momente(phi[z][i, 0], phi[z][i, 1], h)
        plus_oben = mittel[1] >= mittel[-1]
        lo = min(mittel[1] - 2 * std[1], mittel[-1] - 2 * std[-1])
        hi = max(mittel[1] + 2 * std[1], mittel[-1] + 2 * std[-1])
        s = np.linspace(lo, hi, n_s)
        F = {z: verteilungsfunktion(phi[z][i, 2:], k, dk, s) for z in (1, -1)}
        R = 0.5 * (F[1] + 1.0 - F[-1]) if plus_oben else 0.5 * (1.0 - F[1] + F[-1])
        j = int(np.argmin(R))
        erg.append(BoxcarErgebnis(T=T, p_err=float(R[j]), schwelle=float(s[j]), mittel=mittel, std=std))
    return erg
