"""VAL14 — Filter der aktuellen Parität (Bayes_End, EXP-D1, Etappe 7).

Vorab registrierte Orakel (EXP-D1_Endparitaet.md):
  * Exakte Vorwärtssumme: klassisches Zwei-Zustands-HMM mit Gauß-Emissionen, 3–6 Bins, alle Sektorpfade explizit
    summiert. Bayes_End muss das Posterior auf < 1e-10 treffen; geprüft wird damit auch die Mischreihenfolge
    (messen, dann kippen, wie die Simulation).
  * Gamma = 0: Bayes_End gleich dem Anfangsparitäts-Filter.
  * eta = 0: Posterior gleich dem Markov-Prior.
"""
from __future__ import annotations

import itertools
import math
import unittest

import numpy as np
import qutip as qt

from _02_AUSFUEHRUNG.homodyn_trajektorien import Messkanal, _sparse_superoperatoren
from _02_AUSFUEHRUNG.paritaetswechsel import (_endparitaet_block, endparitaet_log_odds,
                                              log_likelihood_quotient_mit_wechsel, trajektorien_mit_wechsel)

ORAKEL_ABS = 1.0e-10
GLEICH_REL = 1.0e-10
PRIOR_ABS = 1.0e-12
CHI, KAPPA, E, CUTOFF = 0.1, 0.2, 0.14, 10


def _klassisch(mu: float) -> Messkanal:
    """Eindimensionaler Kanal: <x> = mu fest, Messrauschen Einheitsdichte -> Gauß-Emission N(mu dt, dt)."""
    return Messkanal(H=qt.Qobj([[0.0]]), unbeobachtet=(), beobachtet=qt.Qobj([[0.5 * mu]]), rho0=qt.Qobj([[1.0]]))


def _resonator(s: int, eta: float) -> Messkanal:
    a = qt.destroy(CUTOFF)
    H = s * CHI * a.dag() * a + 1j * E * (a.dag() - a)
    return Messkanal(H=H, unbeobachtet=(math.sqrt((1 - eta) * KAPPA) * a,),
                     beobachtet=math.sqrt(eta * KAPPA) * np.exp(-1j * math.pi / 2) * a, rho0=qt.fock_dm(CUTOFF, 0))


def _orakel(dY: np.ndarray, mu: dict, dt: float, p: float, prior_plus: float) -> float:
    """ln P(z_n = + | Y) / P(z_n = - | Y) durch Summe über alle Pfade z_0 .. z_n (Emission mit z_{k-1}, dann Übergang)."""
    n = dY.size
    gewicht = {1: 0.0, -1: 0.0}
    for pfad in itertools.product((1, -1), repeat=n + 1):
        w = prior_plus if pfad[0] == 1 else 1.0 - prior_plus
        for k in range(n):
            z_alt, z_neu = pfad[k], pfad[k + 1]
            w *= math.exp(-(dY[k] - mu[z_alt] * dt) ** 2 / (2 * dt)) / math.sqrt(2 * math.pi * dt)
            w *= (1.0 - p) if z_neu == z_alt else p
        gewicht[pfad[-1]] += w
    return math.log(gewicht[1]) - math.log(gewicht[-1])


class Val14Endparitaet(unittest.TestCase):
    def test_klassisches_hmm_gegen_explizite_pfadsumme(self) -> None:
        mu, dt, gamma, prior = {1: 0.8, -1: -0.5}, 0.3, 0.4, 0.3
        p = -0.5 * math.expm1(-2.0 * gamma * dt)
        k = {z: _klassisch(mu[z]) for z in (1, -1)}
        ops = {z: _sparse_superoperatoren(k[z], dt) for z in (1, -1)}
        S, x_vec = {z: ops[z][0] for z in (1, -1)}, {z: ops[z][1] for z in (1, -1)}
        rho0 = {z: k[z].rho0.full().ravel() for z in (1, -1)}
        rng = np.random.default_rng(14)
        L0 = math.log(prior) - math.log1p(-prior)
        for n in (3, 4, 6):
            dY = rng.normal(0.1 * dt, math.sqrt(dt), size=(5, n))
            L = _endparitaet_block(S, x_vec, 1, rho0, p, L0, dY, dt, list(range(1, n + 1)))
            for j in range(dY.shape[0]):
                for m in range(1, n + 1):
                    ref = _orakel(dY[j, :m], mu, dt, p, prior)
                    self.assertLess(abs(L[j, m - 1] - ref), ORAKEL_ABS, (n, j, m, L[j, m - 1], ref))

    def test_ohne_wechsel_gleich_anfangsparitaets_filter(self) -> None:
        k = {z: _resonator(z, 0.5) for z in (1, -1)}
        dt, checks = 0.05, [100, 250, 400]
        for start in (1, -1):
            r = trajektorien_mit_wechsel(k[1], k[-1], gamma_qp=0.0, start=start, T=20.0, dt=dt, ntraj=12,
                                         seed=1400 + start, bin_schritte=1)
            l_end = endparitaet_log_odds(k[1], k[-1], 0.0, r.dY_bins, dt, checkpunkte=checks)
            l_anf = log_likelihood_quotient_mit_wechsel(k[1], k[-1], 0.0, r.dY_bins, dt, checkpunkte=checks)
            self.assertLess(np.max(np.abs(l_end - l_anf)), GLEICH_REL * max(1.0, float(np.max(np.abs(l_anf)))))

    def test_ohne_messung_markov_prior(self) -> None:
        k = {z: _resonator(z, 0.0) for z in (1, -1)}
        gamma, dt, prior, n = 0.05, 0.1, 0.8, 200
        p = -0.5 * math.expm1(-2.0 * gamma * dt)
        dY = np.random.default_rng(7).normal(0.0, math.sqrt(dt), size=(4, n))
        checks = [1, 10, 50, 200]
        L = endparitaet_log_odds(k[1], k[-1], gamma, dY, dt, checkpunkte=checks, prior_plus=prior)
        for i, c in enumerate(checks):
            erwartet = 0.5 + (prior - 0.5) * (1 - 2 * p) ** c
            P = 1.0 / (1.0 + np.exp(-L[:, i]))
            self.assertLess(float(np.max(np.abs(P - erwartet))), PRIOR_ABS, (c, P, erwartet))


if __name__ == "__main__":
    unittest.main()
