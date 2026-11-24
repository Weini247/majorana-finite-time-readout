"""VAL12 — Boxcar-Fehlerrate ohne Monte Carlo (EXP-N1, Etappe 7).

Prüft `_02_AUSFUEHRUNG/score_verteilung.py`:
  * Gauß-Grenzfall: Resonator allein, H_± = ±chi a^dag a + iE(a^dag - a), ohne Wechsel. Der Boxcar-Score ist exakt
    gaußsch mit Varianz T und Mittel m_± = int 2 sqrt(eta kappa) Im alpha_± dt (theta = pi/2); P = Phi(-|m_+ - m_-| / (2 sqrt T)).
  * Erstes Moment mit Wechsel gegen den unabhängigen Mittelwert-Record der gekoppelten Mastergleichung (qutip, VAL10-Pfad).
  * Gegenprobe des externen Gutachtens (§3.4): Majorana-Modell bei 11.99, tau = inf, T = 2500: 0.1285101.
  * Gemeinsames k-Gitter (boxcar_fehlerrate_gitter, N1-Karten) gegen die Einzelrechnung je T, mit Wechseln.
"""
from __future__ import annotations

import math
import unittest

import numpy as np
import qutip as qt
from scipy.stats import norm

from _02_AUSFUEHRUNG.homodyn_trajektorien import Messkanal, messkanal_rwa
from _02_AUSFUEHRUNG.paritaetswechsel import mittelwert_record_mit_wechsel
from _02_AUSFUEHRUNG.score_verteilung import baue_modell, boxcar_fehlerrate, boxcar_fehlerrate_gitter

CHI, KAPPA, E, ETA, CUTOFF = 0.1, 0.2, 0.14, 0.5, 15
GAUSS_ABS = 1.0e-6                 # Gil-Pelaez-Diskretisierung im Gauß-Grenzfall
MOMENT_REL = 1.0e-4                # erstes Moment gegen mesolve-Integral (Trapez auf feinem Gitter)
GUTACHTEN_ABS = 5.0e-4             # 0.05 pp gegen die unabhängige Rechnung des Gutachtens


def _kanal(s: int) -> Messkanal:
    a = qt.destroy(CUTOFF)
    H = s * CHI * a.dag() * a + 1j * E * (a.dag() - a)
    return Messkanal(H=H, unbeobachtet=(math.sqrt((1 - ETA) * KAPPA) * a,),
                     beobachtet=math.sqrt(ETA * KAPPA) * np.exp(-1j * math.pi / 2) * a, rho0=qt.fock_dm(CUTOFF, 0))


def _mittel_analytisch(s: int, T: float) -> float:
    lam = 1j * s * CHI + KAPPA / 2
    integral = E / lam * (T - (1 - np.exp(-lam * T)) / lam)
    return float(2 * math.sqrt(ETA * KAPPA) * np.imag(integral))


class Val12ScoreVerteilung(unittest.TestCase):
    def test_gauss_grenzfall_ohne_wechsel(self) -> None:
        m = baue_modell(_kanal(1), _kanal(-1), 0.0)
        for r in boxcar_fehlerrate(m, (10.0, 20.0), n_k=300):
            mp, mm = _mittel_analytisch(1, r.T), _mittel_analytisch(-1, r.T)
            erwartet = norm.cdf(-abs(mp - mm) / (2 * math.sqrt(r.T)))
            self.assertLess(abs(r.p_err - erwartet), GAUSS_ABS, (r.T, r.p_err, erwartet))
            self.assertAlmostEqual(r.std[1], math.sqrt(r.T), delta=1e-3 * math.sqrt(r.T))

    def test_erstes_moment_mit_wechsel_gegen_mastergleichung(self) -> None:
        gamma, T = 1 / 20, 20.0
        m = baue_modell(_kanal(1), _kanal(-1), gamma)
        zeiten = np.linspace(0, T, 4001)
        for start in (1, -1):
            mu = mittelwert_record_mit_wechsel(_kanal(1), _kanal(-1), gamma, start, zeiten)
            integral = float(np.trapezoid(mu, zeiten))
            r = boxcar_fehlerrate(m, (T,), n_k=60)[0]
            self.assertLess(abs(r.mittel[start] - integral) / abs(integral), MOMENT_REL, (start, r.mittel[start], integral))

    def test_gemeinsames_k_gitter_gleicht_einzelrechnung(self) -> None:
        m = baue_modell(_kanal(1), _kanal(-1), 1 / 20)
        T_werte = (8.0, 16.0, 24.0, 40.0)
        gitter = boxcar_fehlerrate_gitter(m, T_werte, n_k_basis=120)
        einzeln = boxcar_fehlerrate(m, T_werte, n_k=120)
        for g, e in zip(gitter, einzeln):
            self.assertLess(abs(g.p_err - e.p_err), GAUSS_ABS, (g.T, g.p_err, e.p_err))
            self.assertLess(abs(g.mittel[1] - e.mittel[1]), 1e-6 * max(1.0, abs(e.mittel[1])), g.T)

    def test_gegenprobe_gutachten_majorana_arbeitspunkt(self) -> None:
        from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
        from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF as CUT, _modell
        from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import _arbeitspunkt
        mod, ap = _modell(), _arbeitspunkt(11.99)
        k = {z: messkanal_rwa(buendel(mod, 11.99, ap["I0"], CUT[0.3], paritaet=z), eta=0.5, theta=ap["theta"])[0]
             for z in (1, -1)}
        r = boxcar_fehlerrate(baue_modell(k[1], k[-1], 0.0), (2500.0,), n_k=150)[0]
        self.assertLess(abs(r.p_err - 0.1285101), GUTACHTEN_ABS, r.p_err)


if __name__ == "__main__":
    unittest.main()
