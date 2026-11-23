"""VAL13 — Reduziertes Telegrafenmodell mit gewichteten Scores ohne Monte Carlo (Etappe 7).

Prüft `_02_AUSFUEHRUNG/telegraf_fourier.py`:
  * Gauß-Grenzfall (Gamma = 0) mit beliebigen Gewichten und zeitabhängigem Pegel: Y ist exakt gaußsch,
    P = Phi(-|m_+ - m_-| / (2 sigma)), sigma^2 = h sum w^2.
  * Konstante Gewichte c entsprechen dem Boxcar (w = 1): identische Fehlerrate (Skaleninvarianz der Entscheidung).
  * Mit Wechseln (Gamma > 0) gegen die direkte Monte-Carlo-Simulation desselben Modells (unabhängiger Pfad),
    gewichtet und ungewichtet, mit paritätsabhängiger Rauschdichte, |Delta| < 4 Standardfehler.
  * Rauschdichte aus Quanten-Regression (score_verteilung.rauschdichte): linearer Resonator D = 1, K = 0 exakt;
    Majorana-Arbeitspunkt 11.99: D gegen die Steigung der exakten Varianz (EXP-N1) zwischen T = 1000 und 2500.
  * Wechselfläche (score_verteilung.wechsel_flaeche) und Varianzverlauf (varianz_verlauf) am linearen Resonator
    gegen die analytischen Ausdrücke A = 2 sqrt(eta kappa) Im[(alpha_alt - alpha_neu) / lambda_neu], Var(t) = t.
  * Die Monte-Carlo-Gegenprobe enthält zeitabhängige Rauschdichte und Wechselflächen.
"""
from __future__ import annotations

import math
import unittest

import numpy as np
from scipy.stats import norm

from _02_AUSFUEHRUNG.telegraf_fourier import TelegrafModell, fehlerraten, mf_gewichte, simuliere

H = 0.4
GAUSS_ABS = 1.0e-6
SKALEN_ABS = 1.0e-10
MC_SIGMA = 4.0
RAUSCH_LINEAR_ABS = 1.0e-8
RAUSCH_VAR_REL = 1.0e-3
LINEAR_EXAKT_REL = 1.0e-6


def _modell(J: int, gamma: float, pegel: float = 0.05, tau_ein: float = 20.0, rausch=None) -> TelegrafModell:
    t = (np.arange(J) + 0.5) * H
    ein = 1.0 - np.exp(-t / tau_ein)
    return TelegrafModell(h=H, mu={1: pegel * ein, -1: -0.8 * pegel * ein}, gamma=np.full(J, gamma), rausch=rausch)


class Val13TelegrafFourier(unittest.TestCase):
    def test_gauss_grenzfall_gewichtet(self) -> None:
        m = _modell(1500, 0.0)
        w = np.exp(-np.arange(m.J) / 900.0) + 0.3
        T_werte = (100.0, 300.0, 600.0)
        for r in fehlerraten(m, w, T_werte, n_k=300):
            c = int(round(r.T / H))
            dm = float(np.sum(w[:c] * (m.mu[1][:c] - m.mu[-1][:c])) * H)
            sig = math.sqrt(float(np.sum(w[:c] ** 2)) * H)
            self.assertLess(abs(r.p_err - norm.cdf(-abs(dm) / (2 * sig))), GAUSS_ABS, (r.T, r.p_err))

    def test_konstante_gewichte_gleich_boxcar(self) -> None:
        m = _modell(2500, 1 / 800)
        T_werte = (200.0, 1000.0)
        a = fehlerraten(m, np.ones(m.J), T_werte, n_k=200)
        b = fehlerraten(m, np.full(m.J, 3.7), T_werte, n_k=200)
        for x, y in zip(a, b):
            self.assertLess(abs(x.p_err - y.p_err), SKALEN_ABS, (x.T, x.p_err, y.p_err))

    def test_mit_wechseln_gegen_monte_carlo(self) -> None:
        t = (np.arange(1500) + 0.5) * H
        m0 = _modell(1500, 1 / 500)
        m = TelegrafModell(h=H, mu=m0.mu, gamma=m0.gamma,
                           rausch={1: 1.15 - 0.10 * np.exp(-t / 50.0), -1: 1.04 - 0.03 * np.exp(-t / 50.0)},
                           sprung={(1, -1): 2.5, (-1, 1): -1.8})
        T_werte = (250.0, 600.0)
        rng = np.random.default_rng(13013)
        n = 100_000
        for w in (np.ones(m.J), mf_gewichte(m)):
            erg = fehlerraten(m, w, T_werte, n_k=400)
            Y = {z: simuliere(m, w, z, n, T_werte, rng, block=4000) for z in (1, -1)}
            for i, r in enumerate(erg):
                plus_oben = r.mittel[1] >= r.mittel[-1]
                f_p = (Y[1][:, i] <= r.schwelle) if plus_oben else (Y[1][:, i] >= r.schwelle)
                f_m = (Y[-1][:, i] > r.schwelle) if plus_oben else (Y[-1][:, i] < r.schwelle)
                p_mc = 0.5 * (f_p.mean() + f_m.mean())
                se = 0.5 * math.sqrt(f_p.var() / n + f_m.var() / n)
                self.assertLess(abs(p_mc - r.p_err), MC_SIGMA * se, (r.T, r.p_err, p_mc, se))


    def test_rauschdichte_quanten_regression(self) -> None:
        from _02_AUSFUEHRUNG.homodyn_trajektorien import messkanal_rwa
        from _02_AUSFUEHRUNG.score_verteilung import baue_modell, charakteristische_funktion, rauschdichte
        from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.VAL12_SCORE_VERTEILUNG.val12_score_verteilung import _kanal
        from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
        from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF, _modell as modell_stark
        from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import _arbeitspunkt
        for s in (1, -1):
            r = rauschdichte(_kanal(s))
            self.assertLess(abs(r.D - 1.0), RAUSCH_LINEAR_ABS, r)
            self.assertLess(abs(r.K), RAUSCH_LINEAR_ABS, r)
        mod, ap = modell_stark(), _arbeitspunkt(11.99)
        k = {z: messkanal_rwa(buendel(mod, 11.99, ap["I0"], CUTOFF[0.3], paritaet=z), eta=0.5, theta=ap["theta"])[0]
             for z in (1, -1)}
        qm = baue_modell(k[1], k[-1], 0.0)
        for z in (1, -1):
            r = rauschdichte(k[z])
            var = {}
            for T in (1000.0, 2500.0):
                h_ = 1e-3 / math.sqrt(T)
                pk = charakteristische_funktion(qm, np.array([h_, 2 * h_]), [T])[z][0]
                var[T] = float(np.real(2 * np.log(pk[0]) - np.log(pk[1])) / (h_ * h_))
            steigung = (var[2500.0] - var[1000.0]) / 1500.0      # Start-Einschwingen hebt sich heraus
            self.assertLess(abs(steigung - r.D) / r.D, RAUSCH_VAR_REL, (z, steigung, r))


    def test_wechselflaeche_und_varianz_linearer_resonator(self) -> None:
        from _02_AUSFUEHRUNG.score_verteilung import varianz_verlauf, wechsel_flaeche
        from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.VAL12_SCORE_VERTEILUNG.val12_score_verteilung import (CHI, E, ETA, KAPPA,
                                                                                                 _kanal)
        lam = {s: 1j * s * CHI + KAPPA / 2 for s in (1, -1)}
        alpha = {s: E / lam[s] for s in (1, -1)}
        for s in (1, -1):
            erwartet = 2 * math.sqrt(ETA * KAPPA) * float(np.imag((alpha[s] - alpha[-s]) / lam[-s]))
            A = wechsel_flaeche(_kanal(s), _kanal(-s))
            self.assertLess(abs(A - erwartet) / abs(erwartet), LINEAR_EXAKT_REL, (s, A, erwartet))
        zeiten = np.arange(0.0, 40.0 + 1e-9, 0.4)
        var = varianz_verlauf(_kanal(1), zeiten)
        self.assertLess(float(np.max(np.abs(var[1:] - zeiten[1:]) / zeiten[1:])), LINEAR_EXAKT_REL)


if __name__ == "__main__":
    unittest.main()
