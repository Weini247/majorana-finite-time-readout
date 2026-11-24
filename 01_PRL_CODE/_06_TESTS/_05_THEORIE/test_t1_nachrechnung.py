"""Grenzfälle der Projektumsetzung von Gl. (5) (t1_nachrechnung.py, EXP-T1/T2, F-7.18/F-7.19).

Die Grenzfall-Tests nutzen künstliche Zutaten mit geschlossener Lösung; nur der letzte Test liest das Theoriepaket.
"""
import math
import types
import unittest

import numpy as np
from scipy import stats

from _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.t1_nachrechnung import GaussMischung, Zutaten

N_U = 32


def kuenstliche_zutaten(d: float = 1.0, v: float = 2.0) -> types.SimpleNamespace:
    """Symmetrische Zutaten: gleiche Rauschrate D und gleicher Offset v für beide Paritäten, B = 0."""
    anker_T = np.array([500.0, 1000.0, 2000.0, 4000.0, 8000.0])
    zt = types.SimpleNamespace(mu={1: 0.05, -1: -0.05}, D={1: d, -1: d}, A={1: 1.5, -1: -1.0},
                               B={1: 0.0, -1: 0.0}, v={1: v, -1: v}, anker_T=anker_T, anker_P=None)
    # Anker vorläufig = reine Gaußformel, damit GaussMischung gebaut werden kann; danach gezielt verschoben
    zt.anker_P = np.array([_gauss_fehler(zt, T) for T in anker_T])
    return zt


def _gauss_fehler(zt, T: float) -> float:
    """Geschlossene Lösung ohne Wechsel bei gleichen Varianzen: Phi(-Δm / 2σ), Schwelle in der Mitte."""
    dm = T * (zt.mu[1] - zt.mu[-1])
    sigma = math.sqrt(T * zt.D[1] + zt.v[1])
    return float(stats.norm.cdf(-dm / (2.0 * sigma)))


class GrenzfaelleGaussMischung(unittest.TestCase):
    def test_ohne_wechsel_reine_gaussformel(self) -> None:
        zt = kuenstliche_zutaten()
        gm = GaussMischung(zt, n_u=N_U)
        for T in (300.0, 1500.0, 6000.0):
            with self.subTest(T=T):
                m, s, w = gm.komponenten(T, 0.0, 1)
                self.assertEqual(m.size, 1)
                self.assertAlmostEqual(float(w[0]), 1.0, places=15)
                self.assertAlmostEqual(float(m[0]), T * zt.mu[1] + zt.B[1], places=12)
                self.assertAlmostEqual(float(s[0]) ** 2, T * zt.D[1] + zt.v[1], places=10)
                p, schwelle = gm.G(T, 0.0, mit_schwelle=True)
                self.assertAlmostEqual(p, _gauss_fehler(zt, T), places=9)
                self.assertAlmostEqual(schwelle, 0.0, delta=1e-4 * math.sqrt(T))

    def test_poisson_gewichte_summieren_zu_eins(self) -> None:
        gm = GaussMischung(kuenstliche_zutaten(), n_u=N_U)
        T = 2000.0
        for q in (0.3, 3.0, 30.0):
            for z in (1, -1):
                with self.subTest(q=q, z=z):
                    _, _, w = gm.komponenten(T, q / T, z)
                    self.assertAlmostEqual(float(w.sum()), 1.0, delta=1e-10)
                    # Blockweise: j = 0 hat eine Komponente, jedes j >= 1 hat N_U Stützstellen in u
                    bloecke = [w[:1].sum()] + [w[1 + k * N_U:1 + (k + 1) * N_U].sum()
                                               for k in range((w.size - 1) // N_U)]
                    erwartet = stats.poisson.pmf(np.arange(len(bloecke)), q)
                    np.testing.assert_allclose(bloecke, erwartet, rtol=1e-10, atol=1e-15)

    def test_ein_wechsel_gleichverteilt_und_beta_mittel(self) -> None:
        gm = GaussMischung(kuenstliche_zutaten(), n_u=N_U)
        T, q = 2000.0, 2.0
        _, _, w = gm.komponenten(T, q / T, 1)
        w1 = q * math.exp(-q)
        # j = 1: Beta(1, 1) = Gleichverteilung -> Gewichte proportional zu den Gauß-Legendre-Gewichten auf [0, 1]
        np.testing.assert_allclose(w[1:1 + N_U] / w1, gm.wu, rtol=1e-12)
        self.assertAlmostEqual(float(np.sum(gm.wu * gm.u)), 0.5, places=12)
        # j >= 1: Zeitanteil in der Anfangsparität ~ Beta(floor(j/2)+1, ceil(j/2)), Mittel (floor(j/2)+1)/(j+1)
        for j in (2, 3, 4):
            with self.subTest(j=j):
                block = w[1 + (j - 1) * N_U:1 + j * N_U]
                mittel = float(np.sum(block * gm.u) / block.sum())
                self.assertAlmostEqual(mittel, (j // 2 + 1) / (j + 1), places=6)

    def test_anker_wird_ohne_wechsel_exakt_getroffen(self) -> None:
        zt = kuenstliche_zutaten()
        zt.anker_P = zt.anker_P * np.array([1.10, 0.95, 1.20, 1.05, 0.90])
        gm = GaussMischung(zt, n_u=N_U)
        for T, p_anker in zip(zt.anker_T, zt.anker_P):
            with self.subTest(T=T):
                self.assertAlmostEqual(gm.P(float(T), math.inf), float(p_anker), places=10)
        # Außerhalb der Anker: konstante Korrektur ln(P_anker/G0) des nächsten Randankers
        T_aus = 16000.0
        faktor = zt.anker_P[-1] / gm.g0_anker[-1]
        self.assertAlmostEqual(gm.P(T_aus, math.inf), gm.G(T_aus, 0.0) * faktor, places=10)


class ZutatenAusPaket(unittest.TestCase):
    def test_abgeleitete_groessen_wie_in_der_antwort(self) -> None:
        zt = Zutaten()
        self.assertAlmostEqual(zt.B[1], 2.1053, places=3)
        self.assertAlmostEqual(zt.B[-1], 5.4623, places=3)
        self.assertAlmostEqual(zt.v[1], -20.425, places=2)
        self.assertAlmostEqual(zt.v[-1], -2.205, places=2)


if __name__ == "__main__":
    unittest.main()
