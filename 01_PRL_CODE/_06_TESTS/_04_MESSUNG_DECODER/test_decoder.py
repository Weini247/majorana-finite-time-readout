import math
import unittest

import numpy as np
from scipy.special import erfc

from _04_AUSWERTUNG_DIAGNOSTIK import decoder


class DecoderVertrag(unittest.TestCase):
    def test_schwelle_trennt_perfekt_getrennte_klassen(self) -> None:
        s = decoder.kalibriere_schwelle(np.array([3.0, 4.0, 5.0]), np.array([-1.0, 0.0, 1.0]))
        self.assertTrue(s.plus_oben)
        self.assertGreater(s.wert, 1.0)
        self.assertLess(s.wert, 3.0)
        fr = decoder.bewerte(np.array([3.0, 4.0]), np.array([0.0, 1.0]), s)
        self.assertEqual(fr.p_err, 0.0)

    def test_schwelle_erkennt_vertauschte_richtung(self) -> None:
        s = decoder.kalibriere_schwelle(np.array([-3.0, -4.0]), np.array([2.0, 3.0]))
        self.assertFalse(s.plus_oben)

    def test_fehlerrate_gaussscher_scores_entspricht_erfc(self) -> None:
        rng = np.random.default_rng(5)
        d = 1.5
        plus = rng.normal(+d / 2, 1.0, 200_000)
        minus = rng.normal(-d / 2, 1.0, 200_000)
        fr = decoder.bewerte(plus, minus, decoder.Schwelle(0.0, True))
        erwartet = 0.5 * erfc(d / (2 * math.sqrt(2)))
        self.assertLess(fr.ci_unten, erwartet)
        self.assertGreater(fr.ci_oben, erwartet)

    def test_schwelle_liegt_in_der_optimalen_menge(self) -> None:
        # Gutachten F10: Plus (0, 2), Minus (1, 3); optimal sind 0.5 oder 2.5 (25 %), der alte Median 1.5 ergab 50 %
        sp, sm = np.array([0.0, 2.0]), np.array([1.0, 3.0])
        s = decoder.kalibriere_schwelle(sp, sm)
        self.assertAlmostEqual(decoder.bewerte(sp, sm, s).p_err, 0.25)
        s2 = decoder.kalibriere_schwelle(-sp, -sm)          # Richtung vertauscht
        self.assertAlmostEqual(decoder.bewerte(-sp, -sm, s2).p_err, 0.25)

    def test_fehleranzeige_gleicht_bewerte_auch_auf_der_schwelle(self) -> None:
        # Gutachten F17: Tests und Diagnosen nutzen dieselbe Gleichheitsregel wie der primäre Klassifikator
        sp, sm = np.array([-1.0, 0.0, 0.0, 2.0]), np.array([-2.0, 0.0, 1.0, 3.0])
        for s in (decoder.Schwelle(0.0, True), decoder.Schwelle(0.0, False)):
            fa_p, fa_m = decoder.fehleranzeige(sp, s, 1), decoder.fehleranzeige(sm, s, -1)
            self.assertAlmostEqual(decoder.bewerte(sp, sm, s).p_err, 0.5 * (fa_p.mean() + fa_m.mean()))
        llr0 = np.array([0.0])                              # LLR genau 0: Plus falsch, Minus richtig
        self.assertTrue(decoder.fehleranzeige(llr0, decoder.Schwelle(0.0, True), 1)[0])
        self.assertFalse(decoder.fehleranzeige(llr0, decoder.Schwelle(0.0, True), -1)[0])
        with self.assertRaises(ValueError):
            decoder.fehleranzeige(llr0, decoder.Schwelle(0.0, True), 0)

    def test_gauss_vorhersage_ohne_trennung_ist_raten(self) -> None:
        mu = np.ones(50)
        self.assertAlmostEqual(float(decoder.gauss_vorhersage(mu, mu, 0.1)[-1]), 0.5, places=12)

    def test_gauss_vorhersage_faellt_monoton(self) -> None:
        p = decoder.gauss_vorhersage(np.full(100, 0.3), np.zeros(100), 0.5)
        self.assertTrue(np.all(np.diff(p) <= 0))

    def test_wilson_intervall_umschliesst_schaetzwert(self) -> None:
        fr = decoder.bewerte(np.array([1.0] * 90 + [-1.0] * 10), np.array([-1.0] * 95 + [1.0] * 5),
                             decoder.Schwelle(0.0, True))
        self.assertAlmostEqual(fr.p_err, 0.075)
        self.assertLess(fr.ci_unten, fr.p_err)
        self.assertGreater(fr.ci_oben, fr.p_err)


if __name__ == "__main__":
    unittest.main()
