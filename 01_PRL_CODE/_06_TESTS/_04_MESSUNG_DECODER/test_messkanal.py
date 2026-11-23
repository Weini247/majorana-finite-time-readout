import math
import unittest

import numpy as np
import qutip as qt

from _02_AUSFUEHRUNG.homodyn_trajektorien import (Messkanal, log_likelihood_quotient, messkanal_rwa, trajektorien,
                                                  trajektorien_referenz)
from _02_AUSFUEHRUNG.paritaetswechsel import log_likelihood_quotient_mit_wechsel
from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel, modell_stark


class MesskanalVertrag(unittest.TestCase):
    def setUp(self) -> None:
        self.m = modell_stark("gewoehnlich")
        self.b = buendel(self.m, omega=11.99, I0=1e-3, cutoff=4)

    def test_kein_doppelzaehlen_des_resonatorzerfalls(self) -> None:
        kanal, ops = messkanal_rwa(self.b, eta=0.5, theta=0.3)
        summe = sum((L.dag() * L for L in kanal.unbeobachtet), 0 * ops.n_res) + kanal.beobachtet.dag() * kanal.beobachtet
        referenz = sum((L.dag() * L for L in ops.c_ops), 0 * ops.n_res)
        self.assertLess((summe - referenz).norm(), 1e-12)

    def test_effizienz_ausserhalb_null_eins_wird_abgelehnt(self) -> None:
        with self.assertRaises(ValueError):
            messkanal_rwa(self.b, eta=1.2, theta=0.0)

    def test_startzustand_ist_thermisch_und_normiert(self) -> None:
        kanal, ops = messkanal_rwa(self.b, eta=1.0, theta=0.0)
        self.assertAlmostEqual(kanal.rho0.tr(), 1.0, places=12)
        tz = qt.expect(ops.tau_z, kanal.rho0)
        self.assertAlmostEqual(tz, -math.tanh(ops.groessen.omega_z / self.m.temperatur), places=10)

    def test_trajektorien_sind_mit_gleichem_seed_reproduzierbar(self) -> None:
        kanal, _ = messkanal_rwa(self.b, eta=1.0, theta=0.0)
        a = trajektorien(kanal, T=2.0, dt=0.1, ntraj=5, seed=7, bin_schritte=5).dY_bins
        b = trajektorien(kanal, T=2.0, dt=0.1, ntraj=5, seed=7, bin_schritte=5).dY_bins
        self.assertTrue(np.array_equal(a, b))

    def test_duenner_integrator_gleicht_dem_referenzintegrator(self) -> None:
        # V3-1: gleiche Zufallszahlen (block=None) => gleiche Records und Endzustände bis auf Rundung
        for cutoff in (4, 6):                       # d = 8 (alter Superoperator-Pfad) und d = 12 (alter Bündel-Pfad)
            kanal, ops = messkanal_rwa(buendel(self.m, omega=11.99, I0=1e-2, cutoff=cutoff), eta=0.5, theta=0.4)
            neu = trajektorien(kanal, T=20.0, dt=0.1, ntraj=40, seed=3, bin_schritte=5, beobachtbar_ende=ops.tau_z,
                               schema="rr_alt")       # Referenz implementiert M = A + c dY
            alt = trajektorien_referenz(kanal, T=20.0, dt=0.1, ntraj=40, seed=3, bin_schritte=5, beobachtbar_ende=ops.tau_z)
            self.assertLess(np.max(np.abs(neu.dY_bins - alt.dY_bins)), 1e-10)
            self.assertLess(np.max(np.abs(neu.tau_z_end - alt.tau_z_end)), 1e-10)

    def test_bayes_filter_ist_invariant_gegen_energieverschiebung(self) -> None:
        # Gutachten F02 / N2: H und H + 2*1 sind physikalisch identisch => LLR = 0 für jeden Record, bei jeder Binbreite
        c, rho0 = 0.1 * qt.destroy(2), qt.basis(2, 1).proj()
        k_p = Messkanal(H=0 * qt.qeye(2), unbeobachtet=(), beobachtet=c, rho0=rho0)
        k_m = Messkanal(H=2 * qt.qeye(2), unbeobachtet=(), beobachtet=c, rho0=rho0)
        dY = trajektorien(k_p, T=40.0, dt=0.4, ntraj=32, seed=82410, bin_schritte=1).dY_bins
        llr = log_likelihood_quotient(k_p, k_m, dY, 0.4)
        self.assertLess(np.max(np.abs(llr)), 1e-10)
        # Negativkontrolle: das alte Schema verletzt die Invarianz deutlich
        llr_alt = log_likelihood_quotient(k_p, k_m, dY, 0.4, schema="rr_alt")
        self.assertGreater(np.sqrt(np.mean(llr_alt ** 2)), 0.05)

    def test_blockergebnis_haengt_nicht_von_der_prozesszahl_ab(self) -> None:
        kanal, _ = messkanal_rwa(self.b, eta=1.0, theta=0.0)
        a = trajektorien(kanal, T=2.0, dt=0.1, ntraj=25, seed=9, bin_schritte=5, block=10, prozesse=1).dY_bins
        b = trajektorien(kanal, T=2.0, dt=0.1, ntraj=25, seed=9, bin_schritte=5, block=10, prozesse=2).dY_bins
        self.assertEqual(a.shape, (25, 4))
        self.assertTrue(np.array_equal(a, b))

    def test_checkpunkte_mit_dubletten_und_standard_nur_ende(self) -> None:
        # Gutachten F17: Dubletten füllen jede Spalte, None liefert nur das Recordende; gilt für beide Filter
        c, rho0 = 0.3 * qt.destroy(2), qt.basis(2, 1).proj()
        k_p = Messkanal(H=0.2 * qt.sigmay(), unbeobachtet=(), beobachtet=c, rho0=rho0)
        k_m = Messkanal(H=-0.2 * qt.sigmay(), unbeobachtet=(), beobachtet=c, rho0=rho0)
        dY = trajektorien(k_p, T=8.0, dt=0.4, ntraj=6, seed=17, bin_schritte=1).dY_bins       # 20 Bins
        for gamma in (None, 0.05):
            def llr(punkte):
                if gamma is None:
                    return log_likelihood_quotient(k_p, k_m, dY, 0.4, checkpunkte=punkte)
                return log_likelihood_quotient_mit_wechsel(k_p, k_m, gamma, dY, 0.4, checkpunkte=punkte)
            einfach, doppelt, ende = llr([3, 7, 20]), llr([7, 3, 3, 20]), llr(None)
            self.assertEqual(ende.shape, (6, 1))
            self.assertTrue(np.array_equal(ende[:, 0], einfach[:, 2]))
            self.assertTrue(np.array_equal(doppelt[:, 1], einfach[:, 0]))
            self.assertTrue(np.array_equal(doppelt[:, 2], einfach[:, 0]))
            self.assertTrue(np.array_equal(doppelt[:, 0], einfach[:, 1]))
            self.assertGreater(np.min(np.abs(doppelt[:, 1])), 0.0)                             # keine Nullspalte

    def test_ungueltige_zeitaufteilung_wird_abgelehnt(self) -> None:
        kanal, _ = messkanal_rwa(self.b, eta=1.0, theta=0.0)
        with self.assertRaises(ValueError):
            trajektorien(kanal, T=1.05, dt=0.1, ntraj=2, seed=1, bin_schritte=5)


if __name__ == "__main__":
    unittest.main()
