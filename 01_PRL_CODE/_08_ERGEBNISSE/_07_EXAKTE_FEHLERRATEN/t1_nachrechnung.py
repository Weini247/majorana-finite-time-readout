"""EXP-T1, ADR-0007 Schritt 6: unabhängige Umsetzung von Gl. (5) der externen Blindvorhersage (2026-11-24).

Pfadbedingte Gauß-Mischung (Text der Antwort, Abschnitt 2):
  w_j = Poisson(q = T/tau), Zeitanteil u in der Anfangsparität: u = 1 (j = 0), Beta(floor(j/2)+1, ceil(j/2)) (j >= 1)
  m_zj(u) = T[u mu_z + (1-u) mu_-z] + B_z + ceil(j/2) A_z + floor(j/2) A_-z
  V_zj(u) = T[u D_z + (1-u) D_-z] + v_z
  G(T, Gamma) = min_s 1/2 [1 + F_+(s) - F_-(s)],  P = G(T, 1/tau) + e^{-T/tau} delta_0(T)
  delta_0 = G_0 (exp(l) - 1), l = PCHIP von ln(P_anker/G_0), außerhalb der Anker konstant.

Eingaben NUR aus den Paketzutaten (11_Processed_Outputs/THEORIE-ZUTATEN_Q1), nicht aus N1.
Aufruf aus 01_PRL_CODE:  python -B -m _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.t1_nachrechnung
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import optimize, special, stats
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[3]
PAKET = ROOT / "11_Processed_Outputs" / "THEORIE-ZUTATEN_Q1"
N1 = ROOT / "11_Processed_Outputs" / "EXP-N1_20261123T151334Z" / "t_stern.csv"
EINHEITEN_PRO_US = 1256.6370614359173
TAUS_US = (5.0, 10.0, 15.0, 30.0, 100.0)
# Q1-Block der Antwort (Datei mit SHA-256 cfaf5a47...): tau -> (T*_us, P_min %)
VORHERSAGE = {5.0: (1.967, 24.301), 10.0: (2.940, 18.355), 15.0: (3.618, 15.116), 30.0: (4.938, 10.333),
              100.0: (7.596, 4.716)}


def _lies_csv(pfad: Path) -> dict[str, np.ndarray]:
    with pfad.open(encoding="utf-8") as h:
        zeilen = list(csv.DictReader(h))
    return {k: np.array([float(z[k]) for z in zeilen]) for k in zeilen[0]}


class Zutaten:
    def __init__(self, paket: Path = PAKET):
        z = json.loads((paket / "Q1_zutaten.json").read_text(encoding="utf-8"))
        st = z["stationaer"]
        self.mu = {1: st["1"]["mu_ss"], -1: st["-1"]["mu_ss"]}
        self.D = {1: st["1"]["D"], -1: st["-1"]["D"]}
        self.A = {1: z["wechselflaechen"]["A_plus_nach_minus"], -1: z["wechselflaechen"]["A_minus_nach_plus"]}
        m = _lies_csv(paket / "Q1_einschwingen_mittel.csv")
        r = _lies_csv(paket / "Q1_einschwingen_rauschen.csv")
        # B_z: Trapez bis 1500; v_z: kumulierte Varianz bei 1500 minus D_z * 1500 (wie in der Antwort beschrieben)
        self.B = {1: float(np.trapezoid(m["mu_plus"] - self.mu[1], m["t"])),
                  -1: float(np.trapezoid(m["mu_minus"] - self.mu[-1], m["t"]))}
        t_end = r["t_mitte"][-1] + 2.5
        self.v = {1: float(r["Var_plus"][-1] - self.D[1] * t_end), -1: float(r["Var_minus"][-1] - self.D[-1] * t_end)}
        a = _lies_csv(paket / "Q1_boxcar_ohne_wechsel_exakt.csv")
        self.anker_T, self.anker_P = a["T"], a["P_err"]


class GaussMischung:
    def __init__(self, zt: Zutaten, n_u: int = 96, w_min: float = 1e-13):
        self.zt, self.w_min = zt, w_min
        x, w = np.polynomial.legendre.leggauss(n_u)
        self.u, self.wu = 0.5 * (x + 1.0), 0.5 * w
        g0 = np.array([self.G(T, 0.0) for T in zt.anker_T])
        self._l = PchipInterpolator(zt.anker_T, np.log(zt.anker_P / g0), extrapolate=False)
        self._l_rand = (math.log(zt.anker_P[0] / g0[0]), math.log(zt.anker_P[-1] / g0[-1]))
        self.g0_anker = g0

    def komponenten(self, T: float, gamma: float, z: int):
        zt, q = self.zt, gamma * T
        mus, sds, ws = [], [], []
        j = 0
        jmax = int(q + 10 * math.sqrt(q) + 10)
        while True:
            wj = math.exp(-q + j * math.log(q) - math.lgamma(j + 1)) if q > 0 else (1.0 if j == 0 else 0.0)
            if j == 0:
                uu, wwu = np.array([1.0]), np.array([1.0])
            else:
                a, b = j // 2 + 1, (j + 1) // 2
                wwu = self.wu * stats.beta.pdf(self.u, a, b)
                wwu = wwu / wwu.sum()
                uu = self.u
            m = T * (uu * zt.mu[z] + (1 - uu) * zt.mu[-z]) + zt.B[z] + ((j + 1) // 2) * zt.A[z] + (j // 2) * zt.A[-z]
            V = T * (uu * zt.D[z] + (1 - uu) * zt.D[-z]) + zt.v[z]
            mus.append(m); sds.append(np.sqrt(V)); ws.append(wj * wwu)
            if (j > q and wj < self.w_min) or j > jmax or q == 0:
                break
            j += 1
        return np.concatenate(mus), np.concatenate(sds), np.concatenate(ws)

    def G(self, T: float, gamma: float, mit_schwelle: bool = False):
        kp, km = self.komponenten(T, gamma, 1), self.komponenten(T, gamma, -1)

        def fehler(s):
            Fp = np.sum(kp[2] * special.ndtr((s - kp[0]) / kp[1]))
            Fm = np.sum(km[2] * special.ndtr((s - km[0]) / km[1]))
            return 0.5 * (1.0 + Fp - Fm)

        lo, hi = sorted((T * self.zt.mu[-1] + self.zt.B[-1], T * self.zt.mu[1] + self.zt.B[1]))
        breite = 4.0 * math.sqrt(T * max(self.zt.D.values()) + 1.0)
        lo, hi = lo - breite, hi + breite
        gitter = np.linspace(lo, hi, 201)
        werte = np.array([fehler(s) for s in gitter])
        i = int(np.argmin(werte))
        a, b = gitter[max(i - 1, 0)], gitter[min(i + 1, gitter.size - 1)]
        r = optimize.minimize_scalar(fehler, bounds=(a, b), method="bounded", options={"xatol": 1e-9})
        return (float(r.fun), float(r.x)) if mit_schwelle else float(r.fun)

    def delta0(self, T: float) -> float:
        g0 = self.G(T, 0.0)
        if T < self.zt.anker_T[0]:
            l = self._l_rand[0]
        elif T > self.zt.anker_T[-1]:
            l = self._l_rand[1]
        else:
            l = float(self._l(T))
        return g0 * math.expm1(l)

    def P(self, T: float, tau_us: float, anker: bool = True) -> float:
        tau = tau_us * EINHEITEN_PRO_US
        p = self.G(T, 1.0 / tau)
        return p + math.exp(-T / tau) * self.delta0(T) if anker else p

    def optimum(self, tau_us: float, anker: bool = True):
        tau = tau_us * EINHEITEN_PRO_US
        T_MIN = 100.0                                   # darunter wird V = D T + v negativ (v_+ = -20.4)
        gitter = np.maximum(np.linspace(0.02, 1.0, 50) * tau, T_MIN)
        gitter = np.unique(gitter)
        werte = np.array([self.P(T, tau_us, anker) for T in gitter])
        i = int(np.argmin(werte))
        r = optimize.minimize_scalar(lambda T: self.P(T, tau_us, anker),
                                     bounds=(gitter[max(i - 1, 0)], gitter[i + 1]), method="bounded",
                                     options={"xatol": 1e-3})
        T_st, p_min = float(r.x), float(r.fun)
        f = lambda T: self.P(T, tau_us, anker) - (p_min + 0.005)
        lo = optimize.brentq(f, max(0.01 * tau, T_MIN), T_st, xtol=1e-3)
        hi = optimize.brentq(f, T_st, 3.0 * tau, xtol=1e-3)
        return T_st, p_min, lo, hi


TAUS_T2_US = (1.0, 2.0, 3.0, 50.0, 300.0)            # EXP-T2: nicht im Paket, außerhalb der Stichprobe


def vorhersage_t2() -> int:
    """Schreibt die registrierte Vorhersage für EXP-T2 (vor der exakten Rechnung)."""
    import hashlib
    gm = GaussMischung(Zutaten())
    zeilen = []
    for tau in TAUS_T2_US:
        T, p, lo, hi = gm.optimum(tau)
        T0, p0, _, _ = gm.optimum(tau, anker=False)
        zeilen.append({"tau_us": tau, "T_stern": T, "T_stern_us": T / EINHEITEN_PRO_US,
                       "T_stern_tau": T / (tau * EINHEITEN_PRO_US), "P_min_prozent": 100 * p,
                       "fenster_lo_us": lo / EINHEITEN_PRO_US, "fenster_hi_us": hi / EINHEITEN_PRO_US,
                       "P_min_ohne_anker_prozent": 100 * p0, "anker_extrapoliert": bool(T > gm.zt.anker_T[-1]
                                                                                       or T < gm.zt.anker_T[0])})
    ziel = ROOT / "11_Processed_Outputs" / "EXP-T2_Vorhersage_2026-11-24"
    ziel.mkdir(parents=True, exist_ok=True)
    pfad = ziel / "vorhersage.json"
    pfad.write_text(json.dumps({"methode": "Gl. (5) der Blindvorhersage, Projektumsetzung t1_nachrechnung.py",
                                "omega": 11.99, "nbar": 0.3, "vorhersagen": zeilen}, indent=2, ensure_ascii=False),
                    encoding="utf-8")
    for z in zeilen:
        print(z)
    print("SHA-256:", hashlib.sha256(pfad.read_bytes()).hexdigest())
    return 0


def main() -> int:
    if "--t2" in sys.argv:
        return vorhersage_t2()
    zt = Zutaten()
    print(f"B = ({zt.B[1]:.4f}, {zt.B[-1]:.4f})   [Antwort: 2.1053, 5.4623]")
    print(f"v = ({zt.v[1]:.3f}, {zt.v[-1]:.3f})   [Antwort: -20.425, -2.205]")
    gm = GaussMischung(zt)
    d = np.abs(gm.g0_anker - zt.anker_P) * 100
    i = int(np.argmax(d))
    print(f"G0 gegen Anker: max |Diff| = {d[i]:.4f} pp bei T = {zt.anker_T[i]:.0f}   [Antwort: 0.063 pp bei 500]")
    for T, ref in ((5000.0, "5.216"), (10000.0, "1.039")):
        print(f"G0({T:.0f}) = {100 * gm.G(T, 0.0):.4f} %   [Antwort: {ref} %]")
    n1 = {float(r["tau_us"]): r for r in csv.DictReader(N1.open(encoding="utf-8")) if r["omega"] == "11.99"}
    ergebnisse = []
    print("\n tau | T*_eigen  T*_Antw  T*_N1 (us) | P_eigen  P_Antw  P_N1 (%) | ohne Anker P | Fenster eigen (us)")
    for tau in TAUS_US:
        T, p, lo, hi = gm.optimum(tau)
        T0, p0, _, _ = gm.optimum(tau, anker=False)
        tn, pn = float(n1[tau]["T_stern_us"]), 100 * float(n1[tau]["p_min"])
        ta, pa = VORHERSAGE[tau]
        z = {"tau_us": tau, "T_eigen_us": T / EINHEITEN_PRO_US, "P_eigen": 100 * p, "T_antwort_us": ta, "P_antwort": pa,
             "T_n1_us": tn, "P_n1": pn, "T_ohne_anker_us": T0 / EINHEITEN_PRO_US, "P_ohne_anker": 100 * p0,
             "fenster_lo_us": lo / EINHEITEN_PRO_US, "fenster_hi_us": hi / EINHEITEN_PRO_US}
        ergebnisse.append(z)
        print(f"{tau:4.0f} | {z['T_eigen_us']:.4f}  {ta:.3f}  {tn:.4f} | {z['P_eigen']:.4f}  {pa:.3f}  {pn:.4f} | "
              f"{z['P_ohne_anker']:.4f} | {z['fenster_lo_us']:.3f}-{z['fenster_hi_us']:.3f}")
    if "--speichern" in sys.argv:
        ziel = ROOT / "11_Processed_Outputs" / "EXP-T1_Nachrechnung_2026-11-24"
        ziel.mkdir(parents=True, exist_ok=True)
        (ziel / "nachrechnung.json").write_text(json.dumps(
            {"B": zt.B, "v": zt.v, "G0_anker_pp_max": float(d[i]), "ergebnisse": ergebnisse}, indent=2,
            ensure_ascii=False), encoding="utf-8")
        print("gespeichert:", ziel)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
