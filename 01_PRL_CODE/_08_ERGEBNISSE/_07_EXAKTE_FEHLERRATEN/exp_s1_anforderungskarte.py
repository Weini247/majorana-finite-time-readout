"""EXP-S1: Anforderungskarte P_min(I, tau) für Boxcar unter Paritätswechseln (Etappe 7, Block B).

Spezifikation: 02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-S1_Anforderungskarte.md (registriert vor der Rechnung).
Idealisiertes Modell (symmetrische Wechsel, Pegel ±d/2, gleiche weiße Rauschdichte, kein Einschwingen): dort ist die
pfadbedingte Gauß-Mischung exakt, und P_min hängt nur von x = I·tau ab. Bauteilvergleich gegen N1/T2 (beschreibend).
Aufruf aus 01_PRL_CODE:
  python -B -m _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.exp_s1_anforderungskarte
"""
from __future__ import annotations

import csv
import json
import math
import time
import types

import numpy as np
from scipy import optimize, special, stats

from _02_AUSFUEHRUNG.telegraf_fourier import TelegrafModell, fehlerraten
from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT, neue_lauf_id, schreibe_manifest
from _08_ERGEBNISSE._05_KORREKTUR.exp_k1_decodervergleich import _git_hash, _json
from _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.t1_nachrechnung import EINHEITEN_PRO_US, GaussMischung, Zutaten

N1_LAUF, T2_LAUF = "EXP-N1_20261123T151334Z", "EXP-T2_20261124T132115Z"
X_WERTE = tuple(float(x) for x in np.logspace(0.0, 5.0, 41))
ZIELE = (1e-2, 1e-3)
G1_X, G1_H_I = (3.0, 30.0, 300.0, 3000.0), 0.002
G1_ABS, G1_REL = 2e-5, 0.01
G2_ABS, G3_ABS = 1e-9, 1e-8


def signalrate(zt) -> float:
    """I = k^2/2 mit k = d/(sqrt(D+) + sqrt(D-)) in 1/lambda0."""
    k = (zt.mu[1] - zt.mu[-1]) / (math.sqrt(zt.D[1]) + math.sqrt(zt.D[-1]))
    return 0.5 * k * k


def ideal_zutaten(I: float, D: float = 1.0):
    d = 2.0 * math.sqrt(2.0 * I * D)                  # k = d/(2 sqrt D), I = k^2/2
    return types.SimpleNamespace(mu={1: d / 2, -1: -d / 2}, D={1: D, -1: D}, A={1: 0.0, -1: 0.0},
                                 B={1: 0.0, -1: 0.0}, v={1: 0.0, -1: 0.0},
                                 anker_T=np.array([1.0e3, 2.0e3]), anker_P=np.array([1.0, 1.0]))


def minimum_ueber_T(f, T_skala: float, y_lo: float = 0.02, y_hi: float = 40.0, n: int = 90):
    """Minimum von f(T) über T = y·T_skala; log-Gitter, dann begrenzte Minimierung."""
    ys = np.geomspace(y_lo, y_hi, n)
    werte = np.array([f(y * T_skala) for y in ys])
    i = int(np.argmin(werte))
    if i in (0, n - 1):
        raise RuntimeError(f"Minimum am Rand des T-Gitters (i = {i})")
    r = optimize.minimize_scalar(lambda ly: f(math.exp(ly) * T_skala), bounds=(math.log(ys[i - 1]), math.log(ys[i + 1])),
                                 method="bounded", options={"xatol": 1e-7})
    return math.exp(r.x) * T_skala, float(r.fun)


def F_ideal(gm: GaussMischung, I: float, x: float):
    """P_min und T* im idealisierten Modell bei x = I·tau."""
    gamma = I / x
    T, p = minimum_ueber_T(lambda T: gm.G(T, gamma), 1.0 / I)
    return p, T


def asymptotik(x: float, C: float = 1.0):
    """Gl. (9)/(10) der Blindvorhersage mit delta_t = 0: (I T*, P_min)."""
    y = 0.5 * special.lambertw(2.0 * (C * x) ** 2 / math.pi).real
    return y, (y + 1.0) / (2.0 * x)


def _exakt_bauteil() -> list[dict]:
    zeilen = []
    for lauf in (N1_LAUF, T2_LAUF):
        with (PROJEKT_ROOT / "11_Processed_Outputs" / lauf / "t_stern.csv").open(encoding="utf-8") as h:
            for z in csv.DictReader(h):
                if abs(float(z["omega"]) - 11.99) < 1e-9:
                    zeilen.append({"tau_us": float(z["tau_us"]), "p_min": float(z["p_min"]),
                                   "T_stern_us": float(z["T_stern_us"]), "lauf": lauf})
    return sorted(zeilen, key=lambda z: z["tau_us"])


def bauteil_pmin(gm: GaussMischung, I: float, tau_us: float):
    return minimum_ueber_T(lambda T: gm.P(T, tau_us), 1.0 / I, y_lo=0.05, y_hi=30.0, n=60)


def main() -> int:
    t0 = time.time()
    lauf_id = neue_lauf_id("EXP-S1")
    roh, aus = PROJEKT_ROOT / "10_Raw_Outputs" / lauf_id, PROJEKT_ROOT / "11_Processed_Outputs" / lauf_id
    roh.mkdir(parents=True, exist_ok=True); aus.mkdir(parents=True, exist_ok=True)
    zt_b = Zutaten()
    I = signalrate(zt_b)                                  # 1/lambda0, Bauteilmodell
    kopf = {"lauf_id": lauf_id, "experiment": "EXP-S1", "git_head": _git_hash(), "I_lambda0": I,
            "I_pro_us": I * EINHEITEN_PRO_US, "x_werte": X_WERTE, "ziele": ZIELE, "g1_x": G1_X, "g1_h_I": G1_H_I}
    schreibe_manifest(roh, kopf)
    gm = GaussMischung(ideal_zutaten(I))
    zt_i = gm.zt
    d = zt_i.mu[1] - zt_i.mu[-1]

    # ---------------- Gates
    gates = {}
    g2 = [abs(gm.G(T, 0.0) - stats.norm.cdf(-d * math.sqrt(T) / 2.0)) for T in (500.0, 3000.0, 12000.0)]
    gates["G2"] = {"max_abs": max(g2), "ok": max(g2) < G2_ABS}
    gm2 = GaussMischung(ideal_zutaten(4.0 * I))
    p_a, _ = F_ideal(gm, I, 30.0)
    p_b, _ = F_ideal(gm2, 4.0 * I, 30.0)
    gates["G3"] = {"p_I": p_a, "p_4I": p_b, "abs": abs(p_a - p_b), "ok": abs(p_a - p_b) < G3_ABS}
    g1 = []
    h = G1_H_I / I
    for x in G1_X:
        p, T = F_ideal(gm, I, x)
        J = int(math.ceil(T / h)) + 2
        m = TelegrafModell(h=h, mu={1: np.full(J, d / 2), -1: np.full(J, -d / 2)}, gamma=np.full(J, I / x))
        Tb = round(T / h) * h
        pt = fehlerraten(m, np.ones(J), [Tb])[0].p_err
        pg = gm.G(Tb, I / x)
        tol = max(G1_ABS, G1_REL * pg)
        g1.append({"x": x, "T": Tb, "gauss": pg, "telegraf": pt, "diff": pt - pg, "tol": tol, "ok": abs(pt - pg) <= tol})
    gates["G1"] = {"punkte": g1, "ok": all(g["ok"] for g in g1)}
    gates["ok"] = all(gates[k]["ok"] for k in ("G1", "G2", "G3"))
    (aus / "gates.json").write_text(json.dumps(gates, indent=2, default=_json), encoding="utf-8")
    print("Gates:", {k: gates[k]["ok"] for k in ("G1", "G2", "G3")},
          [f"x={g['x']:g}: {g['gauss']:.6f}/{g['telegraf']:.6f}" for g in g1], flush=True)
    if not gates["ok"]:
        print("Gate verletzt: keine Karte."); schreibe_manifest(aus, {**kopf, "dauer_s": time.time() - t0})
        return 1

    # ---------------- Skalengesetz F(x)
    kurve = []
    for x in X_WERTE:
        p, T = F_ideal(gm, I, x)
        ya, pa = asymptotik(x)
        kurve.append({"x": x, "p_min": p, "IT_stern": I * T, "T_stern_tau": I * T / x, "IT_asym": ya, "p_asym": pa})
    with (aus / "skalengesetz.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(kurve[0])); w.writeheader(); w.writerows(kurve)
    lx, lp = np.log([k["x"] for k in kurve]), np.log([k["p_min"] for k in kurve])
    ziele = {}
    for ziel in ZIELE:
        f = lambda l: F_ideal(gm, I, math.exp(l))[0] - ziel
        i = int(np.argmax(lp < math.log(ziel)))
        l_ziel = optimize.brentq(f, lx[i - 1], lx[i], xtol=1e-8)
        x_z = math.exp(l_ziel)
        ziele[str(ziel)] = {"x": x_z, "tau_bauteil_us_ideal": x_z / (I * EINHEITEN_PRO_US),
                            "IT_stern": I * F_ideal(gm, I, x_z)[1]}

    # ---------------- Bauteilvergleich und Bauteil-Schätzung
    gm_b = GaussMischung(zt_b)
    vergleich = []
    for z in _exakt_bauteil():
        x = I * z["tau_us"] * EINHEITEN_PRO_US
        p_i, T_i = F_ideal(gm, I, x)
        vergleich.append({**z, "x": x, "F_ideal": p_i, "diff_exakt_minus_ideal": z["p_min"] - p_i,
                          "T_ideal_us": T_i / EINHEITEN_PRO_US})
    schaetzung = {}
    for ziel in ZIELE:
        g = lambda lt: bauteil_pmin(gm_b, I, math.exp(lt))[1] - ziel
        t_ideal = ziele[str(ziel)]["tau_bauteil_us_ideal"]
        a, b = math.log(t_ideal / 4), math.log(t_ideal * 4)
        lt = optimize.brentq(g, a, b, xtol=1e-6)
        T_st, p_st = bauteil_pmin(gm_b, I, math.exp(lt))
        schaetzung[str(ziel)] = {"tau_us": math.exp(lt), "x": I * math.exp(lt) * EINHEITEN_PRO_US,
                                 "T_stern_us": T_st / EINHEITEN_PRO_US, "anker_extrapoliert": bool(T_st > zt_b.anker_T[-1])}

    ent = {"I_pro_us": I * EINHEITEN_PRO_US, "ziele_ideal": ziele, "bauteil_vergleich": vergleich,
           "bauteil_schaetzung_extrapoliert": schaetzung,
           "asymptotik_max_rel_abw_ab_x100": max(abs(k["p_asym"] / k["p_min"] - 1) for k in kurve if k["x"] >= 100)}
    (aus / "entscheidung.json").write_text(json.dumps(ent, indent=2, default=_json), encoding="utf-8")
    schreibe_manifest(aus, {**kopf, "dauer_s": time.time() - t0})
    print(f"I = {I * EINHEITEN_PRO_US:.5f} /us")
    for k_, v in ziele.items():
        print(f"ideal: P_min = {k_}: I*tau = {v['x']:.1f}, tau(Bauteil-I) = {v['tau_bauteil_us_ideal']:.0f} us, I*T* = {v['IT_stern']:.2f}")
    for k_, v in schaetzung.items():
        print(f"Bauteil (Gl. 5, extrapoliert): P_min = {k_}: tau = {v['tau_us']:.0f} us, T* = {v['T_stern_us']:.1f} us")
    for v in vergleich:
        print(f"tau {v['tau_us']:6.1f} us  x {v['x']:7.2f}  exakt {100 * v['p_min']:.4f} %  ideal {100 * v['F_ideal']:.4f} %"
              f"  diff {100 * v['diff_exakt_minus_ideal']:+.4f} pp")
    print("Ausgabe:", aus, f"({time.time() - t0:.0f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
