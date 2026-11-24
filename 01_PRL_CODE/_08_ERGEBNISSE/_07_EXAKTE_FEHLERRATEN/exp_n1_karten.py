"""EXP-N1: Exakte Boxcar-Fehlerraten — Freigabe gegen Monte Carlo und deterministische T*(tau)-Karten (Etappe 7).

Spezifikation: 02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-N1_Score_Verteilung.md (vorab registriert 2026-11-20,
Präzisierung 2026-11-23 vor der Rechnung). Methode: _02_AUSFUEHRUNG/score_verteilung.py (gekippter Liouvillian,
Gil-Pelaez-Inversion), unabhängig vom Trajektorien-Code.
Ablauf: Vorab-Prüfungen -> Freigabe gegen die archivierten Monte-Carlo-Boxcar-Raten (E3 Lauf 2, P1) -> Karten.
Aufruf aus 01_PRL_CODE:
  python -B -u -m _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.exp_n1_karten [--probe] [--prozesse N] [--fortsetzen LAUF_ID]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import time
import unittest
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict

import numpy as np

from _02_AUSFUEHRUNG.homodyn_trajektorien import messkanal_rwa
from _02_AUSFUEHRUNG.paritaetswechsel import mittelwert_record_mit_wechsel
from _02_AUSFUEHRUNG.score_verteilung import (_momente, baue_modell, boxcar_fehlerrate_gitter,
                                              charakteristische_funktion, rauschdichte)
from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT, neue_lauf_id, schreibe_manifest
from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF, ETA, _modell
from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import BUDGET, EINHEITEN_PRO_US, _arbeitspunkt
from _08_ERGEBNISSE._05_KORREKTUR.exp_k1_decodervergleich import _git_hash, _json

OMEGA_HAUPT, OMEGA_NEBEN = 11.99, 12.01
TAU_KARTE_US = (5.0, 10.0, 15.0, 30.0, 100.0)
GROB = tuple(round(0.02 * i, 10) for i in range(1, 51))            # T / tau
GROB_OBEN = tuple(round(1.0 + 0.04 * i, 10) for i in range(1, 26))  # Randregel: bis 2 tau
GROB_UNTEN = tuple(round(0.002 * i, 10) for i in range(1, 10))     # Randregel: unter 0.02 tau
FEIN_HALB, FEIN_N, FEIN_FIT = 0.02, 41, 2                          # Feinraster +-0.02 tau (Schritt 0.001 tau)
FLACH_ABS = 0.005                                                  # flaches Fenster: P <= P_min + 0.5 pp
FAKTOR_REGEL = 1.5                                                 # Regel "T* ~ tau/3" widerlegt bei Variation > 1.5
N_K, K_SIGMA = 400, 9.0
CUTOFF_HOCH = 12
KONV_ABS = 1e-4                                                    # 0.01 pp
KONV_PUNKTE = ((11.99, math.inf, (5000.0,)), (11.99, 15.0, (5000.0, 10000.0)), (11.99, 5.0, (2500.0,)),
               (12.01, 15.0, (5000.0,)))
GUTACHTEN = ((11.99, math.inf, 2500.0, 0.1285), (11.99, math.inf, 5000.0, 0.0523),
             (11.99, 15.0, 5000.0, 0.1518), (11.99, 15.0, 10000.0, 0.1948))
GUTACHTEN_ABS = 5e-4
NORM_ABS, MOMENT_REL, VARIANZ_REL = 1e-10, 1e-4, 1e-4
E3_LAUF, P1_LAUF = "EXP-E3_20261117T194320Z", "EXP-P1_20261118T152412Z"
N_TEST_MC = 4000
FREIGABE_ANTEIL = 0.9


def _gamma(tau_us: float) -> float:
    return 0.0 if math.isinf(tau_us) else 1.0 / (tau_us * EINHEITEN_PRO_US)


def _kanaele(omega: float, cutoff: int):
    ap, mod = _arbeitspunkt(omega), _modell()
    return {z: messkanal_rwa(buendel(mod, omega, ap["I0"], cutoff, paritaet=z), eta=ETA, theta=ap["theta"])[0]
            for z in (1, -1)}


def _rechne(auftrag) -> list[dict]:
    omega, tau_us, T_werte, n_k, k_sigma, cutoff = auftrag
    k = _kanaele(omega, cutoff)
    m = baue_modell(k[1], k[-1], _gamma(tau_us))
    return [{"T": r.T, "p": r.p_err, "schwelle": r.schwelle, "mittel_p": r.mittel[1], "mittel_m": r.mittel[-1],
             "std_p": r.std[1], "std_m": r.std[-1]}
            for r in boxcar_fehlerrate_gitter(m, T_werte, n_k_basis=n_k, k_sigma=k_sigma)]


def _schluessel(auftrag) -> str:
    return hashlib.sha1(json.dumps(auftrag, default=str).encode()).hexdigest()[:16]


def ausfuehren(auftraege: list, roh, prozesse: int) -> list[list[dict]]:
    """Rechnet alle Aufträge (omega, tau_us, T_werte, n_k, k_sigma, cutoff); Ergebnisse werden in roh zwischengespeichert."""
    pfade = [roh / f"auftrag_{_schluessel(a)}.json" for a in auftraege]
    offen = [i for i, p in enumerate(pfade) if not p.exists()]
    if offen:
        if prozesse > 1 and len(offen) > 1:
            with ProcessPoolExecutor(min(prozesse, len(offen))) as ex:
                for i, erg in zip(offen, ex.map(_rechne, [auftraege[i] for i in offen])):
                    pfade[i].write_text(json.dumps({"auftrag": auftraege[i], "ergebnis": erg}, default=str),
                                        encoding="utf-8")
        else:
            for i in offen:
                pfade[i].write_text(json.dumps({"auftrag": auftraege[i], "ergebnis": _rechne(auftraege[i])},
                                               default=str), encoding="utf-8")
    return [json.loads(p.read_text(encoding="utf-8"))["ergebnis"] for p in pfade]


def _p_bei(ergebnis: list[dict], T: float) -> float:
    for r in ergebnis:
        if abs(r["T"] - T) < 1e-6:
            return r["p"]
    raise KeyError(T)


# ---------------------------------------------------------------- Vorab-Prüfungen
def vorpruefungen(roh, prozesse: int, probe: bool) -> dict:
    erg: dict = {}
    nc = CUTOFF[BUDGET]
    k = _kanaele(OMEGA_HAUPT, nc)
    m15 = baue_modell(k[1], k[-1], _gamma(15.0))
    T_m = 1000.0 if probe else 5000.0
    # Normierung phi(0) = 1
    phi0 = charakteristische_funktion(m15, np.array([0.0]), [T_m])
    abw = max(abs(phi0[z][0, 0] - 1.0) for z in (1, -1))
    erg["normierung"] = {"abweichung": float(abw), "schwelle": NORM_ABS, "ok": bool(abw < NORM_ABS)}
    # Erstes Moment mit Wechseln gegen den Mittelwert-Record der gekoppelten Mastergleichung
    h = 1e-3 / math.sqrt(T_m)
    pk = charakteristische_funktion(m15, np.array([h, 2 * h]), [T_m])
    zeiten = np.linspace(0.0, T_m, 25001)
    mom = {}
    for z in (1, -1):
        mu = _momente(pk[z][0, 0], pk[z][0, 1], h)[0]
        ref = float(np.trapezoid(mittelwert_record_mit_wechsel(k[1], k[-1], _gamma(15.0), z, zeiten), zeiten))
        mom[str(z)] = {"exakt": mu, "mastergleichung": ref, "rel": abs(mu - ref) / abs(ref)}
    erg["erstes_moment"] = {"tau_us": 15.0, "T": T_m, **mom, "schwelle": MOMENT_REL,
                            "ok": bool(all(v["rel"] < MOMENT_REL for v in mom.values()))}
    # Varianz-Steigung ohne Wechsel gegen die Rauschdichte D aus der Quanten-Regression
    m0 = baue_modell(k[1], k[-1], 0.0)
    T1, T2 = (2000.0, 4000.0) if probe else (5000.0, 10000.0)
    h = 1e-3 / math.sqrt(T2)
    pk = charakteristische_funktion(m0, np.array([h, 2 * h]), [T1, T2])
    var = {}
    for z in (1, -1):
        s1, s2 = (_momente(pk[z][i, 0], pk[z][i, 1], h)[1] for i in (0, 1))
        steigung = (s2 ** 2 - s1 ** 2) / (T2 - T1)
        D = rauschdichte(k[z]).D
        var[str(z)] = {"steigung": steigung, "D": D, "rel": abs(steigung - D) / D}
    erg["varianz"] = {"T": [T1, T2], **var, "schwelle": VARIANZ_REL,
                      "ok": bool(all(v["rel"] < VARIANZ_REL for v in var.values()))}
    # Gauß-Grenzfall: VAL12 (analytische erfc-Formel auf < 1e-6)
    from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.VAL12_SCORE_VERTEILUNG.val12_score_verteilung import Val12ScoreVerteilung
    r = unittest.TextTestRunner(verbosity=0).run(Val12ScoreVerteilung("test_gauss_grenzfall_ohne_wechsel"))
    erg["gauss_grenzfall"] = {"test": "VAL12.test_gauss_grenzfall_ohne_wechsel", "ok": bool(r.wasSuccessful())}
    # Konvergenz: Fourier-Schritt halbiert, k-Bereich x1.5, Cutoff 8 -> 12
    n_k = 100 if probe else N_K
    punkte = KONV_PUNKTE[1:2] if probe else KONV_PUNKTE
    varianten = {"basis": (n_k, K_SIGMA, nc), "dk_halb": (2 * n_k, K_SIGMA, nc),
                 "k_weit": (int(1.5 * n_k), 1.5 * K_SIGMA, nc)}
    if not probe:
        varianten["cutoff_12"] = (n_k, K_SIGMA, CUTOFF_HOCH)
    auftraege, idx = [], []
    for (om, tau, Ts) in punkte:
        for name, (nk, ks, cut) in varianten.items():
            auftraege.append((om, tau, list(Ts), nk, ks, cut)); idx.append((om, tau, name))
    res = dict(zip(idx, ausfuehren(auftraege, roh, prozesse)))
    konv, ok = [], True
    for (om, tau, Ts) in punkte:
        for T in Ts:
            basis = _p_bei(res[(om, tau, "basis")], T)
            zeile = {"omega": om, "tau_us": tau, "T": T, "basis": basis}
            for name in varianten:
                if name == "basis":
                    continue
                d = abs(_p_bei(res[(om, tau, name)], T) - basis)
                zeile[name] = d
                ok &= d < KONV_ABS
            konv.append(zeile)
    erg["konvergenz"] = {"punkte": konv, "schwelle": KONV_ABS, "ok": bool(ok)}
    # Gegenprobe des Gutachtens
    auftraege = [(11.99, math.inf, [2500.0, 5000.0], n_k, K_SIGMA, nc), (11.99, 15.0, [5000.0, 10000.0], n_k, K_SIGMA, nc)]
    r_inf, r_15 = ausfuehren(auftraege, roh, prozesse)
    gut, ok = [], True
    for om, tau, T, ref in GUTACHTEN:
        p = _p_bei(r_inf if math.isinf(tau) else r_15, T)
        gut.append({"omega": om, "tau_us": tau, "T": T, "exakt": p, "gutachten": ref, "abw": abs(p - ref)})
        ok &= abs(p - ref) < GUTACHTEN_ABS
    erg["gutachten"] = {"werte": gut, "schwelle": GUTACHTEN_ABS, "ok": bool(ok)}
    erg["ok"] = all(v["ok"] for v in erg.values() if isinstance(v, dict))
    return erg


# ---------------------------------------------------------------- Freigabe gegen Monte Carlo
def _wilson(p: float, n: int, z: float = 1.959964) -> tuple[float, float]:
    mitte = (p + z * z / (2 * n)) / (1 + z * z / n)
    breite = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return mitte - breite, mitte + breite


def mc_punkte() -> list[dict]:
    pts = []
    with (PROJEKT_ROOT / "11_Processed_Outputs" / E3_LAUF / "exp_e3.csv").open(encoding="utf-8") as h:
        for r in csv.DictReader(h):
            pts.append({"quelle": "E3", "omega": float(r["omega"]), "tau_us": math.inf, "T": float(r["T"]),
                        "p_mc": float(r["bc_p"]), "lo": float(r["bc_lo"]), "hi": float(r["bc_hi"]),
                        "I0_csv": float(r["I0"]), "theta_csv": float(r["theta"])})
    with (PROJEKT_ROOT / "11_Processed_Outputs" / P1_LAUF / "exp_p1.csv").open(encoding="utf-8") as h:
        for r in csv.DictReader(h):
            if r["decoder"] == "bc":
                pts.append({"quelle": "P1", "omega": OMEGA_HAUPT, "tau_us": float(r["lebensdauer_us"]),
                            "T": float(r["T"]), "p_mc": float(r["p_test"]), "lo": float(r["lo"]),
                            "hi": float(r["hi"])})
    return pts


def freigabe(vorab_ok: bool, roh, prozesse: int, probe: bool) -> tuple[dict, list[dict]]:
    pts = mc_punkte()
    if probe:
        pts = [p for p in pts if p["quelle"] == "P1" and p["tau_us"] == 15.0]
    gruppen: dict = {}
    for p in pts:
        gruppen.setdefault((p["omega"], p["tau_us"]), set()).add(p["T"])
    schl = sorted(gruppen, key=lambda x: (x[0], -x[1] if math.isinf(x[1]) else x[1]))
    n_k = 100 if probe else N_K
    auftraege = [(om, tau, sorted(gruppen[(om, tau)]), n_k, K_SIGMA, CUTOFF[BUDGET]) for om, tau in schl]
    res = dict(zip(schl, ausfuehren(auftraege, roh, prozesse)))
    zeilen, drin = [], 0
    for p in pts:
        pe = _p_bei(res[(p["omega"], p["tau_us"])], p["T"])
        lo95, hi95 = _wilson(p["p_mc"], N_TEST_MC)
        innen = p["lo"] <= pe <= p["hi"]
        drin += innen
        se = math.sqrt(max(pe * (1 - pe), 1e-12) / N_TEST_MC)
        z = {"quelle": p["quelle"], "omega": p["omega"], "tau_us": p["tau_us"], "T": p["T"], "p_mc": p["p_mc"],
             "lo": p["lo"], "hi": p["hi"], "p_exakt": pe, "innerhalb": innen,
             "innerhalb_95_ungekorrigiert": lo95 <= pe <= hi95, "z": (p["p_mc"] - pe) / se}
        if "I0_csv" in p:
            ap = _arbeitspunkt(p["omega"])
            z["arbeitspunkt_gleich"] = (abs(ap["I0"] - p["I0_csv"]) <= 1e-9 * abs(p["I0_csv"])
                                        and abs(ap["theta"] - p["theta_csv"]) <= 1e-9)
        zeilen.append(z)
    anteil = drin / len(zeilen)
    ap_ok = all(z.get("arbeitspunkt_gleich", True) for z in zeilen)
    zs = np.array([z["z"] for z in zeilen])
    erg = {"punkte": len(zeilen), "innerhalb": drin, "anteil": anteil, "schwelle": FREIGABE_ANTEIL,
           "innerhalb_95_ungekorrigiert": int(sum(z["innerhalb_95_ungekorrigiert"] for z in zeilen)),
           "z_mittel": float(zs.mean()), "z_std": float(zs.std(ddof=1)) if zs.size > 1 else 0.0,
           "arbeitspunkte_gleich": ap_ok, "vorab_ok": vorab_ok,
           "freigegeben": bool(vorab_ok and ap_ok and anteil >= FREIGABE_ANTEIL)}
    return erg, zeilen


# ---------------------------------------------------------------- Karten
def _parabel_minimum(g: np.ndarray, p: np.ndarray) -> float:
    i = int(np.argmin(p))
    a, b = max(0, i - FEIN_FIT), min(len(g), i + FEIN_FIT + 1)
    if b - a < 3:
        return float(g[i])
    c2, c1, _ = np.polyfit(g[a:b], p[a:b], 2)
    if c2 <= 0:
        return float(g[i])
    x = -c1 / (2 * c2)
    return float(x) if g[a] <= x <= g[b - 1] else float(g[i])


def _flaches_fenster(g: np.ndarray, p: np.ndarray, pmin: float):
    grenze = pmin + FLACH_ABS
    i = int(np.argmin(p))
    lo = hi = None
    for j in range(i, 0, -1):
        if p[j - 1] > grenze:
            lo = g[j - 1] + (grenze - p[j - 1]) * (g[j] - g[j - 1]) / (p[j] - p[j - 1]); break
    for j in range(i, len(g) - 1):
        if p[j + 1] > grenze:
            hi = g[j] + (grenze - p[j]) * (g[j + 1] - g[j]) / (p[j + 1] - p[j]); break
    return lo, hi


def karten(roh, prozesse: int, probe: bool, *, omegas=None, taus=None) -> tuple[list[dict], list[dict]]:
    """Karten nach dem N1-Verfahren; omegas/taus nur für Folgeexperimente (EXP-T2) überschreiben."""
    if omegas is None:
        omegas = (OMEGA_HAUPT,) if probe else (OMEGA_HAUPT, OMEGA_NEBEN)
    if taus is None:
        taus = (15.0,) if probe else TAU_KARTE_US
    grob = tuple(round(0.1 * i, 10) for i in range(1, 11)) if probe else GROB
    n_k = 100 if probe else N_K
    nc = CUTOFF[BUDGET]
    schl = [(om, tau) for om in omegas for tau in taus]

    def T_aus(tau, gs):
        return [float(g * tau * EINHEITEN_PRO_US) for g in gs]

    raster = {s: list(grob) for s in schl}
    res = dict(zip(schl, ausfuehren([(om, tau, T_aus(tau, grob), n_k, K_SIGMA, nc) for om, tau in schl],
                                    roh, prozesse)))
    rand = {s: [] for s in schl}
    for _ in range(2):                                   # Randregel: höchstens je eine Erweiterung nach oben/unten
        neu = {}
        for s in schl:
            p = [r["p"] for r in res[s]]
            i = int(np.argmin(p))
            if i == len(p) - 1 and "oben" not in rand[s] and not probe:
                neu[s] = ("oben", GROB_OBEN)
            elif i == 0 and "unten" not in rand[s] and not probe:
                neu[s] = ("unten", GROB_UNTEN)
        if not neu:
            break
        erw = ausfuehren([(s[0], s[1], T_aus(s[1], gs), n_k, K_SIGMA, nc) for s, (_, gs) in neu.items()], roh, prozesse)
        for (s, (seite, gs)), e in zip(neu.items(), erw):
            rand[s].append(seite)
            raster[s] = sorted(set(raster[s]) | set(gs))
            res[s] = sorted(res[s] + e, key=lambda r: r["T"])
    zeilen = []
    for s in schl:
        for r in res[s]:
            zeilen.append({"raster": "grob", "omega": s[0], "tau_us": s[1], "T": r["T"],
                           "T_us": r["T"] / EINHEITEN_PRO_US, "T_tau": r["T"] / (s[1] * EINHEITEN_PRO_US),
                           "p": r["p"], "schwelle": r["schwelle"]})
    # Feinraster um das Grobminimum
    fein_auftraege, fein_g = [], {}
    for s in schl:
        g = np.array([r["T"] / (s[1] * EINHEITEN_PRO_US) for r in res[s]])
        gc = float(g[int(np.argmin([r["p"] for r in res[s]]))])
        gf = np.round(gc + np.linspace(-FEIN_HALB, FEIN_HALB, FEIN_N), 10)
        gf = gf[gf > 0]
        fein_g[s] = gf
        fein_auftraege.append((s[0], s[1], T_aus(s[1], gf), n_k, K_SIGMA, nc))
    fein = dict(zip(schl, ausfuehren(fein_auftraege, roh, prozesse)))
    stern = []
    for s in schl:
        g = np.array([r["T"] / (s[1] * EINHEITEN_PRO_US) for r in fein[s]])
        p = np.array([r["p"] for r in fein[s]])
        for r, gg in zip(fein[s], g):
            zeilen.append({"raster": "fein", "omega": s[0], "tau_us": s[1], "T": r["T"],
                           "T_us": r["T"] / EINHEITEN_PRO_US, "T_tau": gg, "p": r["p"], "schwelle": r["schwelle"]})
        g_stern = _parabel_minimum(g, p)
        gg_grob = np.array([r["T"] / (s[1] * EINHEITEN_PRO_US) for r in res[s]])
        pp_grob = np.array([r["p"] for r in res[s]])
        lo, hi = _flaches_fenster(gg_grob, pp_grob, float(p.min()))
        i_f = int(np.argmin(p))
        stern.append({"omega": s[0], "tau_us": s[1], "T_stern": g_stern * s[1] * EINHEITEN_PRO_US,
                      "T_stern_us": g_stern * s[1], "T_stern_tau": g_stern, "p_min": float(p.min()),
                      "flach_lo_tau": lo, "flach_hi_tau": hi, "rand_erweitert": "+".join(rand[s]),
                      "fein_minimum_am_rand": bool(i_f in (0, len(p) - 1))})
    return zeilen, stern


def karten_konvergenz(stern: list[dict], roh, prozesse: int, probe: bool, *, taus_konv=None) -> dict:
    n_k = 100 if probe else N_K
    if taus_konv is None:
        taus_konv = (15.0,) if probe else (5.0, 100.0)
    wahl = [s for s in stern if s["omega"] == OMEGA_HAUPT and s["tau_us"] in taus_konv]
    varianten = {"basis": (n_k, K_SIGMA), "dk_halb": (2 * n_k, K_SIGMA), "k_weit": (int(1.5 * n_k), 1.5 * K_SIGMA)}
    auftraege, idx = [], []
    for s in wahl:
        for name, (nk, ks) in varianten.items():
            auftraege.append((s["omega"], s["tau_us"], [s["T_stern"]], nk, ks, CUTOFF[BUDGET])); idx.append((s["tau_us"], name))
    res = dict(zip(idx, ausfuehren(auftraege, roh, prozesse)))
    punkte, ok = [], True
    for s in wahl:
        b = res[(s["tau_us"], "basis")][0]["p"]
        z = {"tau_us": s["tau_us"], "T_stern": s["T_stern"], "basis": b}
        for name in ("dk_halb", "k_weit"):
            z[name] = abs(res[(s["tau_us"], name)][0]["p"] - b)
            ok &= z[name] < KONV_ABS
        punkte.append(z)
    return {"punkte": punkte, "schwelle": KONV_ABS, "ok": bool(ok)}


def entscheidung(stern: list[dict]) -> dict:
    erg = {}
    for om in sorted({s["omega"] for s in stern}):
        ss = sorted((s for s in stern if s["omega"] == om), key=lambda s: s["tau_us"])
        r = np.array([s["T_stern_tau"] for s in ss])
        tau = np.array([s["tau_us"] for s in ss])
        faktor = float(r.max() / r.min())
        c = float(np.exp(np.mean(np.log(r))))
        alpha = float(np.polyfit(np.log(tau), np.log(r * tau), 1)[0]) if len(ss) > 1 else float("nan")
        erg[str(om)] = {"T_stern_tau": dict(zip(map(str, tau), r.tolist())), "variationsfaktor": faktor,
                        "c_geometrisch": c, "exponent_alpha": alpha,
                        "regel_widerlegt": bool(faktor > FAKTOR_REGEL),
                        "tau_drittel_bestaetigt": bool(faktor <= FAKTOR_REGEL and 1 / 4.5 <= c <= 1 / 2),
                        "rand_oder_fein_am_rand": [s["tau_us"] for s in ss
                                                   if s["rand_erweitert"] or s["fein_minimum_am_rand"]]}
    erg["entscheidend"] = str(OMEGA_HAUPT)
    return erg


def _csv(pfad, zeilen: list[dict]) -> None:
    with pfad.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(zeilen[0].keys())); w.writeheader(); w.writerows(zeilen)


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--probe", action="store_true")
    ap_.add_argument("--prozesse", type=int, default=1)
    ap_.add_argument("--fortsetzen", metavar="LAUF_ID")
    args = ap_.parse_args()
    if args.prozesse > 1:
        for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ[v] = "1"                       # gilt für die Arbeitsprozesse (spawn)
    praefix = "PROBE-N1" if args.probe else "EXP-N1"
    lauf_id = args.fortsetzen or neue_lauf_id(praefix)
    roh, aus = PROJEKT_ROOT / "10_Raw_Outputs" / lauf_id, PROJEKT_ROOT / "11_Processed_Outputs" / lauf_id
    roh.mkdir(parents=True, exist_ok=True); aus.mkdir(parents=True, exist_ok=True)
    kopf = {"lauf_id": lauf_id, "experiment": praefix, "git_head": _git_hash(), "omegas": [OMEGA_HAUPT, OMEGA_NEBEN],
            "tau_karte_us": TAU_KARTE_US, "grob_T_tau": GROB, "fein": [FEIN_HALB, FEIN_N, FEIN_FIT], "n_k": N_K,
            "k_sigma": K_SIGMA, "cutoff": CUTOFF[BUDGET], "cutoff_hoch": CUTOFF_HOCH, "e3_lauf": E3_LAUF,
            "p1_lauf": P1_LAUF, "eta": ETA, "budget": BUDGET, "modell": asdict(_modell())}
    if not args.fortsetzen:
        schreibe_manifest(roh, kopf)
    t0 = time.time()
    vp = vorpruefungen(roh, args.prozesse, args.probe)
    (aus / "vorpruefungen.json").write_text(json.dumps(vp, indent=2, default=_json), encoding="utf-8")
    print(f"Vorab-Prüfungen: ok={vp['ok']} ({time.time() - t0:.0f} s)", flush=True)
    fg, zeilen = freigabe(vp["ok"], roh, args.prozesse, args.probe)
    _csv(aus / "freigabe.csv", zeilen)
    print(f"Freigabe: {fg['innerhalb']}/{fg['punkte']} innerhalb, freigegeben={fg['freigegeben']} "
          f"({time.time() - t0:.0f} s)", flush=True)
    ent = {"vorpruefungen_ok": vp["ok"], "freigabe": fg}
    if fg["freigegeben"]:
        kz, stern = karten(roh, args.prozesse, args.probe)
        _csv(aus / "karten.csv", kz); _csv(aus / "t_stern.csv", stern)
        ent["karten_konvergenz"] = karten_konvergenz(stern, roh, args.prozesse, args.probe)
        ent["karten"] = entscheidung(stern)
        print(f"Karten fertig ({time.time() - t0:.0f} s)", flush=True)
    else:
        print("Benchmark nicht freigegeben: keine Karten (Ursache klären)", flush=True)
    (aus / "entscheidung.json").write_text(json.dumps(ent, indent=2, default=_json), encoding="utf-8")
    schreibe_manifest(aus, {**kopf, "dauer_s": time.time() - t0})
    print("Ausgabe:", aus)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
