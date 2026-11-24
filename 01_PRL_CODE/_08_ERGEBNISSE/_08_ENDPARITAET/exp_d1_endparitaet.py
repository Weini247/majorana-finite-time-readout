"""EXP-D1: Dekodierung der Endparität z(T) auf dem K1-Basissatz (Etappe 7, Portfolio D1).

Spezifikation: 02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-D1_Endparitaet.md (vorab registriert 2026-11-20,
Präzisierung 2026-11-23 vor der Rechnung). Keine neue Simulation: Records, Kalibrier/Test-Trennung und Labels
(Parität an den Checkpunkten) stammen aus EXP-K1.
  Bayes_End  : Filter der aktuellen Parität (paritaetswechsel.endparitaet_log_odds), Entscheidung bei P > 1/2.
  Spätfenster: Boxcar und MF_Gamma,End auf [T - w, T], w in {500, 1000, 2500, 5000, T}; Decoder, Fenster und
               Schwelle nur auf Kalibrierdaten gewählt.
Aufruf aus 01_PRL_CODE:
  python -B -u -m _08_ERGEBNISSE._08_ENDPARITAET.exp_d1_endparitaet [--probe] [--prozesse N] [--fortsetzen LAUF_ID]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
import unittest

import numpy as np
from scipy.stats import norm

from _02_AUSFUEHRUNG.homodyn_trajektorien import messkanal_rwa
from _02_AUSFUEHRUNG.paritaetswechsel import endparitaet_log_odds
from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
from _04_AUSWERTUNG_DIAGNOSTIK import decoder
from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT, neue_lauf_id, schreibe_manifest
from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF, ETA, _modell
from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import (BUDGET, EINHEITEN_PRO_US, _arbeitspunkt,
                                                                         _gewichte)
from _08_ERGEBNISSE._05_KORREKTUR.exp_k1_decodervergleich import (DT, FILTERBIN, LEBENSDAUERN_US, NTRAJ, OMEGAS,
                                                                  T_WERTE, _git_hash, _json)

K1_LAUF = "EXP-K1_20261120T115344Z"
T_BEWERTUNG = (2500.0, 5000.0, 10000.0)
FENSTER = (500.0, 1000.0, 2500.0, 5000.0)            # dazu w = T
LINEAR_END = ("bc_end", "mf_gamma_end")
ALPHA, N_VERGLEICHE, SCHWELLE_POSITIV = 0.05, 12, 0.02
BLOCK = 200
GLEICH_REL = 1e-9                                     # G2: Bayes_End = K1-Bayes ohne Wechsel
GATE_Z = 4.0


def _gamma(tau_us: float) -> float:
    return 0.0 if math.isinf(tau_us) else 1.0 / (tau_us * EINHEITEN_PRO_US)


def _fenster(T: float) -> list[float]:
    return [w for w in FENSTER if w < T] + [T]


def _lineare_scores(dY04: np.ndarray, w_nom: np.ndarray, gamma: float, dtb: float) -> dict:
    """Spätfenster-Scores je (decoder, T, w) über kumulierte Summen."""
    nb = dY04.shape[1]
    mitten = (np.arange(nb) + 0.5) * dtb
    cs_bc = np.concatenate([np.zeros((dY04.shape[0], 1)), np.cumsum(dY04, axis=1)], axis=1)
    hoch = np.exp(2.0 * gamma * mitten)                                 # w_end(t) = w_nom(t) exp(-2 Gamma (T - t))
    cs_mf = np.concatenate([np.zeros((dY04.shape[0], 1)), np.cumsum(dY04 * (w_nom * hoch)[None, :], axis=1)], axis=1)
    aus = {}
    for T in T_BEWERTUNG:
        kT = int(round(T / dtb))
        for w in _fenster(T):
            k0 = kT - int(round(w / dtb))
            aus[("bc_end", T, w)] = cs_bc[:, kT] - cs_bc[:, k0]
            aus[("mf_gamma_end", T, w)] = (cs_mf[:, kT] - cs_mf[:, k0]) * math.exp(-2.0 * gamma * T)
    return aus


def satz_rechnen(k, gamma, w_nom, roh_k1, roh, omega, tau_us, name, z0, ntraj, prozesse, fein: bool) -> dict:
    """Scores eines Record-Satzes (kal/test, Startparität z0); Zwischenspeicher in roh."""
    stamm = f"{omega}_{tau_us}_{name}_{'p' if z0 == 1 else 'm'}"
    pfad = roh / f"d1_{stamm}.npz"
    if pfad.exists():
        c = np.load(pfad, allow_pickle=True)
        return json.loads(str(c["meta"])) | {nm: c[nm] for nm in c.files if nm != "meta"}
    c = np.load(roh_k1 / f"records_{stamm}.npz")
    dY = c["dY"][:ntraj].astype(np.float64)
    labels = c["paritaet_checks"][:ntraj]
    dtb = DT * FILTERBIN
    dY04 = dY.reshape(dY.shape[0], -1, FILTERBIN).sum(axis=2)
    idx = [T_WERTE.index(T) for T in T_BEWERTUNG]
    erg = {"labels": labels[:, idx].astype(np.int8), "start": np.full(dY.shape[0], z0, np.int8)}
    for (dec, T, w), v in _lineare_scores(dY04, w_nom, gamma, dtb).items():
        erg[f"lin__{dec}__{int(T)}__{int(w)}"] = v
    meta = {}
    if name == "test":
        # K1-Bayes der Anfangsparität (Bin 0.4). Für 11.99/inf wurde in K1 keine Scoredatei gespeichert (die Scores
        # dieses ersten Punkts entstanden vor dem Score-Zwischenspeicher); dann nur die Entscheidung (+-1) aus den
        # gespeicherten K1-Fehleranzeigen (Gleichheitsregel wie decoder.fehleranzeige: plus genau bei LLR > 0).
        sc_pfad = roh_k1 / f"scores_{stamm}.npz"
        if sc_pfad.exists():
            erg["anf04"] = np.load(sc_pfad)["sc_bayes"][:ntraj][:, idx]
        else:
            fa = np.load(roh_k1 / f"fehleranzeigen_{omega}_{tau_us}.npz")
            spalten = [fa[f"bayes_T{int(T)}_{'p' if z0 == 1 else 'm'}"][:ntraj] for T in T_BEWERTUNG]
            erg["anf04"] = np.stack([np.where(f, -z0, z0) for f in spalten], axis=1).astype(float)
            meta["anf_nur_entscheidung"] = True
        teil = roh / f"d1_{stamm}_end04.npy"
        if teil.exists():
            erg["end04"] = np.load(teil)
        else:
            erg["end04"] = endparitaet_log_odds(k[1], k[-1], gamma, dY04, dtb,
                                                checkpunkte=[int(round(T / dtb)) for T in T_BEWERTUNG],
                                                block=BLOCK, prozesse=prozesse)
            np.save(teil, erg["end04"])
        if fein:
            erg["end02"] = endparitaet_log_odds(k[1], k[-1], gamma, dY, DT,
                                                checkpunkte=[int(round(T / DT)) for T in T_BEWERTUNG],
                                                block=BLOCK, prozesse=prozesse)
    np.savez(pfad, meta=json.dumps(meta), **erg)
    return meta | erg


def _verbinde(a: dict, b: dict) -> dict:
    aus = {key: np.concatenate([a[key], b[key]], axis=0) for key in a if isinstance(a[key], np.ndarray)}
    aus["anf_nur_entscheidung"] = bool(a.get("anf_nur_entscheidung") or b.get("anf_nur_entscheidung"))
    return aus


def _klassen(fa: np.ndarray, lab: np.ndarray) -> float:
    return 0.5 * (fa[lab == 1].mean() + fa[lab == -1].mean())


def _gepaart(fa: np.ndarray, fb: np.ndarray, lab: np.ndarray) -> tuple[float, float]:
    """Balancierte gepaarte Differenz P(A) - P(B), klassenstratifiziert nach z(T)."""
    d = fa.astype(float) - fb.astype(float)
    teile = [d[lab == z] for z in (1, -1)]
    delta = 0.5 * (teile[0].mean() + teile[1].mean())
    se = 0.5 * math.sqrt(sum(t.var(ddof=1) / t.size for t in teile))
    return float(delta), float(se)


def _fehler_label(score: np.ndarray, s: decoder.Schwelle, lab: np.ndarray) -> np.ndarray:
    aus = np.empty(score.size, bool)
    for z in (1, -1):
        m = lab == z
        aus[m] = decoder.fehleranzeige(score[m], s, z)
    return aus


def punkt(m, omega, tau_us, roh_k1, roh, ntraj, prozesse, fein) -> tuple[dict, list[dict], dict]:
    ap = _arbeitspunkt(omega)
    gamma = _gamma(tau_us)
    k = {z: messkanal_rwa(buendel(m, omega, ap["I0"], CUTOFF[BUDGET], paritaet=z), eta=ETA, theta=ap["theta"])[0]
         for z in (1, -1)}
    dtb = DT * FILTERBIN
    w_nom = _gewichte(k, 0.0, max(T_WERTE), dtb)
    fein = fein and not math.isinf(tau_us)
    s = {name: _verbinde(*(satz_rechnen(k, gamma, w_nom, roh_k1, roh, omega, tau_us, name, z0, ntraj, prozesse, fein)
                           for z0 in (1, -1))) for name in ("kal", "test")}
    kal, test = s["kal"], s["test"]
    zeilen, vergleich, gates = [], {}, {}
    gates["G3_labels"], gates["G4_kalibrierung"] = {}, {}
    for i, T in enumerate(T_BEWERTUNG):
        lab_k, lab_t = kal["labels"][:, i], test["labels"][:, i]
        # Auswahl nur auf Kalibrierdaten
        kandidaten = []
        for dec in LINEAR_END:
            for w in _fenster(T):
                key = f"lin__{dec}__{int(T)}__{int(w)}"
                sch = decoder.kalibriere_schwelle(kal[key][lab_k == 1], kal[key][lab_k == -1])
                p_kal = decoder.bewerte(kal[key][lab_k == 1], kal[key][lab_k == -1], sch).p_err
                f_test = _fehler_label(test[key], sch, lab_t)
                kandidaten.append((p_kal, dec, w, sch, f_test))
                zeilen.append({"omega": omega, "tau_us": tau_us, "T": T, "decoder": dec, "fenster": w,
                               "p_kal": p_kal, "p_test": _klassen(f_test, lab_t)})
        p_kal, dec_s, w_s, sch_s, f_lin = min(kandidaten, key=lambda x: x[0])
        null = decoder.Schwelle(0.0, True)
        f_end = {b: _fehler_label(test[f"end{b}"][:, i], null, lab_t) for b in ("04", "02") if f"end{b}" in test}
        prim = "02" if "02" in f_end else "04"
        f_anf = _fehler_label(test["anf04"][:, i], null, lab_t)                 # naiv: Anfangsparität als Endparität
        for b, f in f_end.items():
            zeilen.append({"omega": omega, "tau_us": tau_us, "T": T, "decoder": f"bayes_end_{b}", "fenster": T,
                           "p_kal": float("nan"), "p_test": _klassen(f, lab_t)})
        zeilen.append({"omega": omega, "tau_us": tau_us, "T": T, "decoder": "bayes_anfang_naiv", "fenster": T,
                       "p_kal": float("nan"), "p_test": _klassen(f_anf, lab_t)})
        delta, se = _gepaart(f_lin, f_end[prim], lab_t)
        rand = (0.0, 0.0)
        if "02" in f_end:
            rand = _gepaart(f_end["04"], f_end["02"], lab_t)
        vergleich[str(T)] = {"l_stern": dec_s, "fenster": w_s, "p_kal_l_stern": p_kal,
                             "p_l_stern": _klassen(f_lin, lab_t), "p_bayes_end": _klassen(f_end[prim], lab_t),
                             "bayes_bin": float(prim) / 10, "delta": delta, "se": se,
                             "rand": abs(rand[0]) + 1.959964 * rand[1], "rand_delta": rand,
                             "naiv_minus_bayes_end": _gepaart(f_anf, f_end[prim], lab_t)}
        # Gates je T
        ungerade = float(np.mean(test["labels"][:, i] != test["start"]))
        erw = 0.5 * (1 - math.exp(-2 * gamma * T))
        gates["G3_labels"][str(T)] = {"anteil": ungerade, "erwartet": erw,
                                      "z": (ungerade - erw) / math.sqrt(max(erw * (1 - erw), 1e-12) / lab_t.size)}
        P = 1.0 / (1.0 + np.exp(-test[f"end{prim}"][:, i]))
        r = (lab_t == 1).astype(float) - P
        gates["G4_kalibrierung"][str(T)] = {"mittel_P": float(P.mean()), "anteil_plus": float((lab_t == 1).mean()),
                                            "z": float(r.mean() / (r.std(ddof=1) / math.sqrt(r.size)))}
    if math.isinf(tau_us) and test["anf_nur_entscheidung"]:
        # Ersatzprüfung (Abweichung, Laufprotokoll): K1-LLR nicht gespeichert, Vergleich der Entscheidungen
        abw = int(np.sum(np.where(test["end04"] > 0, 1, -1) != test["anf04"]))
        gates["G2_gleich_k1"] = {"art": "Entscheidungen (K1-LLR nicht gespeichert)", "abweichende_entscheidungen": abw,
                                 "ok": abw == 0}
    elif math.isinf(tau_us):
        rel = np.max(np.abs(test["end04"] - test["anf04"])) / max(1.0, float(np.max(np.abs(test["anf04"]))))
        gates["G2_gleich_k1"] = {"art": "Log-Odds", "max_rel": float(rel), "ok": bool(rel < GLEICH_REL)}
    gates["ok"] = bool(gates.get("G2_gleich_k1", {"ok": True})["ok"]
                       and all(abs(v["z"]) < GATE_Z for v in gates["G3_labels"].values())
                       and all(abs(v["z"]) < GATE_Z for v in gates["G4_kalibrierung"].values()))
    return vergleich, zeilen, gates


def auswertung(vergleiche: dict, gates_ok: bool) -> dict:
    zb = norm.ppf(1 - ALPHA / N_VERGLEICHE)
    erg = {"z_bonferroni": zb, "punkte": {}}
    positiv = False
    for key, v in vergleiche.items():
        omega, tau = key.split("|")
        for T, c in v.items():
            unten = c["delta"] - zb * c["se"] - c["rand"]
            erg["punkte"][f"{key}|{T}"] = {"delta": c["delta"], "unten_bonf_mit_rand": unten,
                                            "oben_bonf_mit_rand": c["delta"] + zb * c["se"] + c["rand"]}
            if tau in ("15.0", "5.0") and unten > SCHWELLE_POSITIV:
                positiv = True
    erg["gates_ok"] = gates_ok
    erg["urteil"] = ("ungültig (Gate)" if not gates_ok else ("positiv" if positiv else "Nullresultat"))
    return erg


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--probe", action="store_true")
    ap_.add_argument("--prozesse", type=int, default=1)
    ap_.add_argument("--fortsetzen", metavar="LAUF_ID")
    args = ap_.parse_args()
    praefix = "PROBE-D1" if args.probe else "EXP-D1"
    punkte = [(11.99, 15.0)] if args.probe else [(o, t) for o in OMEGAS for t in LEBENSDAUERN_US]
    ntraj = 100 if args.probe else NTRAJ
    lauf_id = args.fortsetzen or neue_lauf_id(praefix)
    roh, aus = PROJEKT_ROOT / "10_Raw_Outputs" / lauf_id, PROJEKT_ROOT / "11_Processed_Outputs" / lauf_id
    roh_k1 = PROJEKT_ROOT / "10_Raw_Outputs" / K1_LAUF
    roh.mkdir(parents=True, exist_ok=True); aus.mkdir(parents=True, exist_ok=True)
    kopf = {"lauf_id": lauf_id, "experiment": praefix, "git_head": _git_hash(), "k1_lauf": K1_LAUF,
            "punkte": punkte, "T_bewertung": T_BEWERTUNG, "fenster": FENSTER, "ntraj": ntraj, "block": BLOCK,
            "alpha": ALPHA, "n_vergleiche": N_VERGLEICHE, "schwelle_positiv": SCHWELLE_POSITIV}
    if not args.fortsetzen:
        schreibe_manifest(roh, kopf)
    t0 = time.time()
    from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.VAL14_ENDPARITAET.val14_endparitaet import Val14Endparitaet
    r = unittest.TextTestRunner(verbosity=0).run(unittest.defaultTestLoader.loadTestsFromTestCase(Val14Endparitaet))
    orakel_ok = bool(r.wasSuccessful())
    print(f"G1 Orakel (VAL14): ok={orakel_ok}", flush=True)
    if not orakel_ok:
        return 1
    m = _modell()
    vergleiche, alle_zeilen, alle_gates = {}, [], {"G1_orakel": orakel_ok}
    for omega, tau in punkte:
        v, z, g = punkt(m, omega, tau, roh_k1, roh, ntraj, args.prozesse, fein=True)
        key = f"{omega}|{tau}"
        vergleiche[key], alle_gates[key] = v, g
        alle_zeilen += z
        with (aus / "exp_d1.csv").open("w", newline="", encoding="utf-8") as h:
            w = csv.DictWriter(h, fieldnames=list(alle_zeilen[0].keys())); w.writeheader(); w.writerows(alle_zeilen)
        (aus / "vergleiche.json").write_text(json.dumps(vergleiche, indent=2, default=_json), encoding="utf-8")
        (aus / "gates.json").write_text(json.dumps(alle_gates, indent=2, default=_json), encoding="utf-8")
        print(f"omega {omega}, tau {tau} us: {time.time() - t0:.0f} s, gates ok={g['ok']}, "
              + ", ".join(f"T={T}: Delta={c['delta']:.4f}" for T, c in v.items()), flush=True)
    gates_ok = all(g["ok"] for key, g in alle_gates.items() if isinstance(g, dict))
    (aus / "entscheidung.json").write_text(json.dumps(auswertung(vergleiche, gates_ok), indent=2, default=_json),
                                           encoding="utf-8")
    schreibe_manifest(aus, {**kopf, "dauer_s": time.time() - t0})
    print("Ausgabe:", aus)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
