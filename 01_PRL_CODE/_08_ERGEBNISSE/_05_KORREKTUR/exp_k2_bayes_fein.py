"""EXP-K2: Bayes-Filter auf Filterbin 0.2 an allen EXP-K1-Punkten (Etappe 7, Folgelauf zu K1-A).

Spezifikation: 02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-K2_Bayes_Filterbin_fein.md (vorab registriert).
Nutzt nur die gespeicherten K1-Testrecords; T*_Bayes, L* und die linearen Fehleranzeigen kommen aus K1.
Aufruf aus 01_PRL_CODE:  python -B -u -m _08_ERGEBNISSE._05_KORREKTUR.exp_k2_bayes_fein --k1 <K1-LAUF_ID>
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time

import numpy as np
from scipy.stats import norm

from _02_AUSFUEHRUNG import homodyn_trajektorien as ht
from _02_AUSFUEHRUNG.homodyn_trajektorien import messkanal_rwa
from _02_AUSFUEHRUNG.paritaetswechsel import log_likelihood_quotient_mit_wechsel
from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT, neue_lauf_id, schreibe_manifest
from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF, ETA, _modell
from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import BUDGET, EINHEITEN_PRO_US, _arbeitspunkt
from _08_ERGEBNISSE._05_KORREKTUR.exp_k1_decodervergleich import (BLOCK, PROZ, _energie_nulltest, _gepaart, _git_hash,
                                                                  _json)

ALPHA = 0.05
PRIMAER = "12.01|15.0"
VERGLEICH_N = 20                     # Gate: Neurechnung gegen übernommene bayes_fein-Scores


def _lade_fehler(roh_k1, omega, ld, d, T):
    c = np.load(roh_k1 / f"fehleranzeigen_{omega}_{ld}.npz")
    return {z: c[f"{d}_T{int(T)}_{'p' if z == 1 else 'm'}"] for z in (1, -1)}


def punkt(m, omega, ld, man_k1, v_k1, roh_k1, roh, neu=False):
    T_werte, dt = list(man_k1["T_werte"]), float(man_k1["dt"])
    ap = _arbeitspunkt(omega)
    gamma = 0.0 if math.isinf(ld) else 1.0 / (ld * EINHEITEN_PRO_US)
    k = {z: messkanal_rwa(buendel(m, omega, ap["I0"], CUTOFF[BUDGET], paritaet=z), eta=ETA, theta=ap["theta"])[0]
         for z in (1, -1)}
    checks = [int(round(T / dt)) for T in T_werte]
    llr, nulltest, vergleich_rel = {}, None, None
    for z in (1, -1):
        stamm = f"{omega}_{ld}_test_{'p' if z == 1 else 'm'}"
        sc_pfad = roh_k1 / f"scores_{stamm}.npz"          # fehlt bei K1-Punkt 1 (vor dem Score-Cache gerechnet)
        fein_alt = np.load(sc_pfad)["sc_bayes_fein"] if sc_pfad.exists() and "sc_bayes_fein" in np.load(sc_pfad).files else None
        pfad = roh / f"scores02_{stamm}.npy"
        if pfad.exists():
            llr[z] = np.load(pfad)
        elif fein_alt is not None and not neu:
            llr[z] = fein_alt
        else:
            dY = np.load(roh_k1 / f"records_{stamm}.npz")["dY"].astype(np.float64)
            llr[z] = log_likelihood_quotient_mit_wechsel(k[1], k[-1], gamma, dY, dt, checkpunkte=checks,
                                                         block=BLOCK, prozesse=PROZ)
            np.save(pfad, llr[z])
            del dY
        if z == 1:
            dY = np.load(roh_k1 / f"records_{stamm}.npz")["dY"].astype(np.float64)
            nulltest = _energie_nulltest(k[-1], dY[:50, :500], dt)
            if fein_alt is not None:
                kontrolle = log_likelihood_quotient_mit_wechsel(k[1], k[-1], gamma, dY[:VERGLEICH_N], dt, checkpunkte=checks,
                                                          block=BLOCK, prozesse=1)
                alt = fein_alt[:VERGLEICH_N]
                vergleich_rel = float(np.max(np.abs(kontrolle - alt)) / max(np.max(np.abs(alt)), 1e-300))
            del dY

    ib = T_werte.index(float(v_k1["T_stern"]["bayes"]))
    l_stern = v_k1["l_stern"]
    il = T_werte.index(float(v_k1["T_stern"][l_stern]))
    f02 = [{z: ~(llr[z][:, i] > 0.0) if z == 1 else (llr[z][:, i] > 0.0) for z in (1, -1)} for i in range(len(T_werte))]
    f04_ib = _lade_fehler(roh_k1, omega, ld, "bayes", T_werte[ib])
    f_l = _lade_fehler(roh_k1, omega, ld, l_stern, T_werte[il])
    np.savez_compressed(roh / f"fehleranzeigen02_{omega}_{ld}.npz",
                        **{f"bayes02_T{int(T_werte[i])}_{'p' if z == 1 else 'm'}": f02[i][z]
                           for i in range(len(T_werte)) for z in (1, -1)})
    zeilen = [{"omega": omega, "lebensdauer_us": ld, "T": T, "T_us": T / EINHEITEN_PRO_US, "decoder": "bayes02",
               "p_test": 0.5 * (f02[i][1].mean() + f02[i][-1].mean()), "T_stern": T_werte[ib]}
              for i, T in enumerate(T_werte)]
    vergleich = {
        "l_stern": l_stern, "T_stern_bayes": T_werte[ib], "T_stern_lstern": T_werte[il],
        "K2B_delta_Lstern_minus_bayes02": _gepaart(f_l, f02[ib]),
        "rand_bayes04_minus_bayes02": _gepaart(f04_ib, f02[ib]),
        "K2C_bayes02_T10000_minus_Tstern": _gepaart(f02[-1], f02[ib]),
    }
    llr_mittel = {z: float(np.mean(llr[z][:, -1])) for z in (1, -1)}
    gates = {"llr_vorzeichen": bool(llr_mittel[1] > 0 > llr_mittel[-1]), "llr_mittel": llr_mittel,
             "energie_nulltest_max": nulltest, "uebernahme_rel": vergleich_rel}
    gates["ok"] = bool(gates["llr_vorzeichen"] and nulltest < 1e-8 and (vergleich_rel is None or vergleich_rel < 1e-9))
    return zeilen, vergleich, gates


def auswertung(vergleiche: dict) -> dict:
    n = len(vergleiche)
    z1, zb, zc, za = norm.ppf(1 - ALPHA), norm.ppf(1 - ALPHA / n), norm.ppf(1 - ALPHA / (n * 4)), norm.ppf(1 - ALPHA / 2)
    erg = {"K2B": {}, "K2C": {}}
    for key, v in vergleiche.items():
        dlt, se = v["K2B_delta_Lstern_minus_bayes02"]
        da, sa = v["rand_bayes04_minus_bayes02"]
        r = abs(da) + za * sa
        erg["K2B"][key] = {"l_stern": v["l_stern"], "delta": dlt, "se": se, "rand": r,
                           "unten_primaer": dlt - z1 * se - r, "unten_bonf": dlt - zb * se - r,
                           "oben_bonf": dlt + zb * se + r}
        a, s = v["K2C_bayes02_T10000_minus_Tstern"]
        erg["K2C"][key] = {"delta": a, "unten": a - zc * s, "oben": a + zc * s,
                           "urteil": "Anstieg" if a - zc * s > 0 else ("flach" if a + zc * s < 0.01 else "unentschieden")}
    prim = erg["K2B"].get(PRIMAER)
    erg["K2B_urteil"] = {
        "bayes_vorteil_primaer": bool(prim and prim["unten_primaer"] > 0),
        "bayes_vorteil_ueber_2pp_primaer": bool(prim and prim["unten_primaer"] > 0.02),
        "aequivalenz_unter_2pp_alle": all(e["oben_bonf"] < 0.02 for e in erg["K2B"].values()),
    }
    return erg


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--k1", required=True, metavar="K1_LAUF_ID")
    ap_.add_argument("--fortsetzen", metavar="LAUF_ID")
    ap_.add_argument("--neu", action="store_true", help="nur Probe: bayes_fein nicht übernehmen, neu rechnen")
    args = ap_.parse_args()
    if ht.SCHEMA_STANDARD != "symmetrisch":
        raise SystemExit("EXP-K2 ist für das Schema 'symmetrisch' registriert")
    roh_k1, aus_k1 = PROJEKT_ROOT / "10_Raw_Outputs" / args.k1, PROJEKT_ROOT / "11_Processed_Outputs" / args.k1
    man_k1 = json.loads((roh_k1 / "manifest.json").read_text(encoding="utf-8"))
    v_k1 = json.loads((aus_k1 / "vergleiche.json").read_text(encoding="utf-8"))
    praefix = "PROBE-K2" if args.k1.startswith("PROBE") else "EXP-K2"
    lauf_id = args.fortsetzen or neue_lauf_id(praefix)
    roh, aus = PROJEKT_ROOT / "10_Raw_Outputs" / lauf_id, PROJEKT_ROOT / "11_Processed_Outputs" / lauf_id
    roh.mkdir(parents=True, exist_ok=True); aus.mkdir(parents=True, exist_ok=True)
    if not args.fortsetzen:
        schreibe_manifest(roh, {"lauf_id": lauf_id, "experiment": praefix, "git_head": _git_hash(), "k1_lauf": args.k1,
                                "schema": ht.SCHEMA_STANDARD, "filterbin_dt": man_k1["dt"], "ntraj": man_k1["ntraj"], "neu": args.neu})
    m = _modell()
    alle, vergleiche, gates = [], {}, {}
    for w in man_k1["omegas"]:
        for ld_s in man_k1["lebensdauern_us"]:
            ld = float(ld_s)
            key = f"{float(w)}|{ld}"
            t0 = time.time()
            z, v, g = punkt(m, float(w), ld, man_k1, v_k1[key], roh_k1, roh, args.neu)
            alle += z; vergleiche[key] = v; gates[key] = g
            with (aus / "exp_k2.csv").open("w", newline="", encoding="utf-8") as h:
                wtr = csv.DictWriter(h, fieldnames=list(alle[0].keys())); wtr.writeheader(); wtr.writerows(alle)
            (aus / "vergleiche.json").write_text(json.dumps(vergleiche, indent=2, default=_json), encoding="utf-8")
            (aus / "gates.json").write_text(json.dumps(gates, indent=2, default=_json), encoding="utf-8")
            print(f"omega {w}, tau {ld} us: {time.time() - t0:.0f} s, gates ok={g['ok']}, "
                  f"Delta={v['K2B_delta_Lstern_minus_bayes02']}, Rand={v['rand_bayes04_minus_bayes02']}", flush=True)
    if all(g["ok"] for g in gates.values()):
        (aus / "entscheidung.json").write_text(json.dumps(auswertung(vergleiche), indent=2, default=_json), encoding="utf-8")
    else:
        print("Gültigkeitsgate verletzt: keine Auswertung (siehe gates.json)", flush=True)
    print("Ausgabe:", aus)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
