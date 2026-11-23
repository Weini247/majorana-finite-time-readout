"""EXP-K1: Decodervergleich mit eichinvariantem Filter und gepaarter Statistik (Etappe 7, K-4).

Spezifikation: 02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-K1_Decodervergleich_korrigiert.md (vorab registriert).
Erzeugt zugleich den Basissatz (Records auf Binbreite 0.2, float32) für EXP-D1 und spätere Replays (D2, D5).
Aufruf aus 01_PRL_CODE:  python -B -u -m _08_ERGEBNISSE._05_KORREKTUR.exp_k1_decodervergleich [--probe]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import time
from dataclasses import asdict

import numpy as np
import qutip as qt
from scipy.stats import norm

from _02_AUSFUEHRUNG import homodyn_trajektorien as ht
from _02_AUSFUEHRUNG.homodyn_trajektorien import Messkanal, messkanal_rwa
from _02_AUSFUEHRUNG.paritaetswechsel import log_likelihood_quotient_mit_wechsel, trajektorien_mit_wechsel
from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
from _04_AUSWERTUNG_DIAGNOSTIK import decoder
from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT, neue_lauf_id, schreibe_manifest
from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF, ETA, _modell
from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import (BUDGET, E2, EINHEITEN_PRO_US, _arbeitspunkt,
                                                                         _gewichte)

OMEGAS = (11.99, 12.01)
LEBENSDAUERN_US = (math.inf, 15.0, 5.0)
T_WERTE = (500.0, 1000.0, 2500.0, 5000.0, 7500.0, 10000.0)
DT, FILTERBIN, NTRAJ, PROZ, BLOCK = 0.2, 2, 2000, 6, 200      # Records auf dt = 0.2 gespeichert, Filter auf 0.4
SEED_BASIS = 8000
FEIN_PUNKTE = {(12.01, 15.0), (11.99, 15.0)}                   # K1-A: Bayes zusätzlich auf Filterbin 0.2
LINEAR = ("mf_nom", "mf_gamma", "bc")
ALPHA = 0.05


def _json(o):
    return o.item() if hasattr(o, "item") else str(o)


def _git_hash() -> str:
    try:
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=PROJEKT_ROOT, capture_output=True, text=True).stdout.strip()
    except OSError:
        return "unbekannt"


def _fehler(score, z, s: decoder.Schwelle):
    """Fehleranzeige je Record, Gleichheitsregel wie decoder.bewerte."""
    plus = (score > s.wert) if s.plus_oben else (score < s.wert)
    return ~plus if z == 1 else plus


def _gepaart(fa, fb):
    """Balancierte gepaarte Differenz P(A) - P(B) mit klassenstratifiziertem Standardfehler. fa/fb: {z: bool-Array}."""
    d = {z: fa[z].astype(float) - fb[z].astype(float) for z in (1, -1)}
    delta = 0.5 * (d[1].mean() + d[-1].mean())
    se = 0.5 * math.sqrt(d[1].var(ddof=1) / d[1].size + d[-1].var(ddof=1) / d[-1].size)
    return float(delta), float(se)


def _energie_nulltest(k_minus: Messkanal, dY, dtb):
    verschoben = Messkanal(H=k_minus.H + 2.0 * qt.qeye(k_minus.H.dims[0]), unbeobachtet=k_minus.unbeobachtet,
                           beobachtet=k_minus.beobachtet, rho0=k_minus.rho0)
    l1 = ht.log_likelihood_quotient(k_minus, verschoben, dY, dtb)
    return float(np.max(np.abs(l1)))


def punkt(m, omega, lebensdauer_us, seed, T_werte, ntraj, roh, fein):
    ap = _arbeitspunkt(omega)
    gamma = 0.0 if math.isinf(lebensdauer_us) else 1.0 / (lebensdauer_us * EINHEITEN_PRO_US)
    k = {z: messkanal_rwa(buendel(m, omega, ap["I0"], CUTOFF[BUDGET], paritaet=z), eta=ETA, theta=ap["theta"])[0]
         for z in (1, -1)}
    T_max, dtb = max(T_werte), DT * FILTERBIN
    checks = [int(round(T / dtb)) for T in T_werte]                  # in Filterbins (0.4)
    checks_fein = [2 * c for c in checks]                            # in Recordbins (0.2)
    w_nom = _gewichte(k, 0.0, T_max, dtb)
    w_gam = w_nom if gamma == 0.0 else _gewichte(k, gamma, T_max, dtb)

    def satz(seed_satz, name):
        """Records je Startparität -> Scores. Wiederaufnahmefest: gespeicherte Scores werden übernommen,
        gespeicherte Records (float32) ersetzen die Simulation (Neustart nach Abbruch, 2026-11-21)."""
        aus = {}
        for z in (1, -1):
            stamm = f"{omega}_{lebensdauer_us}_{name}_{'p' if z == 1 else 'm'}"
            rec_pfad, sc_pfad = roh / f"records_{stamm}.npz", roh / f"scores_{stamm}.npz"
            if sc_pfad.exists():
                c = np.load(sc_pfad)
                sc = {nm[3:]: c[nm] for nm in c.files if nm.startswith("sc_")}
                nt = float(c["nulltest"])
                aus[z] = {"scores": sc, "par_check": c["par_check"], "nulltest": None if math.isnan(nt) else nt}
                continue
            if rec_pfad.exists():
                c = np.load(rec_pfad)
                dY, par_check = c["dY"].astype(np.float64), c["paritaet_checks"]
                if dY.shape != (ntraj, int(round(T_max / DT))) or int(c["seed"]) != seed_satz + z:
                    raise SystemExit(f"gespeicherte Records passen nicht: {rec_pfad.name}")
            else:
                r = trajektorien_mit_wechsel(k[1], k[-1], gamma_qp=gamma, start=z, T=T_max, dt=DT, ntraj=ntraj,
                                             seed=seed_satz + z, bin_schritte=1, block=BLOCK, prozesse=PROZ)
                par_check = r.paritaet_bins[:, [c_ - 1 for c_ in checks_fein]]
                np.savez_compressed(rec_pfad, dY=r.dY_bins.astype(np.float32), paritaet_checks=par_check, start=z,
                                    seed=seed_satz + z, dt=DT, T_werte=np.array(T_werte))
                dY = r.dY_bins.astype(np.float32).astype(np.float64)     # wie beim Wiederaufnehmen: aus float32
                del r
            dY04 = dY.reshape(ntraj, -1, FILTERBIN).sum(axis=2)
            starts = [0] + checks[:-1]
            sc = {}
            for nm, w in (("mf_nom", w_nom), ("mf_gamma", w_gam), ("bc", None)):
                x = dY04[:, :checks[-1]] if w is None else dY04[:, :checks[-1]] * w[None, :checks[-1]]
                sc[nm] = np.cumsum(np.add.reduceat(x, starts, axis=1), axis=1)
            sc["bayes"] = log_likelihood_quotient_mit_wechsel(k[1], k[-1], gamma, dY04, dtb, checkpunkte=checks,
                                                              block=BLOCK, prozesse=PROZ)
            if fein and name == "test":
                sc["bayes_fein"] = log_likelihood_quotient_mit_wechsel(k[1], k[-1], gamma, dY, DT,
                                                                       checkpunkte=checks_fein, block=BLOCK,
                                                                       prozesse=PROZ)
            nulltest = _energie_nulltest(k[-1], dY04[:50, :250], dtb) if (name == "test" and z == 1) else None
            np.savez(sc_pfad, par_check=par_check, nulltest=np.nan if nulltest is None else nulltest,
                     **{f"sc_{nm}": v for nm, v in sc.items()})
            aus[z] = {"scores": sc, "par_check": par_check, "nulltest": nulltest}
            del dY, dY04
        return aus

    kal, test = satz(seed + 1, "kal"), satz(seed + 11, "test")
    decs = list(LINEAR) + ["bayes"] + (["bayes_fein"] if fein else [])
    schwellen, kal_fehler, tstern_i = {}, {}, {}
    for d in LINEAR + ("bayes",):
        schwellen[d], kal_fehler[d] = [], []
        for i in range(len(T_werte)):
            s = (decoder.Schwelle(0.0, True) if d == "bayes"
                 else decoder.kalibriere_schwelle(kal[1]["scores"][d][:, i], kal[-1]["scores"][d][:, i]))
            schwellen[d].append(s)
            kal_fehler[d].append(decoder.bewerte(kal[1]["scores"][d][:, i], kal[-1]["scores"][d][:, i], s).p_err)
        tstern_i[d] = int(np.argmin(kal_fehler[d]))
    if fein:
        schwellen["bayes_fein"] = [decoder.Schwelle(0.0, True)] * len(T_werte)
        tstern_i["bayes_fein"] = tstern_i["bayes"]
    l_stern = min(LINEAR, key=lambda d: kal_fehler[d][tstern_i[d]])   # Auswahl nur auf Kalibrierdaten

    # Fehleranzeigen je Testrecord: fehler[d][i][z]
    fehler = {d: [{z: _fehler(test[z]["scores"][d][:, i], z, schwellen[d][i]) for z in (1, -1)}
                  for i in range(len(T_werte))] for d in decs}
    np.savez_compressed(roh / f"fehleranzeigen_{omega}_{lebensdauer_us}.npz",
                        **{f"{d}_T{int(T_werte[i])}_{'p' if z == 1 else 'm'}": fehler[d][i][z]
                           for d in decs for i in range(len(T_werte)) for z in (1, -1)})
    zeilen = []
    for d in decs:
        for i, T in enumerate(T_werte):
            fr = decoder.bewerte(test[1]["scores"][d][:, i], test[-1]["scores"][d][:, i], schwellen[d][i])
            zeilen.append({"omega": omega, "lebensdauer_us": lebensdauer_us, "T": T, "T_us": T / EINHEITEN_PRO_US,
                           "decoder": d, "p_test": fr.p_err, "lo": fr.ci_unten, "hi": fr.ci_oben,
                           "p_kal": kal_fehler.get(d, [float("nan")] * len(T_werte))[i],
                           "T_stern": T_werte[tstern_i[d]]})
    ib, il = tstern_i["bayes"], tstern_i[l_stern]
    vergleich = {
        "l_stern": l_stern, "T_stern": {d: T_werte[tstern_i[d]] for d in decs},
        "K1B_delta_Lstern_minus_bayes": _gepaart(fehler[l_stern][il], fehler["bayes"][ib]),
        "K1C_anstieg_T10000_minus_Tstern": {d: _gepaart(fehler[d][-1], fehler[d][tstern_i[d]])
                                            for d in ("mf_nom", "mf_gamma", "bc", "bayes")},
    }
    if fein:
        vergleich["K1A_bayes04_minus_bayes02"] = _gepaart(fehler["bayes"][ib], fehler["bayes_fein"][ib])
    llr_mittel = {z: float(np.mean(test[z]["scores"]["bayes"][:, -1])) for z in (1, -1)}
    ungerade = float(np.mean(np.concatenate([test[z]["par_check"][:, -1] != z for z in (1, -1)])))
    erwartet = 0.5 * (1 - math.exp(-2 * gamma * T_max))
    gates = {
        "llr_vorzeichen": bool(llr_mittel[1] > 0 > llr_mittel[-1]), "llr_mittel": llr_mittel,
        "ungerade_anteil": ungerade, "ungerade_erwartet": erwartet,
        "ungerade_z": (ungerade - erwartet) / math.sqrt(max(erwartet * (1 - erwartet), 1e-12) / (2 * ntraj)),
        "energie_nulltest_max": test[1]["nulltest"],
    }
    gates["ok"] = bool(gates["llr_vorzeichen"] and abs(gates["ungerade_z"]) < 4 and gates["energie_nulltest_max"] < 1e-8)
    return zeilen, vergleich, gates


def auswertung(vergleiche: dict) -> dict:
    """Entscheidungsregeln K1-A/B/C nach Registrierung."""
    n_pkt = len(vergleiche)
    z1 = norm.ppf(1 - ALPHA)                       # einseitig, ohne Korrektur (Primärpunkt)
    zb = norm.ppf(1 - ALPHA / n_pkt)               # einseitig, Bonferroni über Punkte
    zc = norm.ppf(1 - ALPHA / (n_pkt * 4))         # K1-C: Punkte x 4 Decoder
    za = norm.ppf(1 - ALPHA / 2)                   # K1-A zweiseitig je Punkt
    erg = {"K1A": {}, "K1B": {}, "K1C": {}}
    for key, v in vergleiche.items():
        if "K1A_bayes04_minus_bayes02" in v:
            dlt, se = v["K1A_bayes04_minus_bayes02"]
            erg["K1A"][key] = {"delta": dlt, "obergrenze_abs": abs(dlt) + za * se, "ok": abs(dlt) + za * se < 0.0025}
        dlt, se = v["K1B_delta_Lstern_minus_bayes"]
        erg["K1B"][key] = {"l_stern": v["l_stern"], "delta": dlt, "se": se, "unten_primaer": dlt - z1 * se,
                           "unten_bonf": dlt - zb * se, "oben_bonf": dlt + zb * se}
        erg["K1C"][key] = {d: {"delta": a, "unten": a - zc * s, "oben": a + zc * s,
                               "urteil": "Anstieg" if a - zc * s > 0 else ("flach" if a + zc * s < 0.01 else "unentschieden")}
                           for d, (a, s) in v["K1C_anstieg_T10000_minus_Tstern"].items()}
    prim = erg["K1B"].get("12.01|15.0")
    erg["K1B_urteil"] = {
        "bayes_vorteil_primaer": bool(prim and prim["unten_primaer"] > 0),
        "bayes_vorteil_ueber_2pp_primaer": bool(prim and prim["unten_primaer"] > 0.02),
        "aequivalenz_unter_2pp_alle": all(e["oben_bonf"] < 0.02 for e in erg["K1B"].values()),
    }
    return erg


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--probe", action="store_true")
    ap_.add_argument("--fortsetzen", metavar="LAUF_ID", help="abgebrochenen Lauf fortsetzen: fertige Punkte übernehmen, "
                     "fehlende mit denselben Seeds rechnen")
    args = ap_.parse_args()
    if args.probe:
        praefix, omegas, lds, T_werte, ntraj, fein_set = "PROBE-K1", (12.01,), (0.2,), (100.0, 200.0, 400.0), 60, {(12.01, 0.2)}
    else:
        praefix, omegas, lds, T_werte, ntraj, fein_set = "EXP-K1", OMEGAS, LEBENSDAUERN_US, T_WERTE, NTRAJ, FEIN_PUNKTE
    if ht.SCHEMA_STANDARD != "symmetrisch":
        raise SystemExit("EXP-K1 ist für das Schema 'symmetrisch' registriert")
    lauf_id = args.fortsetzen or neue_lauf_id(praefix)
    roh, aus = PROJEKT_ROOT / "10_Raw_Outputs" / lauf_id, PROJEKT_ROOT / "11_Processed_Outputs" / lauf_id
    roh.mkdir(parents=True, exist_ok=True); aus.mkdir(parents=True, exist_ok=True)
    m = _modell()
    alle, vergleiche, gates = [], {}, {}
    if args.fortsetzen:
        alt = json.loads((roh / "manifest.json").read_text(encoding="utf-8"))
        if alt.get("schema") != ht.SCHEMA_STANDARD or alt.get("ntraj") != ntraj:
            raise SystemExit("Fortsetzung passt nicht zum ursprünglichen Manifest")
        vergleiche = json.loads((aus / "vergleiche.json").read_text(encoding="utf-8"))
        gates = json.loads((aus / "gates.json").read_text(encoding="utf-8"))
        with (aus / "exp_k1.csv").open(encoding="utf-8") as h:
            alle = [z for z in csv.DictReader(h) if f"{float(z['omega'])}|{float(z['lebensdauer_us'])}" in vergleiche]
        (roh / f"fortsetzung_{neue_lauf_id('F')}.json").write_text(json.dumps(
            {"git_head": _git_hash(), "uebernommen": sorted(vergleiche)}, indent=2), encoding="utf-8")
    else:
      schreibe_manifest(roh, {"lauf_id": lauf_id, "experiment": praefix, "git_head": _git_hash(), "schema": ht.SCHEMA_STANDARD,
                            "quelle_e2": E2, "budget": BUDGET, "omegas": list(omegas), "lebensdauern_us": [str(x) for x in lds],
                            "T_werte": T_werte, "dt": DT, "filterbin": FILTERBIN, "ntraj": ntraj, "eta": ETA,
                            "seed_basis": SEED_BASIS, "fein_punkte": [list(p) for p in fein_set], "cutoff": CUTOFF[BUDGET],
                            "modell": asdict(m)})
    for i, w in enumerate(omegas):
        for j, ld in enumerate(lds):
            if f"{float(w)}|{float(ld)}" in vergleiche:
                print(f"omega {w}, tau {ld} us: übernommen", flush=True)
                continue
            t0 = time.time()
            z, v, g = punkt(m, w, ld, SEED_BASIS + 1000 * i + 100 * j, T_werte, ntraj, roh, (w, ld) in fein_set)
            key = f"{float(w)}|{float(ld)}"
            alle += z; vergleiche[key] = v; gates[key] = g
            with (aus / "exp_k1.csv").open("w", newline="", encoding="utf-8") as h:
                wtr = csv.DictWriter(h, fieldnames=list(alle[0].keys())); wtr.writeheader(); wtr.writerows(alle)
            (aus / "vergleiche.json").write_text(json.dumps(vergleiche, indent=2, default=_json), encoding="utf-8")
            (aus / "gates.json").write_text(json.dumps(gates, indent=2, default=_json), encoding="utf-8")
            print(f"omega {w}, tau {ld} us: {time.time() - t0:.0f} s, gates ok={g['ok']}, L*={v['l_stern']}, "
                  f"Delta={v['K1B_delta_Lstern_minus_bayes']}", flush=True)
    if all(g["ok"] for g in gates.values()):
        (aus / "entscheidung.json").write_text(json.dumps(auswertung(vergleiche), indent=2, default=_json), encoding="utf-8")
    else:
        print("Gültigkeitsgate verletzt: keine Auswertung (siehe gates.json)", flush=True)
    print("Ausgabe:", aus)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
