"""EXP-T2: Test der pfadbedingten Gauß-Mischung (EXP-T1, Gl. 5) außerhalb der Stichprobe (Etappe 7, ADR-0007 Schritt 6).

Spezifikation: 02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-T2_Theorie_ausserhalb.md (registriert vor der Rechnung).
Die Vorhersage liegt in 11_Processed_Outputs/EXP-T2_Vorhersage_2026-11-24/vorhersage.json; ihr SHA-256 steht in der
Registrierung und wird hier vor der Auswertung geprüft. Exakte Referenz: N1-Kartenverfahren (unverändert) bei 11.99.
Aufruf aus 01_PRL_CODE:
  python -B -u -m _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.exp_t2_ausserhalb [--prozesse N] [--fortsetzen LAUF_ID]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import time

from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT, neue_lauf_id, schreibe_manifest
from _08_ERGEBNISSE._05_KORREKTUR.exp_k1_decodervergleich import _git_hash, _json
from _08_ERGEBNISSE._07_EXAKTE_FEHLERRATEN.exp_n1_karten import (EINHEITEN_PRO_US, OMEGA_HAUPT, _csv, karten,
                                                                 karten_konvergenz)

VORHERSAGE = PROJEKT_ROOT / "11_Processed_Outputs" / "EXP-T2_Vorhersage_2026-11-24" / "vorhersage.json"
SHA_VORHERSAGE = "c33d09fc2df8b27ac6373daae2e0535aa0b1e3dc36dd6434da83fac110e3d519"
TAUS_US = (1.0, 2.0, 3.0, 50.0, 300.0)
HAUPT_US = (2.0, 3.0, 50.0, 300.0)          # entscheidend; 1 µs beschreibender Belastungstest
TAUS_KONV = (1.0, 300.0)
TOL_P_PP, TOL_T_REL = 0.05, 0.02            # "bestanden"
PRAEZ_P_PP, PRAEZ_T_REL = 0.005, 0.002      # "präzise"
STRESS_GROB_PP = 0.2


def auswertung(stern: list[dict], vorhersage: dict, konvergenz_ok: bool) -> dict:
    vh = {v["tau_us"]: v for v in vorhersage["vorhersagen"]}
    punkte = {}
    for s in stern:
        v = vh[s["tau_us"]]
        dp = v["P_min_prozent"] - 100 * s["p_min"]
        dt = v["T_stern_us"] / s["T_stern_us"] - 1
        punkte[str(s["tau_us"])] = {
            "P_vorhersage": v["P_min_prozent"], "P_exakt": 100 * s["p_min"], "dP_pp": dp,
            "T_vorhersage_us": v["T_stern_us"], "T_exakt_us": s["T_stern_us"], "dT_rel": dt,
            "fenster_vorhersage_us": [v["fenster_lo_us"], v["fenster_hi_us"]],
            "fenster_exakt_us": [None if s["flach_lo_tau"] is None else s["flach_lo_tau"] * s["tau_us"],
                                 None if s["flach_hi_tau"] is None else s["flach_hi_tau"] * s["tau_us"]],
            "rand": bool(s["rand_erweitert"] or s["fein_minimum_am_rand"]),
            "bestanden": bool(abs(dp) <= TOL_P_PP and abs(dt) <= TOL_T_REL),
            "praezise": bool(abs(dp) <= PRAEZ_P_PP and abs(dt) <= PRAEZ_T_REL)}
    haupt = [punkte[str(t)] for t in HAUPT_US]
    s1 = punkte[str(1.0)]
    stress = ("haelt" if abs(s1["dP_pp"]) <= TOL_P_PP else "grob" if abs(s1["dP_pp"]) <= STRESS_GROB_PP
              else "versagt")
    if not konvergenz_ok:
        urteil = "keine Entscheidung (Karten nicht konvergiert)"
    elif all(p["praezise"] for p in haupt):
        urteil = "bestanden (präzise)"
    elif all(p["bestanden"] for p in haupt):
        urteil = "bestanden"
    else:
        urteil = "nicht bestanden"
    return {"punkte": punkte, "urteil": urteil, "belastungstest_1us": stress, "konvergenz_ok": konvergenz_ok,
            "toleranzen": {"P_pp": TOL_P_PP, "T_rel": TOL_T_REL, "praezise_P_pp": PRAEZ_P_PP,
                           "praezise_T_rel": PRAEZ_T_REL, "stress_grob_pp": STRESS_GROB_PP}}


def main() -> int:
    ap_ = argparse.ArgumentParser()
    ap_.add_argument("--prozesse", type=int, default=1)
    ap_.add_argument("--fortsetzen", metavar="LAUF_ID")
    args = ap_.parse_args()
    roh_vh = VORHERSAGE.read_bytes()
    sha = hashlib.sha256(roh_vh).hexdigest()
    if SHA_VORHERSAGE is None or sha != SHA_VORHERSAGE:
        raise SystemExit(f"Vorhersage-Hash {sha} passt nicht zur Registrierung ({SHA_VORHERSAGE})")
    vorhersage = json.loads(roh_vh.decode("utf-8"))
    if args.prozesse > 1:
        for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            os.environ[v] = "1"
    lauf_id = args.fortsetzen or neue_lauf_id("EXP-T2")
    roh, aus = PROJEKT_ROOT / "10_Raw_Outputs" / lauf_id, PROJEKT_ROOT / "11_Processed_Outputs" / lauf_id
    roh.mkdir(parents=True, exist_ok=True); aus.mkdir(parents=True, exist_ok=True)
    kopf = {"lauf_id": lauf_id, "experiment": "EXP-T2", "git_head": _git_hash(), "omega": OMEGA_HAUPT,
            "tau_us": TAUS_US, "haupt_us": HAUPT_US, "taus_konvergenz": TAUS_KONV, "sha_vorhersage": sha,
            "einheiten_pro_us": EINHEITEN_PRO_US}
    if not args.fortsetzen:
        schreibe_manifest(roh, kopf)
    t0 = time.time()
    kz, stern = karten(roh, args.prozesse, False, omegas=(OMEGA_HAUPT,), taus=TAUS_US)
    _csv(aus / "karten.csv", kz); _csv(aus / "t_stern.csv", stern)
    print(f"Karten fertig ({time.time() - t0:.0f} s)", flush=True)
    konv = karten_konvergenz(stern, roh, args.prozesse, False, taus_konv=TAUS_KONV)
    print(f"Konvergenz: ok={konv['ok']} ({time.time() - t0:.0f} s)", flush=True)
    ent = auswertung(stern, vorhersage, konv["ok"])
    ent["karten_konvergenz"] = konv
    (aus / "entscheidung.json").write_text(json.dumps(ent, indent=2, default=_json), encoding="utf-8")
    schreibe_manifest(aus, {**kopf, "dauer_s": time.time() - t0})
    for t, p in ent["punkte"].items():
        print(f"tau {t}: dP = {p['dP_pp']:+.4f} pp, dT = {100 * p['dT_rel']:+.3f} %", flush=True)
    print(f"Urteil: {ent['urteil']}; 1 µs: {ent['belastungstest_1us']}", flush=True)
    print("Ausgabe:", aus)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
