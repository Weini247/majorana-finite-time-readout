"""Abbildungen Etappe 7 (G7-Bericht): Reproduktion Fig. 3, gepaarter Decodervergleich, Messzeit, Score-Verteilungen.

Aufruf aus 01_PRL_CODE:
  python -B -m _09_ABBILDUNGEN.abbildungen_etappe7                  # alle Abbildungen aus gespeicherten Daten
  python -B -m _09_ABBILDUNGEN.abbildungen_etappe7 --score-rechnen  # exakte Score-Dichten neu rechnen (≈ 5–10 min)

Dimensionslose Achsen: Frequenz in λ₀, Messzeit relativ zur Paritätslebensdauer (T/τ), Boxcar-Score in s/√T
(Einheitsrauschen des Homodynstroms). Farben: feste Zuordnung je Decoder bzw. Parität, farbenblind-geprüft;
jede Reihe hat zusätzlich eine eigene Markerform.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from _05_INFRASTRUKTUR.runtime.provenienz import PROJEKT_ROOT

AUS = PROJEKT_ROOT / "11_Processed_Outputs"
ABB = PROJEKT_ROOT / "abbildungen"
K1, K2 = "EXP-K1_20261120T115344Z", "EXP-K2_20261122T193252Z"
N1, D1 = "EXP-N1_20261123T151334Z", "EXP-D1_20261123T151409Z"
SCORE_ORDNER = AUS / "ABB-E7_SCORE_VERTEILUNG"
EINHEITEN_PRO_US = 1000.0 * 2 * math.pi * 0.2

FARBE = {"bayes": "#2a78d6", "mf_gamma": "#eb6834", "mf_nom": "#1baf7a", "bc": "#eda100"}
MARKER = {"bayes": "o", "mf_gamma": "s", "mf_nom": "^", "bc": "D"}
NAME = {"bayes": "Bayes (bin 0.2, EXP-K2)", "mf_gamma": "MF, rate-aware weights", "mf_nom": "MF, nominal weights",
        "bc": "Boxcar"}
TINTE, TINTE2, GITTER = "#0b0b0b", "#52514e", "#d9d8d4"

plt.rcParams.update({"font.size": 9, "axes.edgecolor": TINTE2, "axes.labelcolor": TINTE, "xtick.color": TINTE2,
                     "ytick.color": TINTE2, "axes.grid": True, "grid.color": GITTER, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
                     "legend.frameon": False, "figure.facecolor": "white", "savefig.facecolor": "white"})


def _speichern(fig, name: str) -> None:
    ABB.mkdir(exist_ok=True)
    ziel = ABB / name
    fig.savefig(ziel, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(ziel)


# ---------------------------------------------------------------- 1. Reproduktion Benjadi & Egger Fig. 3(a)/(e)
def abbildung_fig3() -> None:
    from _01_GRUNDLAGEN_FORMELN import semiklassik as sk
    from _01_GRUNDLAGEN_FORMELN.abgeleitete_groessen import abgeleitete_groessen
    from _01_GRUNDLAGEN_FORMELN.einheiten import ghz_nach_lambda0
    from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import modell_schwach, modell_stark
    from _05_INFRASTRUKTUR.konfiguration.config import AntriebsParameter
    from _05_INFRASTRUKTUR.referenzdaten.zenodo_benjadi_egger import lade_referenzdatei

    def eigene(modell, formel, ghz):
        return np.array([formel(modell, abgeleitete_groessen(modell, AntriebsParameter(ghz_nach_lambda0(x), 1.0), 1))
                         for x in ghz])

    fig, ax = plt.subplots(2, 2, figsize=(10, 5.6), sharex="col", gridspec_kw={"height_ratios": [3, 1.3]})
    faelle = (("fig3a.dat", modell_stark("gewoehnlich"), "(a) strong coupling", sk.amplitude_semiklassisch_stark, None),
              ("fig3e.dat", modell_schwach("gewoehnlich"), "(e) weak coupling", sk.amplitude_semiklassisch_schwach,
               sk.amplitude_exakt_schwach))
    for j, (datei, modell, titel, sc, ex) in enumerate(faelle):
        ref = lade_referenzdatei(datei).daten
        w = np.array([ghz_nach_lambda0(x) for x in ref[:, 0]])
        A_sc = eigene(modell, sc, ref[:, 0])
        skala_sc = np.abs(ref[:, 1]).max()
        oben, unten = ax[0, j], ax[1, j]
        oben.plot(w, ref[:, 1], ls="none", marker="o", ms=3, mfc="none", color=TINTE2, label="paper data, semiclassical")
        oben.plot(w, np.abs(A_sc) ** 2, color=FARBE["bayes"], lw=1.6, label="this work, semiclassical")
        unten.plot(w, (np.abs(A_sc) ** 2 - ref[:, 1]) / skala_sc, color=FARBE["bayes"], lw=1.4, label="semiclassical")
        if ex is None:
            oben.plot(w, ref[:, 2], color=TINTE2, ls="--", lw=1.2, label="paper data, exact (not reproduced)")
        else:
            A_ex = eigene(modell, ex, ref[:, 0])
            oben.plot(w, ref[:, 2], ls="none", marker="s", ms=3, mfc="none", color=TINTE, label="paper data, exact")
            oben.plot(w, np.abs(A_ex) ** 2, color=FARBE["mf_gamma"], lw=1.6, label="this work, exact via Eq. (27)")
            unten.plot(w, (np.abs(A_ex) ** 2 - ref[:, 2]) / np.abs(ref[:, 2]).max(), color=FARBE["mf_gamma"], lw=1.4,
                       label="exact, Eq. (27)")
        oben.set_title(titel, loc="left", color=TINTE)
        oben.set_ylabel("|A|²")
        oben.legend(fontsize=7.5, loc="best")
        unten.set_ylabel("residual / scale")
        unten.set_xlabel("drive frequency ω / λ₀")
        unten.ticklabel_format(axis="y", style="sci", scilimits=(-3, 3))
        unten.legend(fontsize=7, loc="upper right")
    fig.suptitle("Reproduction of Benjadi & Egger, Fig. 3(a)/(e): |A|² against the published data (Zenodo)",
                 x=0.01, ha="left", color=TINTE)
    fig.tight_layout()
    _speichern(fig, "reproduktion_fig3.png")


# ---------------------------------------------------------------- 2. Gepaarter Decodervergleich K1 (Bin 0.4) / K2 (Bin 0.2)
def abbildung_decodervergleich() -> None:
    k1 = json.loads((AUS / K1 / "entscheidung.json").read_text(encoding="utf-8"))["K1B"]
    k2 = json.loads((AUS / K2 / "entscheidung.json").read_text(encoding="utf-8"))["K2B"]
    punkte = ["11.99|inf", "11.99|15.0", "11.99|5.0", "12.01|inf", "12.01|15.0", "12.01|5.0"]
    beschr = [f"ω = {p.split('|')[0]}\n" + ("τ = ∞" if p.endswith("inf") else f"τ = {float(p.split('|')[1]):g} µs")
              for p in punkte]
    x = np.arange(len(punkte))
    fig, ax = plt.subplots(figsize=(8.6, 3.9))
    ax.axhline(0.0, color=TINTE2, lw=0.9)
    ax.axhline(2.0, color=TINTE2, lw=0.9, ls="--")
    ax.text(len(punkte) - 0.5, 2.05, "2 pp margin (pre-registered)", ha="right", va="bottom", fontsize=7.5, color=TINTE2)
    for i, p in enumerate(punkte):
        a, b = k1[p], k2[p]
        ax.errorbar(i - 0.13, 100 * a["delta"], yerr=[[100 * (a["delta"] - a["unten_bonf"])], [100 * (a["oben_bonf"] - a["delta"])]],
                    fmt="s", ms=6, color="#9a9994", capsize=3, lw=1.4, label="EXP-K1, Bayes bin 0.4" if i == 0 else None)
        ax.errorbar(i + 0.13, 100 * b["delta"], yerr=[[100 * (b["delta"] - b["unten_bonf"])], [100 * (b["oben_bonf"] - b["delta"])]],
                    fmt="o", ms=7, color=FARBE["bayes"], capsize=3, lw=1.8,
                    label="EXP-K2, Bayes bin 0.2 incl. numerical margin" if i == 0 else None)
    prim = punkte.index("12.01|15.0")
    ax.plot(prim + 0.13, 100 * k2["12.01|15.0"]["unten_primaer"], marker="^", ms=8, color=TINTE, ls="none",
            label="primary point: one-sided 95 % lower bound")
    ax.annotate("primary point", (prim + 0.13, 100 * k2["12.01|15.0"]["oben_bonf"]), xytext=(0, 8),
                textcoords="offset points", ha="center", fontsize=7.5, color=TINTE)
    ax.set_xticks(x, beschr)
    ax.set_ylabel("error(best linear) − error(Bayes)  [pp]")
    ax.set_title("Paired decoder comparison: positive = Bayes better (bars: simultaneous 95 %, Bonferroni over 6 points)",
                 loc="left", fontsize=9, color=TINTE)
    ax.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    _speichern(fig, "decodervergleich_gepaart.png")


# ---------------------------------------------------------------- 3. Messzeit mit korrigiertem Filter, T/τ
def _wilson(k, n, z=1.959964):
    p = k / n
    nenner = 1 + z * z / n
    mitte = (p + z * z / (2 * n)) / nenner
    breite = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / nenner
    return mitte - breite, mitte + breite


def _bayes02(omega: str, tau: str):
    f = np.load(AUS / K2 / f"fehleranzeigen02_{omega}_{tau}.npz")
    aus = []
    for T in (500, 1000, 2500, 5000, 7500, 10000):
        fp, fm = f[f"bayes02_T{T}_p"], f[f"bayes02_T{T}_m"]
        lp, up = _wilson(int(fp.sum()), fp.size)
        lm, um = _wilson(int(fm.sum()), fm.size)
        aus.append((T / EINHEITEN_PRO_US, 0.5 * (fp.mean() + fm.mean()), 0.5 * (lp + lm), 0.5 * (up + um)))
    return aus


def abbildung_messzeit() -> None:
    daten = defaultdict(list)
    with (AUS / K1 / "exp_k1.csv").open(encoding="utf-8") as h:
        for z in csv.DictReader(h):
            if z["decoder"] in ("mf_nom", "mf_gamma", "bc"):
                daten[(z["omega"], z["lebensdauer_us"], z["decoder"])].append(
                    (float(z["T_us"]), float(z["p_test"]), float(z["lo"]), float(z["hi"])))
    fig, achsen = plt.subplots(2, 2, figsize=(10, 6.4), sharey="row")
    for r, omega in enumerate(("11.99", "12.01")):
        for c, tau in enumerate(("15.0", "5.0")):
            ax = achsen[r, c]
            t_us = float(tau)
            reihen = {d: sorted(daten[(omega, tau, d)]) for d in ("mf_nom", "mf_gamma", "bc")}
            reihen["bayes"] = _bayes02(omega, tau)
            for d in ("mf_nom", "bc", "mf_gamma", "bayes"):
                pts = reihen[d]
                xs = [p[0] / t_us for p in pts]
                ax.errorbar(xs, [100 * p[1] for p in pts],
                            yerr=[[100 * (p[1] - p[2]) for p in pts], [100 * (p[3] - p[1]) for p in pts]],
                            color=FARBE[d], marker=MARKER[d], ms=5, capsize=2, lw=1.8 if d == "bayes" else 1.3,
                            label=NAME[d], zorder=3 if d == "bayes" else 2)
            if omega == "11.99" and tau == "15.0":            # exakte Boxcar-Werte ohne Monte Carlo (EXP-N1, VAL12)
                ax.plot([5000 / EINHEITEN_PRO_US / t_us, 1e4 / EINHEITEN_PRO_US / t_us], [15.180, 19.476], ls="none",
                        marker="x", ms=9, mew=2, color=TINTE, label="Boxcar, exact (no Monte Carlo)", zorder=4)
            ax.set_title(f"ω = {omega} λ₀,  τ = {t_us:g} µs", loc="left", color=TINTE)
            ax.set_xlabel("measurement time T / τ")
            oben = ax.secondary_xaxis("top", functions=(lambda u, t=t_us: u * t, lambda v, t=t_us: v / t))
            oben.set_xlabel("T (µs)", color=TINTE2)
            if c == 0:
                ax.set_ylabel("single-shot error rate [%]")
    achsen[0, 0].legend(fontsize=7.5, loc="upper right")
    fig.suptitle("Error rate vs. measurement time under parity switching, corrected filter (EXP-K1/K2; 95 % Wilson)",
                 x=0.01, ha="left", color=TINTE)
    fig.tight_layout()
    _speichern(fig, "messzeit_korrigiert.png")


# ---------------------------------------------------------------- 4. Exakte Boxcar-Score-Verteilungen (EXP-N1-Generator)
T_SCORE = (5000.0, 10000.0)
TAU_SCORE = ("inf", "15.0")


def score_rechnen() -> None:
    from _02_AUSFUEHRUNG.homodyn_trajektorien import messkanal_rwa
    from _02_AUSFUEHRUNG.score_verteilung import baue_modell, charakteristische_funktion
    from _03_WISSENSCHAFTLICHE_PRUEFUNGEN.referenzfaelle import buendel
    from _08_ERGEBNISSE._02_ENDLICHE_MESSZEIT.exp_e1_endliche_messzeit import CUTOFF, ETA, _modell
    from _08_ERGEBNISSE._04_PARITAETSWECHSEL.exp_p1_paritaetswechsel import BUDGET, OMEGA, _arbeitspunkt

    m = _modell()
    ap = _arbeitspunkt(OMEGA)
    k = {z: messkanal_rwa(buendel(m, OMEGA, ap["I0"], CUTOFF[BUDGET], paritaet=z), eta=ETA, theta=ap["theta"])[0]
         for z in (1, -1)}
    n_k, k_sigma = 300, 9.0
    dkap = k_sigma / n_k
    kk = (np.arange(n_k) + 0.5) * dkap / math.sqrt(min(T_SCORE))    # ein k-Gitter für beide T (feiner als nötig)
    dk = dkap / math.sqrt(min(T_SCORE))
    x = np.linspace(-16.0, 4.0, 1001)                                 # x = s / sqrt(T); gemeinsamer Signalversatz < 0
    zeilen = []
    for tau in TAU_SCORE:
        gamma = 0.0 if tau == "inf" else 1.0 / (float(tau) * EINHEITEN_PRO_US)
        phi = charakteristische_funktion(baue_modell(k[1], k[-1], gamma), kk, T_SCORE)
        for i, T in enumerate(T_SCORE):
            s = x * math.sqrt(T)
            for z in (1, -1):
                dichte = (np.real(np.exp(-1j * np.outer(s, kk)) * phi[z][i][None, :]).sum(axis=1) * dk / math.pi)
                for xi, pi in zip(x, dichte * math.sqrt(T)):
                    zeilen.append({"tau_us": tau, "T": T, "paritaet": z, "x": f"{xi:.4f}", "dichte_x": f"{pi:.8e}"})
        print(f"tau {tau}: fertig", flush=True)
    SCORE_ORDNER.mkdir(parents=True, exist_ok=True)
    with (SCORE_ORDNER / "score_dichte.csv").open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(zeilen[0]))
        w.writeheader(); w.writerows(zeilen)
    (SCORE_ORDNER / "parameter.json").write_text(json.dumps(
        {"omega": OMEGA, "budget": BUDGET, "I0": ap["I0"], "theta": ap["theta"], "cutoff": CUTOFF[BUDGET], "eta": ETA,
         "T": T_SCORE, "tau_us": TAU_SCORE, "n_k": n_k, "k_sigma": k_sigma, "x": "s / sqrt(T)",
         "methode": "Fourier-Inversion der exakten charakteristischen Funktion (score_verteilung.charakteristische_funktion)"},
        indent=2, ensure_ascii=False), encoding="utf-8")
    print(SCORE_ORDNER / "score_dichte.csv")


def abbildung_score() -> None:
    pfad = SCORE_ORDNER / "score_dichte.csv"
    if not pfad.exists():
        print(f"übersprungen: {pfad} fehlt (erst --score-rechnen)")
        return
    d = defaultdict(list)
    with pfad.open(encoding="utf-8") as h:
        for z in csv.DictReader(h):
            d[(z["tau_us"], float(z["T"]), int(z["paritaet"]))].append((float(z["x"]), float(z["dichte_x"])))
    fig, achsen = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    farbe = {1: FARBE["bayes"], -1: FARBE["mf_gamma"]}
    for ax, T in zip(achsen, T_SCORE):
        # Achse zentriert zwischen den Mittelwerten beider Paritäten ohne Wechsel (gemeinsamer Signalversatz entfernt)
        mitten = []
        for z in (1, -1):
            x, p = np.array(d[("inf", T, z)]).T
            mitten.append(np.trapezoid(x * p, x) / np.trapezoid(p, x))
        m = 0.5 * sum(mitten)
        for tau, ls in (("inf", "--"), ("15.0", "-")):
            for z in (1, -1):
                x, p = np.array(d[(tau, T, z)]).T
                ax.plot(x - m, p, color=farbe[z], ls=ls, lw=1.8 if ls == "-" else 1.3,
                        label=f"parity {'+' if z == 1 else '−'}, " + ("no switching" if tau == "inf" else "τ = 15 µs"))
        ax.set_xlim(-7, 7)
        ax.set_title(f"T = {T / EINHEITEN_PRO_US:.1f} µs  (T/τ = {T / EINHEITEN_PRO_US / 15:.2f} at τ = 15 µs)",
                     loc="left", color=TINTE)
        ax.set_xlabel("boxcar score (s − s̄) / √T,  s̄ = midpoint of the two parities")
    achsen[0].set_ylabel("probability density")
    griffe, namen = achsen[0].get_legend_handles_labels()
    fig.suptitle("Exact boxcar score distributions at ω = 11.99 (no Monte Carlo): switches fill the gap between the peaks",
                 x=0.01, ha="left", color=TINTE)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(griffe, namen, loc="lower center", ncol=4, fontsize=8)
    _speichern(fig, "score_verteilung.png")


# ---------------------------------------------------------------- 5. Exakte T*(tau)-Karten (EXP-N1)
TAU_KARTE = (5.0, 10.0, 15.0, 30.0, 100.0)
TAU_FARBE = dict(zip(TAU_KARTE, ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4")))
TAU_MARKER = dict(zip(TAU_KARTE, ("o", "s", "^", "D", "v")))


def abbildung_karten() -> None:
    ordner = AUS / N1
    if not (ordner / "t_stern.csv").exists():
        print(f"übersprungen: {ordner / 't_stern.csv'} fehlt")
        return
    kurven = defaultdict(list)
    with (ordner / "karten.csv").open(encoding="utf-8") as h:
        for z in csv.DictReader(h):
            if z["raster"] == "grob":
                kurven[(z["omega"], float(z["tau_us"]))].append((float(z["T_tau"]), float(z["p"])))
    with (ordner / "t_stern.csv").open(encoding="utf-8") as h:
        stern = list(csv.DictReader(h))
    ent = json.loads((ordner / "entscheidung.json").read_text(encoding="utf-8"))["karten"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.9))
    for tau in TAU_KARTE:
        pts = sorted(p for p in kurven[("11.99", tau)] if p[0] <= 1.0)
        a1.plot([x for x, _ in pts], [100 * p for _, p in pts], color=TAU_FARBE[tau], lw=1.6, label=f"τ = {tau:g} µs")
        s = next(st for st in stern if st["omega"] == "11.99" and float(st["tau_us"]) == tau)
        a1.plot(float(s["T_stern_tau"]), 100 * float(s["p_min"]), marker=TAU_MARKER[tau], color=TAU_FARBE[tau], ms=7,
                mec="white", mew=1.0, ls="none", zorder=4)
    a1.axvline(1 / 3, color=TINTE2, ls=":", lw=1.2)
    a1.annotate("old rule τ/3", (1 / 3, 0.97), xycoords=("data", "axes fraction"), xytext=(4, 0),
                textcoords="offset points", color=TINTE2, fontsize=8, va="top")
    a1.set_xlabel("measurement time T / τ")
    a1.set_ylabel("boxcar error rate, exact [%]")
    a1.set_title("ω = 11.99 λ₀ (markers: optimum T*)", loc="left", color=TINTE)
    a1.legend(fontsize=7.5, loc="upper right")
    farbe_om = {"11.99": FARBE["bayes"], "12.01": FARBE["mf_gamma"]}
    for om, marker in (("11.99", "o"), ("12.01", "s")):
        ss = sorted((s for s in stern if s["omega"] == om), key=lambda s: float(s["tau_us"]))
        x = np.array([float(s["tau_us"]) for s in ss])
        y = np.array([float(s["T_stern_tau"]) for s in ss])
        lo = np.array([float(s["flach_lo_tau"]) if s["flach_lo_tau"] not in ("", "None") else np.nan for s in ss])
        hi = np.array([float(s["flach_hi_tau"]) if s["flach_hi_tau"] not in ("", "None") else np.nan for s in ss])
        versatz = 1.0 if om == "11.99" else 1.06
        a2.errorbar(x * versatz, y, yerr=[np.nan_to_num(y - lo), np.nan_to_num(hi - y)], color=farbe_om[om],
                    marker=marker, ms=6, capsize=2.5, lw=1.4, mfc=farbe_om[om] if om == "11.99" else "white",
                    label=f"ω = {om} λ₀" + ("  (decisive)" if om == "11.99" else ""))
    a2.axhline(1 / 3, color=TINTE2, ls=":", lw=1.2, label="old rule T* = τ/3")
    a2.axhspan(1 / 4.5, 1 / 2, color=GITTER, alpha=0.45, lw=0, label="factor 1.5 around τ/3")
    a2.set_xscale("log")
    a2.set_xticks(TAU_KARTE)
    a2.set_xticklabels([f"{t:g}" for t in TAU_KARTE])
    a2.minorticks_off()
    a2.set_xlabel("parity lifetime τ (µs)")
    a2.set_ylabel("optimal measurement time T* / τ")
    f = ent["11.99"]["variationsfaktor"]
    a2.set_title(f"T*/τ varies by a factor {f:.1f} at ω = 11.99 (bars: within 0.5 pp of the minimum)",
                 loc="left", color=TINTE, fontsize=8.5)
    a2.legend(fontsize=7.5, loc="upper right")
    fig.suptitle("Exact optimal boxcar measurement time under parity switching (EXP-N1, no Monte Carlo)",
                 x=0.01, ha="left", color=TINTE)
    fig.tight_layout()
    _speichern(fig, "optimale_messzeit_karten.png")


# ---------------------------------------------------------------- 6. Endparität (EXP-D1): Bayes_End, L*_End, naiv
D1_FARBE = {"bayes_end": FARBE["bayes"], "l_stern": FARBE["mf_gamma"], "naiv": "#9a9994"}
D1_MARKER = {"bayes_end": "o", "l_stern": "s", "naiv": "D"}
D1_NAME = {"bayes_end": "Bayes filter of the final parity (Bayes_End)",
           "l_stern": "best linear late-window decoder (L*_End)",
           "naiv": "naive: initial-parity Bayes decision reported as final"}
D1_N_TEST = 4000


def abbildung_endparitaet() -> None:
    ordner = AUS / D1
    v = json.loads((ordner / "vergleiche.json").read_text(encoding="utf-8"))
    taus = ("inf", "15.0", "5.0")
    fig, achsen = plt.subplots(2, 3, figsize=(10.5, 6.2), sharey=True)
    for r, omega in enumerate(("11.99", "12.01")):
        for c, tau in enumerate(taus):
            ax = achsen[r, c]
            punkt = v[f"{omega}|{tau}"]
            Ts = sorted(punkt, key=float)
            x = np.array([float(T) / EINHEITEN_PRO_US for T in Ts])
            reihen = {"bayes_end": np.array([punkt[T]["p_bayes_end"] for T in Ts]),
                      "l_stern": np.array([punkt[T]["p_l_stern"] for T in Ts])}
            reihen["naiv"] = reihen["bayes_end"] + np.array([punkt[T]["naiv_minus_bayes_end"][0] for T in Ts])
            for d in ("naiv", "l_stern", "bayes_end"):
                p = reihen[d]
                fehler = 1.959964 * np.sqrt(p * (1 - p) / D1_N_TEST)     # ≈ 95 %, binomial je Decoder
                ax.errorbar(x, 100 * p, yerr=100 * fehler, color=D1_FARBE[d], marker=D1_MARKER[d], ms=5.5, capsize=2,
                            lw=1.3 if d == "naiv" else 1.8, ls="--" if d == "naiv" else "-", label=D1_NAME[d],
                            zorder=3 if d == "bayes_end" else 2)
            for xi, T in zip(x, Ts):                               # Boxcar als L* kennzeichnen (sonst MF_Γ)
                if punkt[T]["l_stern"] == "bc_end":
                    ax.annotate("BC", (xi, 100 * punkt[T]["p_l_stern"]), xytext=(6, 4), textcoords="offset points",
                                fontsize=7, color=TINTE2)
            titel_tau = "τ = ∞ (no switching)" if tau == "inf" else f"τ = {float(tau):g} µs"
            ax.set_title(f"ω = {omega} λ₀,  {titel_tau}", loc="left", color=TINTE, fontsize=8.5)
            ax.set_xticks(x, [f"{xi:.2f}" for xi in x])
            if r == 1:
                ax.set_xlabel("measurement time T (µs)")
            if c == 0:
                ax.set_ylabel("final-parity error rate [%]")
    oben = max(ax.get_ylim()[1] for ax in achsen.flat)
    achsen[0, 0].set_ylim(0, 5 * math.ceil(oben / 5))
    griffe, namen = achsen[0, 0].get_legend_handles_labels()
    reihenfolge = [namen.index(D1_NAME[d]) for d in ("bayes_end", "l_stern", "naiv")]
    fig.legend([griffe[i] for i in reihenfolge], [namen[i] for i in reihenfolge], loc="lower center", ncol=3,
               fontsize=7.5, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Decoding the final parity (EXP-D1): Bayes_End vs. best linear decoder vs. naive; "
                 "L*_End is MF_Γ unless marked BC.\nBars ≈ 95 % binomial per decoder (4000 test records); "
                 "the decision uses the paired difference (F-7.17: below 2 pp everywhere, null result).",
                 x=0.01, ha="left", color=TINTE, fontsize=8.5)
    fig.tight_layout()
    _speichern(fig, "endparitaet_d1.png")


# ---------------------------------------------------------------- 7. Anforderungskarte (EXP-S1)
S1 = "EXP-S1_20261124T212049Z"


def abbildung_anforderungskarte() -> None:
    ordner = AUS / S1
    with (ordner / "skalengesetz.csv").open(encoding="utf-8") as h:
        kurve = [{k: float(v) for k, v in z.items()} for z in csv.DictReader(h)]
    ent = json.loads((ordner / "entscheidung.json").read_text(encoding="utf-8"))
    I_dev = ent["I_pro_us"]
    x = np.array([k["x"] for k in kurve])
    lp = np.log(np.array([k["p_min"] for k in kurve]))
    F = lambda xx: np.exp(np.interp(np.log(xx), np.log(x), lp))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.6, 4.3))

    # (a) Karte über tau und I
    tau = np.geomspace(1.0, 1e5, 300)
    I = np.geomspace(1e-2, 10.0, 300)
    TT, II = np.meshgrid(tau, I)
    XX = np.clip(TT * II, x[0], x[-1])
    P = 100 * F(XX)
    stufen = [0.1, 0.3, 1, 3, 10, 30]
    cf = a1.contourf(TT, II, np.log10(P), levels=np.log10([0.001] + stufen + [50]), cmap="Blues_r", alpha=0.85)
    cs = a1.contour(TT, II, P, levels=stufen, colors=TINTE2, linewidths=0.8)
    a1.clabel(cs, fmt=lambda v: f"{v:g} %", fontsize=7, inline_spacing=2)
    a1.plot([1, 300], [I_dev, I_dev], color=FARBE["mf_gamma"], lw=2.4, solid_capstyle="butt",
            label="device model, checked against exact (τ = 1–300 µs)")
    a1.plot([300, 1e5], [I_dev, I_dev], color=FARBE["mf_gamma"], lw=1.6, ls="--", label="device model, extrapolated")
    for ziel, marker in (("0.01", "o"), ("0.001", "s")):
        t = ent["ziele_ideal"][ziel]["tau_bauteil_us_ideal"]
        a1.plot(t, I_dev, marker=marker, ms=7, color=FARBE["mf_gamma"], mec="white", mew=1.0, ls="none", zorder=5)
        a1.annotate(f"{100 * float(ziel):g} %: τ ≈ {t / 1000:.2g} ms" if t >= 1000 else f"{100 * float(ziel):g} %: τ ≈ {t:.0f} µs",
                    (t, I_dev), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=7.5, color=TINTE)
    a1.set_xscale("log"); a1.set_yscale("log")
    a1.set_xlabel("parity lifetime τ (µs)")
    a1.set_ylabel("signal rate I (µs⁻¹)")
    a1.set_title("Minimum boxcar error P_min(I, τ) = F(I·τ)", loc="left", color=TINTE, fontsize=9)
    a1.grid(False)
    a1.legend(fontsize=7, loc="lower left", frameon=True, facecolor="white", edgecolor="none", framealpha=0.85)

    # (b) Skalengesetz mit Bauteilpunkten
    a2.axvspan(I_dev * 1.0, I_dev * 300.0, color=GITTER, alpha=0.5, lw=0, label="range checked against exact device values")
    a2.plot(x, 100 * np.exp(lp), color=FARBE["bayes"], lw=2.0, label="F(I·τ), idealised model (exact)")
    a2.plot(x[x >= 3], [100 * k["p_asym"] for k in kurve if k["x"] >= 3], color=TINTE2, lw=1.2, ls="--",
            label="asymptotic formula (10), δt = 0")
    v = ent["bauteil_vergleich"]
    a2.plot([z["x"] for z in v], [100 * z["p_min"] for z in v], ls="none", marker="D", ms=5, color=FARBE["mf_gamma"],
            mec="white", mew=0.8, label="device model, exact (N1, T2)", zorder=4)
    for ziel in (1.0, 0.1):
        a2.axhline(ziel, color=TINTE2, lw=0.8, ls=":")
        xz = ent["ziele_ideal"][f"{ziel / 100:g}"]["x"]
        a2.annotate(f"I·τ ≈ {xz:.0f}", (xz, ziel), xytext=(4, 4), textcoords="offset points", fontsize=7.5, color=TINTE)
    a2.set_xscale("log"); a2.set_yscale("log")
    a2.set_xlim(1, 1e5)
    a2.set_xlabel("I·τ")
    a2.set_ylabel("minimum boxcar error P_min [%]")
    a2.set_title("Scaling law: the error depends only on I·τ", loc="left", color=TINTE, fontsize=9)
    a2.legend(fontsize=7, loc="lower left")
    fig.suptitle("Requirement map for boxcar readout of the initial parity under symmetric switching (EXP-S1). "
                 "Device model: ω = 11.99 λ₀, n̄ = 0.3, η = 0.5, I = 0.340 µs⁻¹.\nBeyond τ = 300 µs the device "
                 "values are an order-of-magnitude extrapolation; better decoders lie lower.",
                 x=0.01, ha="left", color=TINTE, fontsize=8.5)
    fig.tight_layout()
    _speichern(fig, "anforderungskarte_s1.png")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--score-rechnen", action="store_true")
    args = ap.parse_args()
    if args.score_rechnen:
        score_rechnen()
    abbildung_fig3()
    abbildung_decodervergleich()
    abbildung_messzeit()
    abbildung_score()
    abbildung_karten()
    abbildung_endparitaet()
    abbildung_anforderungskarte()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
