# EXP-K1 — Decodervergleich mit eichinvariantem Filter und gepaarter Statistik (Etappe 7, K-4)

**Klasse:** konfirmatorisch · **Status:** abgeschlossen 2026-11-22 (Lauf `EXP-K1_20261120T115344Z`), Gates bestanden; K1-A `FAILED` → K1-B numerisch unentschieden, Folgelauf EXP-K2; K1-C entschieden (F-7.5 bis F-7.7). Vorab registriert 2026-11-20, vor jeder EXP-K1-Rechnung.

## Fragen
- **K1-A (Numerik):** Wie groß ist der Diskretisierungseinfluss des Bayes-Filters mit neuem Schema auf die Fehlerrate? Verglichen wird Filterbin 0.4 mit 0.2 auf denselben Records.
- **K1-B (Decoder):** Ist der Bayes-Filter dem besten linearen Decoder um mehr als 2 pp überlegen, oder liegt der Vorteil sicher unter 2 pp?
- **K1-C (Messzeit):** Steigt die Fehlerrate von Bayes bzw. MF_Γ zwischen T* und T = 10⁴ messbar an?

## Fixiert
- Modell, Messkanal, η, n̄*, Cutoff wie EXP-P1. Schema „symmetrisch“ für Simulation und Filter.
- ω ∈ {11.99, 12.01}, τ ∈ {∞, 15 µs, 5 µs}, also 6 Punkte.
- Je Punkt und Startparität 2000 Kalibrier- und 2000 Testrecords. Seed-Basis 8000, disjunkt zu E3/P1/P2.
- dt = 0.2, gespeicherte Binbreite 0.2. Records werden als float32 gespeichert (Basissatz für D1/D2/D5).
- T-Raster {500, 1000, 2500, 5000, 7500, 10⁴}.
- **Decoder:**
  - MF_nom, MF_Γ, Boxcar: Schwelle aus Kalibrierdaten (korrigierte Schwellenwahl K-2).
  - Bayes: Filterbin 0.4, Schwelle 0. Zusätzlich Bayes_fein mit Filterbin 0.2 nur für K1-A, und zwar an den Punkten (12.01, 15 µs) und (11.99, 15 µs). Die Einschränkung auf zwei Punkte erfolgt aus Laufzeitgründen und wurde vor dem Lauf festgelegt.
- **Auswahl auf Kalibrierdaten:** T* je Decoder (erstes Minimum). Der „beste lineare“ Decoder L* ist der lineare Decoder mit der kleinsten Kalibrierfehlerrate bei seinem T*. Die Testdaten werden danach einmal ausgewertet.
- **Export:** je Testrecord und Decoder die Fehleranzeige bei jedem T (gepaart).

- Skript `_08_ERGEBNISSE/_05_KORREKTUR/exp_k1_decodervergleich.py`. Ausgaben: `exp_k1.csv`, `vergleiche.json`, `gates.json`, `entscheidung.json` (nur bei bestandenen Gates), gepaarte Fehleranzeigen und Records in `10_Raw_Outputs/<lauf>/`.

## Entscheidungsregeln
- **K1-A:** Der numerische Einfluss gilt als ausreichend klein, wenn an beiden K1-A-Punkten die obere Grenze des gepaarten zweiseitigen 95-%-Intervalls von |P(Bayes_0.4) − P(Bayes_0.2)| bei T*_Bayes unter 0.25 pp liegt. Andernfalls gilt K1-B als numerisch unentschieden, und ein Folgelauf mit Filterbin 0.2 an allen Punkten wird registriert.
- **K1-B:** Gepaarte Differenz Δ = P(L*) − P(Bayes) je Punkt. Der Standardfehler ist klassenstratifiziert, ¼(s₊²/n₊ + s₋²/n₋). Bonferroni über 6 Punkte, einseitig 95 % je Richtung.
  - **Primärpunkt:** ω = 12.01, τ = 15 µs (vorab benannt wegen des Gutachtenbefunds 1.90 pp).
  - **Bayes-Vorteil:** am Primärpunkt Untergrenze von Δ > 0 bei einseitigem 95 %, ohne Korrektur. Als **„> 2 pp“** nur, wenn die Untergrenze > 2 pp ist.
  - **Äquivalenz „Vorteil < 2 pp“:** Bonferroni-Obergrenze von Δ < 2 pp an allen 6 Punkten.
  - **Sonst:** unentschieden, mit Angabe der Intervalle.
- **K1-C:** Gepaarte Differenz P(T = 10⁴) − P(T*) auf denselben Records, je Decoder. „Anstieg“, wenn die Bonferroni-Untergrenze (6 Punkte × 4 Decoder) > 0 ist. „Flach“, wenn die Obergrenze < 1 pp ist. Sonst unentschieden.

## Gültigkeitsgates (im Skript, `gates.json`)
- Bayes-LLR-Mittel bei T_max zeigt für beide Startparitäten zur wahren Parität.
- Anteil der Records mit ungerader Wechselzahl bei T_max liegt im Intervall um ½(1 − e^{−2ΓT}), |z| < 4.
- τ = ∞ bei 11.99, Boxcar: Testfehlerrate bei T = 2500/5000 im Wilson-Intervall der unabhängigen Fourier-Rechnung des Gutachtens (0.1285/0.0523) bzw. von EXP-N1, sobald verfügbar.
- Energieverschiebungs-Nulltest im Lauf: LLR-Differenz bei H₋ → H₋ + 2·1 auf 50 Records < 1e-8.

## Bekannte Einschränkungen
- Nur 2 Arbeitspunkte und 3 Raten. Ein grobes T-Raster.
- Die Anfangsparität ist das Ziel. Die Endparität behandelt EXP-D1 auf denselben Records.

## Laufprotokoll (Abweichungen, keine Änderung der Regeln)
- 2026-11-20 20:39–00:23: Lauf ohne Fehlermeldung beendet, Ursache unbekannt. 2026-11-21 05:30: Neustart durch ein geplantes Windows-Update (Ereignis 1074, TrustedInstaller).
- Ab Punkt 2 werden die Scores aus den gespeicherten float32-Records berechnet, auch beim Erststart. Punkt 1 wurde aus float64 gerechnet. Der Rundungsunterschied liegt bei relativ ~1e-7 und ist für die Entscheidungen bedeutungslos.
- Zwischenergebnisse (Scores) werden je Record-Satz gespeichert. Die Fortsetzung mit `--fortsetzen` nutzt dieselben Seeds; auf einem Probelauf reproduziert sie das Ergebnis bitgenau.
- 2026-11-21 12:2x Fortsetzung, 2026-11-22 15:58 beendet. Gesamtrechenzeit der 6 Punkte etwa 31 h.
- Das Boxcar-Gate gegen die Fourier-Werte wird vom Skript nicht in `gates.json` geschrieben; nachträglich aus `exp_k1.csv` geprüft: 0.12625 [0.1124, 0.1415] ∋ 0.1285, 0.04725 [0.0388, 0.0574] ∋ 0.0523.
