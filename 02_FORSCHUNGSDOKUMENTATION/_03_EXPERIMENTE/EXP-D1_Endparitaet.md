# EXP-D1 — Dekodierung der Endparität (Etappe 7, Portfolio D1)

**Klasse:** explorativ · **Status:** ausgewertet 2026-11-24 (Lauf `EXP-D1_20261123T151409Z`), Gates bestanden, Nullresultat, `VERIFIED` (F-7.17). Vorab registriert 2026-11-20, vor jeder Rechnung.

## Frage
Bei welchen Γ_qp·T schlägt der kausale Filter der **aktuellen** Parität z(T) einen gleich kalibrierten linearen Spätfenster-Filter? Für einen Folgezyklus, etwa in der Fehlerkorrektur, zählt die Parität nach der Messung, nicht die vor ihr.

## Fixiert
- **Daten:** Basissatz aus EXP-K1, also dieselben Records, Kalibrierung und Test getrennt. Das Label ist z(T) aus der gespeicherten Endparität. Es wird nur in der Auswertung geöffnet.
- **Bayes_End:** Beide Hypothesenfilter mit Anfangsprior ½ laufen weiter. Daraus folgt P(z(T) = ± | Y) aus den Sektorgewichten beider Hypothesen. Entscheidung bei P > ½.
- **Lineare Spätfenster-Decoder:** Boxcar und MF_Γ auf dem Fenster [T − w, T]. w ∈ {500, 1000, 2500, 5000, T}, gewählt auf den Kalibrierdaten. Die Schwelle kommt aus der Kalibrierung.
- **Bewertung** bei T ∈ {2500, 5000, 10⁴} je Punkt (ω, τ) des Basissatzes.

## Vorab-Prüfungen (Orakel)
- **Exakte Vorwärtssumme:** Ein klassisches Zwei-Zustands-HMM mit Gauß-Emissionen und 3–6 Bins wird über alle Sektorpfade explizit summiert. Der Bayes_End-Algorithmus muss dieses Posterior auf < 1e-10 treffen. Geprüft wird damit auch die Mischreihenfolge.
- Γ = 0: Bayes_End entspricht dem Anfangsdecoder.
- η = 0: Das Posterior ist der Markov-Prior.

## Entscheidungsregel
- **Positiv:** Bei τ = 15 µs oder 5 µs und mindestens einem T liegt der gepaarte einseitige 95-%-Rand von P(bester Spätfenster) − P(Bayes_End) über 2 pp. Bonferroni über 2 Raten × 3 T × 2 ω, also 12 Vergleiche.
- **Sonst:** Nullresultat mit Intervallen. Das Endfehlermaß wird in jedem Fall als Ergebnis berichtet, auch ohne Vorteil.

## Einschränkungen
Symmetrische Raten, U = 1, zwei Arbeitspunkte.

## Präzisierung 2026-11-23 (vor der Rechnung)
Skript: `01_PRL_CODE/_08_ERGEBNISSE/_08_ENDPARITAET/exp_d1_endparitaet.py`. Filter: `paritaetswechsel.endparitaet_log_odds`. Orakel: VAL14.

**Bayes_End, konkret:**
- **Aufbau:** Ein Filter führt Sektorgewichte q_± und normierte Sektorzustände, der Anfangsprior ist ½.
- **Schritt je Bin**, in der Reihenfolge der Simulation (erst messen, dann kippen):
  1. Gauß-Emissionsfaktor je Sektor aus ⟨x⟩_z vor dem Messschritt.
  2. Eichinvarianter Messschritt je Sektor.
  3. Mischung mit der exakten Kippwahrscheinlichkeit.
- **Klassischer Kanal:** Für ihn ist das die exakte Vorwärtsrekursion des Zwei-Zustands-HMM; nur deshalb kann das registrierte Orakel (< 1e-10) gelten.
- **Bezug zur Registrierung:** Im Zeitkontinuum ist dieser Filter gleich der Summe der beiden Hypothesenfilter mit Prior ½. Bei endlicher Binbreite unterscheiden sich die beiden Formulierungen nur in Termen höherer Ordnung je Bin. Ohne Wechsel sind sie identisch (VAL14).
- **Binbreite:** An den Punkten mit Wechseln primär 0.2 (Recordauflösung, wie K2), zusätzlich 0.4 für den numerischen Rand. Ohne Wechsel nur 0.4; dort ist Bayes_End identisch mit dem K1-Bayes-Filter (Gate G2).

**Labels und Klassen:**
- Das Label z(T) kommt aus den gespeicherten Checkpunkt-Paritäten der K1-Records, also der Parität nach dem letzten Schritt vor T.
- Je Satz (Kalibrierung, Test) werden beide Startdateien zusammengelegt, also je 4000 Records.
- Klassen für Fehlerrate, Schwellenwahl und Stratifizierung sind z(T) = ±1 (balancierte Fehlerrate).

**Spätfenster-Decoder** (Filterbin 0.4 wie K1):
- **Boxcar_End:** Summe von dY über [T − w, T].
- **MF_Γ,End:** Gewichte w_nom(t)·e^{−2Γ(T−t)} auf [T − w, T]. Dabei ist w_nom die nominelle Mittelwertdifferenz aus K1 (ohne Wechsel, mit Einschwingen). Der Faktor e^{−2Γ(T−t)} ist die Korrelation der Parität zwischen t und T im Telegrafenprozess. Bei Γ = 0 ist das der nominelle MF.
- **Auswahl** nur auf den Kalibrierdaten: je T Decoder und Fenster mit der kleinsten Kalibrier-Fehlerrate. Bei Gleichstand zuerst Boxcar, dann das kleinere Fenster. Die Schwelle kommt aus `kalibriere_schwelle`.

**Statistik und Regel:**
- **Δ** = P(L*_End) − P(Bayes_End), gepaart und klassenstratifiziert nach z(T).
- **Einseitige Bonferroni-Grenze** über 12 Vergleiche: z_b = Φ⁻¹(1 − 0.05/12) ≈ 2.638.
- **Numerischer Rand wie in K2:** abgezogen wird r = |δ| + 1.96·SE, mit δ = gepaarte Differenz P(Bayes_End, 0.4) − P(Bayes_End, 0.2). Das ist strenger als registriert, nicht schwächer.
- **Positiv**, wenn Δ − z_b·SE − r > 2 pp bei τ = 15 µs oder 5 µs für mindestens ein (ω, T). Sonst Nullresultat mit Intervallen.

**Gültigkeitsgates** (maschinell geprüft vor der Auswertung, `gates.json`):
- **G1:** VAL14 mit drei Orakeln bestanden.
- **G2:** Ohne Wechsel stimmen die Bayes_End-Log-Odds (Bin 0.4) mit den gespeicherten K1-Bayes-LLR überein, relativ < 1e-9.
- **G3:** Der Anteil der Records mit z(T) ≠ z(0) passt zu ½(1 − e^{−2ΓT}), |z| < 4.
- **G4 (Kalibrierung):** Das mittlere Posterior P(z(T) = + | Y) passt zum Anteil z(T) = +, |z| < 4.
- Bei einer Verletzung gibt es keine Entscheidung; die Ursache wird geklärt.

**Beschreibend, ohne Entscheidung:**
- Alle Kombinationen Decoder × Fenster auf den Testdaten.
- P(Bayes_End) bei 0.2 und 0.4.
- Der naive Decoder „Anfangsparität als Endparität“ (K1-Bayes-Entscheidung, Bin 0.4) im Vergleich zu Bayes_End.

**Technische Probe:** Eine Probe (100 Records je Datei, nur 11.99/15 µs) lief vor diesem Eintrag. Ihre Werte wurden vor dem Commit dieses Eintrags nicht angesehen.

## Laufprotokoll
- **2026-11-23, Lauf `EXP-D1_20261123T151409Z`, erster Start:** Abbruch am ersten Punkt (11.99, τ = ∞). Ursache: Für diesen K1-Punkt existiert keine Scoredatei der Anfangsparität, weil seine Scores vor Einführung des Score-Zwischenspeichers in K1 entstanden. Ergebnisse waren zu diesem Zeitpunkt noch keine sichtbar.
- **Korrektur:** Für diesen Punkt kommt die Entscheidung des K1-Bayes-Filters (±1) aus den gespeicherten K1-Fehleranzeigen; die Gleichheitsregel ist dieselbe wie in `decoder.fehleranzeige`.
- **Folge für Gate G2 an diesem Punkt (Abweichung):** Geprüft werden dort identische Entscheidungen für alle Test-Records statt relativer Log-Odds < 1e-9. An 12.01/τ = ∞ bleibt G2 wie registriert. Die Korrektur ist an 12 Records geprüft (Entscheidungen identisch).
- **Fortsetzung** mit `--fortsetzen`. Die Kalibriersätze sind zwischengespeichert, das Bayes_End-Ergebnis wird jetzt je Satz sofort gesichert.

## Ergebnis (Lauf `EXP-D1_20261123T151409Z`, fertig 2026-11-24)
- **Lauf:** mit 2 Prozessen begonnen, nach Ende von N1 an einer Satzgrenze mit `--fortsetzen` und 6 Prozessen weitergeführt (Neustart 00:21 UTC; der zuvor fertig gespeicherte Satz wurde übernommen, verloren gingen 15 min Rechenzeit).
- **Gates:** G1 (VAL14) ok; G2 ok (an 11.99/∞ nach der dokumentierten Abweichung: 0 abweichende Entscheidungen); G3 und G4 an allen Punkten |z| < 4.
- **Urteil: Nullresultat.** Keine (ω, T) bei τ = 15 oder 5 µs erreicht Δ − z_b·SE − r > 2 pp.

| ω | τ (µs) | T | L*_End (Fenster) | P(L*) | P(Bayes_End) | Δ (pp) | untere Grenze (pp) | naiv − Bayes_End (pp) |
|---|---|---|---|---|---|---|---|---|
| 11.99 | ∞ | 2500 | BC (2500) | 12.6 | 11.8 | +0.83 | +0.09 | 0 |
| 11.99 | ∞ | 5000 | MF_Γ (5000) | 5.0 | 4.7 | +0.35 | −0.11 | 0 |
| 11.99 | ∞ | 10⁴ | MF_Γ (10⁴) | 1.1 | 1.0 | +0.08 | −0.14 | 0 |
| 11.99 | 15 | 2500 | MF_Γ (2500) | 17.0 | 16.3 | +0.71 | −0.25 | 0.9 |
| 11.99 | 15 | 5000 | MF_Γ (5000) | 15.0 | 14.1 | +0.93 | −0.19 | 4.2 |
| 11.99 | 15 | 10⁴ | MF_Γ (5000) | 14.0 | 12.4 | +1.63 | +0.52 | 16.6 |
| 11.99 | 5 | 2500 | MF_Γ (2500) | 23.2 | 22.9 | +0.27 | −0.79 | 4.2 |
| 11.99 | 5 | 5000 | MF_Γ (2500) | 23.1 | 22.2 | +0.97 | −0.29 | 13.8 |
| 11.99 | 5 | 10⁴ | MF_Γ (5000) | 23.6 | 22.6 | +0.99 | −0.39 | 23.6 |
| 12.01 | ∞ | 2500 | MF_Γ (2500) | 18.6 | 18.4 | +0.18 | −0.68 | 0 |
| 12.01 | ∞ | 5000 | MF_Γ (5000) | 10.6 | 10.0 | +0.58 | −0.09 | 0 |
| 12.01 | ∞ | 10⁴ | BC (10⁴) | 3.4 | 2.9 | +0.40 | −0.15 | 0 |
| 12.01 | 15 | 2500 | MF_Γ (2500) | 21.1 | 21.0 | +0.10 | −1.02 | 0.1 |
| 12.01 | 15 | 5000 | MF_Γ (5000) | 17.8 | 17.3 | +0.51 | −0.60 | 3.8 |
| 12.01 | 15 | 10⁴ | MF_Γ (10⁴) | 18.0 | 15.9 | +2.02 | +0.64 | 13.1 |
| 12.01 | 5 | 2500 | MF_Γ (2500) | 25.6 | 25.8 | −0.17 | −1.44 | 3.0 |
| 12.01 | 5 | 5000 | MF_Γ (5000) | 28.1 | 27.1 | +1.00 | −0.43 | 9.9 |
| 12.01 | 5 | 10⁴ | MF_Γ (5000) | 26.3 | 25.9 | +0.43 | −0.83 | 20.7 |

(„untere Grenze“ = Δ − z_b·SE − r mit z_b = 2.638; „naiv“ = K1-Bayes-Entscheidung der Anfangsparität als Endparität.)

**Einordnung:**
- Der volle Bayes-Filter der Endparität ist im Mittel 0–2 pp besser als der beste lineare Spätfenster-Decoder, aber nirgends um die registrierten 2 pp gesichert. Der lineare Decoder MF_Γ (Matched Filter mit Gewicht e^{−2Γ(T−t)}) ist also für die Endparität fast optimal.
- Bei Wechseln sättigt der Endfehler mit T: ab einem Fenster von etwa 2500–5000 hilft längeres Messen nicht mehr, weil ältere Daten nichts über die heutige Parität sagen. Bei τ = 5 µs liegt diese Untergrenze bei 22–26 %.
- Die Anfangsparität als Endparität auszugeben ist bei langen Messzeiten stark falsch (bis 24 pp). Das ist erwartet und zeigt, dass die beiden Fehlermaße verschiedene Fragen beantworten.
- Befund F-7.17.
- **Abbildung:** `abbildungen/endparitaet_d1.png` (Endfehler von Bayes_End, L*_End und naiv über T, je ω und τ; erzeugt mit `_09_ABBILDUNGEN/abbildungen_etappe7.py`, Funktion `abbildung_endparitaet`). Sie zeigt die Sättigung des Endfehlers bei Wechseln und den wachsenden Abstand des naiven Decoders.
