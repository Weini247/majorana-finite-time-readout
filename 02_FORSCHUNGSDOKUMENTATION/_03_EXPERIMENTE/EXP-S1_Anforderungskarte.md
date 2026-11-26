# EXP-S1 — Anforderungskarte: minimale Boxcar-Fehlerrate als Funktion von Signalrate und Lebensdauer (Etappe 7, Block B)

**Klasse:** Modellrechnung, deterministisch · **Status:** ausgewertet 2026-11-24 (Lauf `EXP-S1_20261124T212049Z`), Gates bestanden (F-7.23). Registriert 2026-11-24 vor der Rechnung (`ab5b5b3`).

## Frage
Wie klein kann die Fehlerrate einer Boxcar-Auslese der Anfangsparität werden, wenn die Parität mit der mittleren Lebensdauer τ wechselt und das Signal mit der Rate I Information liefert? Welches Produkt I·τ braucht man für P_min = 10⁻² und 10⁻³? Wo liegt das Modell des Benjadi-Egger-Bauteils (ω = 11.99, n̄ = 0.3, η = 0.5) in dieser Karte?

## Begriffe
- **Signalrate I:** Exponent des wechselfreien Fehlers, P₀(T) ∝ e^{−IT}. Bei zwei Gaußpegeln mit Abstand d und Rauschdichten D₊, D₋ gilt I = k²/2 mit k = d/(√D₊ + √D₋). Für das Bauteilmodell folgt aus den exakten Zutaten (Q1-Paket) I = 0.3401 µs⁻¹, also 1/I = 2.94 µs.
- **Skalengesetz:** Im idealisierten Modell (unten) hängt P_min nur vom Produkt x = I·τ ab: P_min = F(I·τ). Die Karte über (I, τ) besteht also aus den Linien I·τ = konstant.

## Verfahren
- **Idealisiertes Modell:** symmetrischer Telegrafenprozess (Rate Γ = 1/τ je Richtung), zwei Pegel ±d/2, gleiche weiße Rauschdichte D, kein Einschwingen, keine Wechselflächen, Boxcar mit optimaler Schwelle je T.
  - In diesem Modell ist die pfadbedingte Gauß-Mischung (Gl. 5 aus EXP-T1) **exakt**: Bei j Wechseln sind die Wechselzeiten gleichverteilt, der Zeitanteil in der Anfangsparität ist daher Beta(⌊j/2⌋+1, ⌈j/2⌉)-verteilt, und der Score ist bei gegebenem Pfad gaußisch mit Varianz D·T.
  - Gerechnet wird mit der geprüften Projektumsetzung (`t1_nachrechnung.GaussMischung`, Tests in `_06_TESTS/_05_THEORIE`), mit idealisierten Zutaten (B = A = v = 0, D₊ = D₋) und ohne Anker.
  - F(x) wird auf x = 10^0 … 10^5 berechnet (41 Punkte, logarithmisch), T* durch Minimierung über T.
- **Bauteilvergleich (beschreibend):** F(I·τ) mit I = 0.3401 µs⁻¹ gegen die exakten P_min des Bauteilmodells aus N1 (τ = 5, 10, 15, 30, 100 µs) und T2 (τ = 1, 2, 3, 50, 300 µs). Die Differenz zeigt, wie stark Einschwingen, Wechselflächen, ungleiche Rauschdichten und Nicht-Gaußförmigkeit das idealisierte Ergebnis verschieben.
- **Bauteil-Schätzung (beschreibend):** τ, bei dem die geprüfte Gauß-Mischung mit den echten Bauteilzutaten (Gl. 5 mit Anker) P_min = 10⁻² bzw. 10⁻³ erreicht.
- **Asymptotik (beschreibend):** Vergleich von F mit der Näherung Gl. (10) der Blindvorhersage, P_min ≈ (IT* + 1)/(2Iτ) − δt/(2τ), hier mit δt = 0 und IT* aus Gl. (9).
- **Skript:** `01_PRL_CODE/_08_ERGEBNISSE/_07_EXAKTE_FEHLERRATEN/exp_s1_anforderungskarte.py`.

## Gates (vor der Auswertung)
- **G1 (unabhängige Methode):** F(x) aus der Gauß-Mischung gegen das diskretisierte Telegrafenmodell (`telegraf_fourier.fehlerraten`, VAL13, Binbreite h = 0.002/I, Boxcar) bei x = 3, 30, 300 und 3000, je am T* der Gauß-Mischung. Toleranz |ΔP| ≤ max(2·10⁻⁵, 1 % von P).
- **G2 (Grenzfall ohne Wechsel):** G(T, Γ = 0) gleich der geschlossenen Formel Φ(−d√T/(2√D)) an drei T, |Δ| < 10⁻⁹.
- **G3 (Skalengesetz):** F hängt nur von x ab. Geprüft an x = 30 mit zwei verschiedenen Paaren (I, τ), |ΔP| < 10⁻⁸.
- Ist ein Gate verletzt, wird keine Karte ausgegeben.

## Was berichtet wird
- F(x) und T*·I(x) als Tabelle und Kurve; x für P_min = 10⁻² und 10⁻³ (Nullstelle in log x).
- Karte P_min über τ (µs) und I (µs⁻¹) mit Konturen 30, 10, 3, 1, 0.3 und 0.1 %. Eingetragen: die Bauteillinie I = 0.3401 µs⁻¹ mit dem geprüften Bereich τ = 1–300 µs.
- Bauteilvergleich und Bauteil-Schätzung mit klarer Kennzeichnung der Extrapolation.

## Gültigkeit (vorab festgelegt)
- **Exakt** ist F nur im idealisierten Modell: weißes Rauschen, symmetrische Wechsel, sofortige Pegel, Boxcar-Decoder.
- **Geprüft** ist die Übertragung auf das Bauteilmodell nur, soweit der Bauteilvergleich reicht: ω = 11.99, n̄ = 0.3, τ = 1–300 µs, also I·τ = 0.34–102.
- **Extrapolation:** Für P_min = 10⁻² und 10⁻³ liegt das Bauteil weit jenseits von 300 µs. Dort gilt die Bauteil-Schätzung nur als **Größenordnung**: Die wechselfreie Fehlerflanke ist dort nicht exakt gerechnet (Anker nur bis T = 10⁴), und die Nicht-Gaußförmigkeit kann bei kleinen Fehlern wachsen.
- Bessere Decoder (MF, Bayes) liegen niedriger; die Karte ist eine Anforderung für Boxcar.
- Reale Paritäts-Lebensdauern werden hier nicht eingesetzt. Die Literaturwerte waren bei der Registrierung noch nicht im Volltext geprüft (siehe Nachtrag).

## Ergebnis (2026-11-24)
Lauf `EXP-S1_20261124T212049Z`, 110 s. Ein erster Start brach vor jeder Ausgabe an einem Programmierfehler ab (vertauschte Rückgabewerte); er wurde gelöscht und nach der Korrektur neu gestartet.

**Gates:**
- **G1:** Gauß-Mischung gegen Telegrafenmodell: 19.108 / 19.088 % (I·τ = 3), 5.0966 / 5.0936 % (30), 0.8741 / 0.8737 % (300), 0.1237 / 0.1237 % (3000). Größte relative Abweichung 0.11 % (Toleranz 1 %).
- **G2:** ≤ 1e-9. **G3:** zwei Paare (I, τ) mit I·τ = 30 gleich auf < 1e-8.

**Skalengesetz (idealisiertes Modell, Boxcar):**

| I·τ | 1 | 4.2 | 17.8 | 75 | 316 | 1334 | 5623 | 23714 | 10⁵ |
|---|---|---|---|---|---|---|---|---|---|
| P_min (%) | 28.3 | 16.4 | 7.24 | 2.62 | 0.837 | 0.250 | 0.0713 | 0.0198 | 0.0054 |
| I·T* | 0.44 | 1.08 | 2.04 | 3.20 | 4.45 | 5.75 | 7.08 | 8.44 | 9.80 |

- **P_min = 1 %:** I·τ = 254 (I·T* = 4.25). **P_min = 0.1 %:** I·τ = 3826 (I·T* = 6.73).
- **Asymptotik Gl. (9)/(10):** ab I·τ = 100 höchstens 5.2 % relativ daneben, bei 10⁵ nur 0.4 %. Bei kleinen I·τ überschätzt sie den Fehler deutlich (I·τ = 1: 60 % statt 28 %).

**Bauteilvergleich (I = 0.3401 µs⁻¹):**

| τ (µs) | 1 | 2 | 3 | 5 | 10 | 15 | 30 | 50 | 100 | 300 |
|---|---|---|---|---|---|---|---|---|---|---|
| exakt (%) | 37.06 | 32.01 | 28.69 | 24.30 | 18.36 | 15.12 | 10.33 | 7.54 | 4.72 | 2.09 |
| F(I·τ) (%) | 36.06 | 31.30 | 28.13 | 23.88 | 18.08 | 14.91 | 10.21 | 7.45 | 4.67 | 2.07 |
| Differenz (pp) | +1.01 | +0.71 | +0.57 | +0.42 | +0.27 | +0.21 | +0.13 | +0.08 | +0.05 | +0.02 |

- Das Bauteilmodell ist überall etwas schlechter als das idealisierte Modell. Die Differenz fällt ungefähr wie 1/τ; relativ sinkt sie von 2.7 % auf 0.9 %. Ursache sind Einschwingen und Wechselflächen, die bei kurzen Messzeiten stärker zählen.

**Bauteil-Schätzung (Gl. 5 mit Bauteilzutaten, Extrapolation):**
- **1 %:** τ ≈ 755 µs, T* ≈ 12.7 µs. **0.1 %:** τ ≈ 11.3 ms, T* ≈ 19.9 µs. Beide T* liegen jenseits der Ankerdaten (T = 10⁴ ≈ 8 µs).
- Das idealisierte Modell gibt fast dieselben Werte (748 µs, 11.25 ms). Als Größenordnung: **Das Bauteilmodell braucht für 1 % Boxcar-Fehler eine Paritäts-Lebensdauer von knapp 1 ms, für 0.1 % etwa 10 ms.**
- Umgekehrt gelesen: Bei τ = 15 µs bräuchte man für 1 % eine Signalrate von etwa 17 µs⁻¹, also rund 50-mal mehr als das Bauteilmodell liefert; für 0.1 % etwa 750-mal mehr.

**Einordnung:**
- Das Skalengesetz macht aus zwei Größen eine: Messstärke und Lebensdauer zählen nur als Produkt. Das Gesetz gilt exakt im idealisierten Modell. Für das Bauteilmodell ist es im geprüften Bereich auf ≤ 1 pp (bei τ ≥ 30 µs ≤ 0.13 pp) richtig.
- Die Zahlen sind Anforderungen für Boxcar. Ein Bayes-Filter liegt bei Wechseln etwa 1–1.6 pp tiefer (EXP-K2, τ = 5–15 µs). Wie sich das bei kleinen Fehlern auswirkt, ist nicht untersucht.
- Ob reale Bauteile τ ≈ 1–10 ms erreichen, kann erst nach der Literaturprüfung gesagt werden (siehe Nachtrag).

## Nachtrag 2026-11-24 — Einordnung realer Bauteile (nach der Literaturprüfung, F-7.24)
- **Gemessene Lebensdauern:** 14.5 µs (Tetron, interner Prozess), 1.85–2 ms (Kitaev-Kette, Interferometer), 12.4 ms (Tetron, externe Vergiftung), 22 s (InAs–Pb). Für das Bauteilmodell (1 % bei τ ≈ 0.75 ms, 0.1 % bei ≈ 11 ms) liegen die ms-Werte also gerade im Bereich von 1 % bis 0.1 %; der interne 14.5-µs-Prozess liegt weit darunter (≈ 15 %).
- **Experimente in der Karte (beschreibend):** Mit I = 1/(2·t_SNR=1): Nature 2025 bei I·τ ≈ 270 → F ≈ 0.95 % (berichtet 1 %), Kitaev-Kette bei I·τ ≈ 23 → F ≈ 6.1 % (berichtet 6 %). Das ist Konsistenz der Größenordnung, keine Prüfung (andere Auslese, berichtete Fehler sind Modellschätzungen, SNR-Definition bei Nature 2025 nicht wörtlich geprüft).
