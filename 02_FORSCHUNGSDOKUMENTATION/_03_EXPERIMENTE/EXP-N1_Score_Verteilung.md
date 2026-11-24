# EXP-N1 — Fehlerraten linearer Decoder ohne Monte Carlo (Etappe 7, Portfolio N1)

**Klasse:** Methode/Benchmark · **Status:** `OPEN` — vorab registriert 2026-11-20.

## Frage
Lassen sich Boxcar- und feste MF-Fehlerraten mit Paritätswechsel deterministisch und genauer als mit 4000 Testrecords berechnen? Das Ergebnis wäre ein unabhängiger Benchmark für EXP-K1, A1 und weitere Wege.

## Methode
- Linearer Score S = ∫ w(t) dY. Charakteristische Funktion über den gekippten Generator:

  φ_h(k) = e^{−k²∫w²dt/2} · Tr{𝒯 exp[∫(ℒ + i k w(t) 𝒞) dt] ρ_h(0)}, mit 𝒞ρ = cρ + ρc†.

  w(t) wird abschnittsweise konstant angesetzt. Mit Wechseln enthält ℒ die Blöcke ℒ_± − Γ und die Kopplungen Γ.
- Die Verteilungsfunktion kommt aus Gil-Pelaez-Inversion. Die Schwelle minimiert R(s) = [F₊(s) + 1 − F₋(s)]/2.
- Unabhängiger Code: eigener Blockgenerator. Weder der Rouchon-Schritt noch die Trajektorienfunktionen werden verwendet.

## Vorab-Prüfungen
- **Normierung und Momente:** φ(0) = 1. Die ersten beiden Momente stimmen mit Mittelwert-Record und Varianz überein.
- **Gauß-Grenzfall:** Ein dispersiver linearer Pointer ohne Wechsel liefert die analytische erfc-Formel auf < 1e-6.
- **Konvergenz:** Fourier-Schritt halbiert, k-Bereich erweitert, Cutoff 8 → 12. Änderung jeweils < 0.01 pp.
- **Gutachten-Gegenprobe:** Boxcar bei 11.99, τ = ∞, T = 2500/5000 ergibt 0.1285/0.0523. Bei τ = 15 µs und T = 5000/10⁴ ergibt sich 0.1518/0.1948, jeweils auf ±0.05 pp.

## Entscheidungsregel
- **Benchmark freigegeben**, wenn alle Vorab-Prüfungen bestehen und die Abweichung zu den archivierten Monte-Carlo-Boxcar-Raten (E3, P1) bei mindestens 90 % der Punkte innerhalb der Wilson-Intervalle liegt.
- **Anschließend deterministische Karten:**
  - Boxcar-T*(τ) auf feinem T-Raster für τ ∈ {5, 10, 15, 30, 100} µs.
  - Test der Regel „T* ≈ τ/3“: Sie gilt als widerlegt, wenn T*/τ über das Raster um mehr als Faktor 1.5 variiert.

## Präzisierung 2026-11-23 (vor Freigabe-Vergleich und Karten)
Skript: `01_PRL_CODE/_08_ERGEBNISSE/_07_EXAKTE_FEHLERRATEN/exp_n1_karten.py`. Für viele Messzeiten nutzt es ein gemeinsames k-Gitter (`boxcar_fehlerrate_gitter`, in VAL12 gegen die Einzelrechnung geprüft).

**Vorab-Prüfungen, konkret:**
- **Normierung:** |φ(0) − 1| < 1e-10.
- **Erstes Moment mit Wechseln:** Bei 11.99, τ = 15 µs und T = 5000 wird der Mittelwert mit dem Integral des Mittelwert-Records der gekoppelten Mastergleichung verglichen, relativ < 1e-4.
- **Zweites Moment:** Ohne Wechsel wird die Varianz-Steigung [Var(10⁴) − Var(5000)]/5000 mit der Rauschdichte D aus der Quanten-Regression verglichen, relativ < 1e-4. Die Steigung hängt nicht vom Startzustand ab.
- **Gauß-Grenzfall:** wie VAL12.
- **Konvergenz:** an den Punkten (11.99, ∞, 5000), (11.99, 15 µs, 5000 und 10⁴), (11.99, 5 µs, 2500) und (12.01, 15 µs, 5000). Variiert werden der halbierte Fourier-Schritt, der k-Bereich ×1.5 und der Cutoff 8 → 12 bei unverändertem Arbeitspunkt. Jede Änderung muss < 0.01 pp bleiben. Der Cutoff-Vergleich beantwortet zugleich Gutachtenpunkt F11 für den Boxcar-Score.
- **Gutachten-Gegenprobe:** wie registriert.

**Freigabe:**
- **Monte-Carlo-Punkte:** E3 Lauf 2 (`EXP-E3_20261117T194320Z`, 10 Punkte, τ = ∞) und P1 (`EXP-P1_20261118T152412Z`, Boxcar, 5 Lebensdauern × 6 Messzeiten = 30 Punkte), zusammen 40. E3 Lauf 1 ist ungültig (F-3.4) und wird nicht verwendet.
- **„Innerhalb der Wilson-Intervalle“** heißt: innerhalb der archivierten Grenzen `lo`/`hi` aus den CSV-Dateien, so wie dort berichtet (einschließlich der dort verwendeten Mehrfachkorrektur). Ergänzend, ohne Einfluss auf die Regel, kommen unkorrigierte 95-%-Wilson-Intervalle mit n = 4000 und z-Werte hinzu.
- **Erwartete Systematik:** Die Monte-Carlo-Raten benutzen eine auf Kalibrierdaten gewählte Schwelle, die exakte Rechnung die optimale. Die MC-Werte liegen daher im Mittel leicht darüber. Sie werden nicht korrigiert.
- **Freigegeben** wird, wenn alle Vorab-Prüfungen bestehen, die Arbeitspunkte (I0, θ) aus E2 den in E3 archivierten gleichen und mindestens 36 von 40 Punkten innerhalb liegen. Andernfalls gibt es keine Karten, und die Ursache wird geklärt.

**Karten:**
- **Entscheidende Frequenz** ist 11.99, weil die Regel „τ/3“ dort formuliert wurde (Etappe 6). 12.01 wird beschreibend mitgerechnet.
- **Definition:** T* ist das Minimum von P_Boxcar(T) bei optimaler Schwelle je T.
- **Grobraster:** T/τ = 0.02, 0.04, …, 1.00. Liegt das Minimum am Rand, wird das Raster erweitert: bis 2τ (Schritt 0.04τ) bzw. unter 0.02τ (Schritt 0.002τ).
- **Feinraster:** ±0.02τ um das Grobminimum, Schritt 0.001τ. T* kommt aus einer Parabel durch die fünf Punkte um das Feinminimum.
- **Regel wie registriert:** Der Variationsfaktor max(T*/τ)/min(T*/τ) wird über τ ∈ {5, 10, 15, 30, 100} µs bei 11.99 bestimmt. Ist er > 1.5, ist „T* ≈ τ/3“ widerlegt.
- **Zusatz:** Ist die Regel nicht widerlegt, gilt „τ/3“ nur als bestätigt, wenn das geometrische Mittel c von T*/τ in [1/4.5, 1/2] liegt, also höchstens Faktor 1.5 von 1/3 entfernt. Sonst gilt T* ∝ τ, aber mit einem anderen Faktor.
- **Beschreibend, ohne Entscheidung:**
  - P_min(τ).
  - Flaches Fenster: der T-Bereich mit P ≤ P_min + 0.5 pp, interpoliert aus dem Grobraster.
  - Exponent α aus log T* = α log τ + b.
- **Konvergenz der Karten:** An T* für τ = 5 und 100 µs (11.99) werden der Fourier-Schritt halbiert und der k-Bereich ×1.5 erweitert, je < 0.01 pp. Sonst werden die Karten als nicht konvergiert markiert.
- **Technische Probe:** Eine Probe (reduziertes k-Gitter, nur τ = 15 µs) lief vor diesem Eintrag. Ihre Freigabe- und Kartenwerte wurden vor dem Commit dieses Eintrags nicht angesehen.

## Ergebnis (Lauf `EXP-N1_20261123T151334Z`, 2026-11-24)
- **Vorab-Prüfungen:** bestanden (`vorpruefungen.json`).
- **Freigabe:** 40/40 Punkte innerhalb (Schwelle 36), z-Mittel 0.21, z-Streuung 0.73, Arbeitspunkte gleich → **freigegeben**.
- **Karten-Konvergenz:** halber Fourier-Schritt ≤ 9e-14, k-Bereich ×1.5 ≤ 1e-16 (Schwelle 1e-4) → konvergiert.
- **Karten bei 11.99 (entscheidend):**

| τ (µs) | T* (µs) | T*/τ | P_min (%) | Fenster P ≤ P_min + 0.5 pp (T/τ) |
|---|---|---|---|---|
| 5 | 1.967 | 0.393 | 24.301 | 0.292–0.524 |
| 10 | 2.941 | 0.294 | 18.355 | 0.223–0.384 |
| 15 | 3.619 | 0.241 | 15.117 | 0.184–0.314 |
| 30 | 4.939 | 0.165 | 10.334 | 0.127–0.215 |
| 100 | 7.599 | 0.076 | 4.716 | 0.058–0.104 |

- **Entscheidung:** Variationsfaktor 5.18 > 1.5 → „T* ≈ τ/3“ **widerlegt**. Lokaler Exponent α = 0.45.
- **12.01 (beschreibend):** T*/τ = 0.445 / 0.352 / 0.298 / 0.213 / 0.104, Faktor 4.26, α = 0.51.
- Kein Minimum am Rand des Grob- oder Feinrasters. Befund F-7.15.
