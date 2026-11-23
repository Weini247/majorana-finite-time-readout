# EXP-K2 — Bayes-Filter auf Filterbin 0.2 an allen K1-Punkten (Etappe 7, Folgelauf zu K1-A)

**Klasse:** konfirmatorisch (numerische Nachschärfung) · **Status:** abgeschlossen 2026-11-23 (Lauf `EXP-K2_20261122T193252Z`), Gates bestanden. K2-B: Bayes-Vorteil am Primärpunkt nach Regel bestätigt (Untergrenze mit Rand +0.02 pp), „> 2 pp“ nicht, Äquivalenz < 2 pp nicht gezeigt; K2-C: Bayes flach an allen Punkten (F-7.8, F-7.9). Vorab registriert 2026-11-22, vor jeder EXP-K2-Rechnung.

## Anlass
EXP-K1 hat K1-A nicht bestanden. An beiden Prüfpunkten liegt die obere Grenze von |P(Bayes_0.4) − P(Bayes_0.2)| bei 0.41 bzw. 0.33 pp, erlaubt waren 0.25 pp. Die Regel von EXP-K1 verlangt deshalb diesen Folgelauf, und K1-B gilt bis dahin als numerisch unentschieden (F-7.5).

## Fragen
- **K2-B:** Wie lauten die K1-B-Entscheidungen, wenn der Bayes-Filter auf Bin 0.2 läuft und der verbleibende Diskretisierungsfehler als Rand mitgeführt wird?
- **K2-C:** Bleibt Bayes auch auf Bin 0.2 zwischen T* und T = 10⁴ flach?

## Fixiert
- **Daten:** dieselben Records wie EXP-K1 (Lauf `EXP-K1_20261120T115344Z`, float32, Binbreite 0.2), nur die Testsätze. Es werden keine neuen Records simuliert.
- **Filter:** Schema „symmetrisch“, Filterbin 0.2 (= Recordbin), Schwelle 0.
- **Übernommen aus K1, nicht neu gewählt:**
  - T*_Bayes kommt aus den K1-Kalibrierdaten (Bin 0.4). So wurde auch Bayes_fein in K1-A behandelt.
  - L* und die Schwellen der linearen Decoder kommen aus der K1-Kalibrierung.
  - Die Fehleranzeigen der linearen Decoder stammen aus `fehleranzeigen_*.npz` von K1.
- **Bayes_0.2 an den beiden K1-A-Punkten** (12.01/15 µs, 11.99/15 µs): Die Scores `bayes_fein` aus K1 werden übernommen. Es ist dieselbe Rechnung auf denselben Records. An den übrigen 4 Punkten wird neu gerechnet.
- **Numerischer Rand je Punkt:** r = |δ| + 1.96·SE(δ), mit δ = P(Bayes_0.4) − P(Bayes_0.2) gepaart bei T*_Bayes. Die Annahme dahinter: Der Fehler ist mindestens erster Ordnung in der Binbreite, der Rest von 0.2 nach 0 ist also höchstens so groß wie der Schritt von 0.4 nach 0.2.
- Skript `_08_ERGEBNISSE/_05_KORREKTUR/exp_k2_bayes_fein.py --k1 EXP-K1_20261120T115344Z`. Ausgaben: `exp_k2.csv`, `vergleiche.json`, `gates.json`, `entscheidung.json`.

## Entscheidungsregeln
Δ = P(L*) − P(Bayes_0.2), gepaart und klassenstratifiziert wie in K1. z₁ = 1.645, z_b = Φ⁻¹(1 − 0.05/6).
- **Bayes-Vorteil (Primärpunkt 12.01, 15 µs):** Δ − z₁·SE − r > 0.
- **„> 2 pp“:** Δ − z₁·SE − r > 2 pp.
- **Äquivalenz „Vorteil < 2 pp“:** Δ + z_b·SE + r < 2 pp an allen 6 Punkten.
- **Sonst:** unentschieden, mit Angabe der Intervalle.
- **K2-C:** gepaart P(T = 10⁴) − P(T*) für Bayes_0.2, Bonferroni über 6 Punkte × 4 Decoder wie K1-C. „Flach“, wenn die Obergrenze < 1 pp ist; „Anstieg“, wenn die Untergrenze > 0 ist.

## Gültigkeitsgates (`gates.json`)
- Das Bayes_0.2-LLR-Mittel bei T_max zeigt für beide Startparitäten zur wahren Parität.
- Energieverschiebungs-Nulltest auf Bin 0.2 (50 Records): < 1e-8.
- An den K1-A-Punkten: Neu gerechnete Scores auf den ersten 20 Records stimmen mit den übernommenen `bayes_fein` überein (relativ < 1e-9).

## Laufprotokoll (Abweichungen, keine Änderung der Regeln)
- 2026-11-22 19:30: Fehlstart, sofort abgebrochen. Für K1-Punkt 1 (11.99, τ = ∞) gibt es keine Score-Datei, weil er vor dem Score-Cache gerechnet wurde. Das Skript lädt die Datei jetzt nur, wenn sie existiert. Probe ohne Score-Dateien: Ergebnis identisch. Log: `exp_k2_lauf_fehlstart.log`.
- Bei Punkt 1 stammen die Bin-0.4-Fehleranzeigen aus float64-Records, die Bin-0.2-Scores aus den gespeicherten float32-Records. Der Rundungsunterschied (relativ ~1e-7) ist für den Rand r bedeutungslos.
- 2026-11-22 19:32 bis 2026-11-23 06:18: Lauf ohne Abbruch (≈ 10.8 h). An den beiden K1-A-Punkten wurden die `bayes_fein`-Scores übernommen (Übernahme-Gate relativ 0.0).
- Numerischer Rand r je Punkt 0.07–0.41 pp. Am größten ist er bei 11.99/15 µs (δ = 0.15 pp, wie in K1-A).

## Bekannte Einschränkungen
- Die Testrecords sind seit K1 geöffnet. K2 ändert nur die Filternumerik und wählt nichts auf Testdaten. Eine unabhängige Bestätigung ist das nicht.
- Die Fehlerordnung in der Binbreite ist mit zwei Binbreiten nicht prüfbar. Bin 0.1 würde neue Records verlangen (Option K2b, nur bei Bedarf).
- T*_Bayes bleibt aus der Bin-0.4-Kalibrierung gewählt, so wie in K1-A. Ein auf Bin 0.2 kalibriertes T* könnte abweichen. Die Testdaten werden dafür bewusst nicht herangezogen.
