# EXP-T1 — Analytische Blindvorhersage der optimalen Messzeit (Etappe 7, Theorie)

**Klasse:** Theorietest · **Status:** Vergleich vollständig ausgewertet 2026-11-24 (T1-A/B/C bestätigt, T1-D beschreibend, F-7.20); Theorie `VERIFIED` für τ = 1–300 µs nach EXP-T2 (F-7.19, extern vorgeschlagen, im Projekt geprüft) — registriert 2026-11-23, 18:21 UTC, vor Abschluss der N1-Karten.

## Herkunft
- **Paket:** nicht veröffentlicht. Es enthält Modell und exakte Zutaten, aber keine Fehlerraten mit Wechseln und keine T*-Werte. Die für die Nachrechnung nötigen Zutaten liegen in `11_Processed_Outputs/THEORIE-ZUTATEN_Q1/`. Eine zweite Frage des Pakets (Messstärke) betrifft einen nicht veröffentlichten Projektteil und ist hier ausgelassen.
- **Vorhersage:** Ein externes Sprachmodell hat sie erstellt; die Projektleitung hat das Paket übergeben. Die Antwort ist nicht veröffentlicht; SHA-256 der gespeicherten Datei `cfaf5a475c7ff7f95668b6d42dcfd6bc78f33a30c858c5167289998c1a44bdb3`.
- **Methode:** pfadbedingte Gauß-Mischung. Die Wechselzahl ist Poisson-verteilt, die Besetzungszeit Beta-verteilt; dazu kommen Start- und Wechselflächen und eine Ankerkorrektur ohne Wechsel. Asymptotisch ergibt sich T* aus −P₀′(T*) = 1/(2τ) mit Lambert-W, also T* ∝ ln τ und T*/τ → 0.
- **Kenntnisstand des Projekts bei der Registrierung:**
  - Vorab-Prüfungen von N1 bestanden (`vorpruefungen.json`).
  - Freigabe-Vergleich und Karten noch nicht gerechnet.
  - Bekannt waren nur zwei Werte: die Gutachtenwerte P(5000) = 15.18 % und P(10⁴) = 19.48 % bei τ = 15 µs, und die technische N1-Probe (nur τ = 15 µs, Grobraster 0.1τ, reduziertes k-Gitter): P_min ≈ 15.18 %, Minimum zwischen 0.2τ und 0.3τ.

## Vorhersagen (aus der Datei, maschinenlesbarer Q1-Block)
| τ (µs) | T* (µs) | T*/τ | P_min (%) | Unsicherheit T* (rel.) | Unsicherheit P_min (pp) | 0.5-pp-Fenster (µs) |
|---|---|---|---|---|---|---|
| 5 | 1.967 | 0.3934 | 24.301 | 3.5 % | 0.12 | 1.456–2.622 |
| 10 | 2.940 | 0.2940 | 18.355 | 2.5 % | 0.09 | 2.223–3.845 |
| 15 | 3.618 | 0.2412 | 15.116 | 2.0 % | 0.08 | 2.753–4.712 |
| 30 | 4.938 | 0.1646 | 10.333 | 1.5 % | 0.06 | 3.756–6.464 |
| 100 | 7.596 | 0.0760 | 4.716 | 2.0 % | 0.05 | 5.595–10.462 |

Nebenvorhersagen:
- Optimale Schwellen ≈ −206 / −383 / −811 (τ = 5/15/100 µs).
- Das Fenster ist nach rechts breiter als nach links.
- „τ/3“ gilt nur nahe τ ≈ 7.5 µs.

## Vergleichsregeln (vor dem N1-Ergebnis festgelegt)
Referenz sind die N1-Karten bei ω = 11.99 (`t_stern.csv`, `karten.csv`). Bedingung ist, dass N1 freigegeben ist und die Karten konvergiert sind.

- **T1-A (P_min):**
  - **Quantitativ bestätigt**, wenn |P_pred − P_N1| ≤ der angegebenen Unsicherheit für mindestens 4 von 5 τ.
  - **Grob bestätigt**, wenn das für alle 5 τ innerhalb der doppelten Unsicherheit gilt.
  - Sonst `FAILED`.
- **T1-B (T\*):** dieselbe Regel mit |T*_pred/T*_N1 − 1| gegen die angegebene relative Unsicherheit. Zusätzlich gilt „qualitativ“, wenn die Abweichung bei allen 5 τ unter 10 % liegt.
- **T1-C (Skalierung):** **Bestätigt**, wenn T*/τ bei 11.99 über die fünf τ streng fällt und T* streng steigt. Beschreibend kommen hinzu: die Auftragung I·T*_N1 gegen ln τ (mit I = 0.34010 µs⁻¹ aus der Vorhersage) und der Vergleich mit Gl. (9) der Vorhersage.
- **T1-D (Fenster und Schwellen), beschreibend:**
  - Fenstergrenzen gegen das N1-Grobraster. Dessen Auflösung beträgt 0.02τ, das heißt 2 µs bei τ = 100 µs. Die Abweichung wird deshalb in Einheiten dieser Auflösung angegeben.
  - Asymmetrie (rechts breiter).
  - Schwellen am nächstgelegenen Feinrasterpunkt.
- **T1-E (zweite Frage, Messstärke):** betrifft einen nicht veröffentlichten Projektteil; hier ausgelassen.

## Einordnung
- Ein Erfolg in T1-A und T1-B würde zeigen, dass die Boxcar-Fehlerrate unter Paritätswechseln durch eine pfadbedingte Gauß-Mischung aus wenigen exakten Zutaten beschrieben wird, und dass T* logarithmisch statt proportional zu τ wächst.
- Die Herleitung stammt von einem Sprachmodell. Sie wird erst nach Prüfung der Gleichungen durch das Projekt (`HYPOTHESIS` → `VERIFIED`) als eigene Theorie geführt. Jede Übernahme wird mit Quelle gekennzeichnet.

## Ergebnis (2026-11-24, gegen `EXP-N1_20261123T151334Z`)
Bedingung erfüllt: N1 freigegeben (40/40), Karten konvergiert.

| τ (µs) | P_min Vorhersage / N1 (%) | Abweichung (pp) | Unsicherheit (pp) | T* Vorhersage / N1 (µs) | Abweichung (rel.) | Unsicherheit |
|---|---|---|---|---|---|---|
| 5 | 24.301 / 24.3012 | −0.0002 | 0.12 | 1.967 / 1.9674 | −0.021 % | 3.5 % |
| 10 | 18.355 / 18.3551 | −0.0001 | 0.09 | 2.940 / 2.9405 | −0.019 % | 2.5 % |
| 15 | 15.116 / 15.1166 | −0.0006 | 0.08 | 3.618 / 3.6187 | −0.020 % | 2.0 % |
| 30 | 10.333 / 10.3336 | −0.0006 | 0.06 | 4.938 / 4.9385 | −0.010 % | 1.5 % |
| 100 | 4.716 / 4.7164 | −0.0004 | 0.05 | 7.596 / 7.5989 | −0.038 % | 2.0 % |

- **T1-A:** 5/5 innerhalb der angegebenen Unsicherheit → **quantitativ bestätigt**.
- **T1-B:** 5/5 innerhalb → **quantitativ bestätigt** (auch „qualitativ“: alle < 10 %).
- **T1-C:** T*/τ = 0.393 → 0.076 streng fallend, T* streng steigend → **bestätigt**. Beschreibend: I·T*_N1 = 0.67 / 1.00 / 1.23 / 1.68 / 2.58 gegen ln τ = 1.61 / 2.30 / 2.71 / 3.40 / 4.61; mittlere Steigung 0.64 statt 1, also ist bei diesen τ der führende Logarithmus noch nicht erreicht (die Antwort sagt das selbst: I·T* nur 0.67–2.58).
- **T1-D (beschreibend):** Fenster Vorhersage gegen N1 (µs): 1.456–2.622 / 1.460–2.622; 2.223–3.845 / 2.228–3.843; 2.753–4.712 / 2.765–4.706; 3.756–6.464 / 3.802–6.449; 5.595–10.462 / 5.787–10.410. Bis 30 µs ≤ 0.05 µs (unter 0.01τ), bei 100 µs links 0.19 µs (0.1 Rasterschritte des N1-Grobrasters von 2 µs). Asymmetrie (rechts breiter) bestätigt; bei 15 µs rechts/links 1.087 / 0.854 µs gegen vorhergesagt 1.09 / 0.87 µs. Schwellen am Feinrasterpunkt nächst T*: −205.8 / −383.0 / −811.1 gegen vorhergesagt −206 / −383 / −811 (τ = 5/15/100 µs), gleich bis auf die Rundung. Zum Vergleich: Über das Feinraster (±0.02τ) ändert sich die N1-Schwelle um 21 / 64 / 430 Einheiten.
- **T1-E:** hier ausgelassen (nicht veröffentlichter Projektteil).

### Auffälligkeit (offen, vor jeder Übernahme zu klären)
Die Abweichungen sind 100- bis 1000-mal kleiner als die angegebenen Unsicherheiten. Sie sind auch viel kleiner als die Verschiebungen, die die Antwort selbst für ihre Näherungen nennt: Ankerkorrektur bis 0.014 pp, Gauß gegen exakten Anker 0.063 pp bei T = 500. Die P-Abweichungen haben alle dasselbe Vorzeichen und sind von der Größe der Rundung auf drei Nachkommastellen. Nach eigener Angabe hat das Modell den gekippten Liouvillian nicht propagiert und keine Monte-Carlo-Rekonstruktion gemacht.

Zwei Erklärungen sind möglich:
1. Die pfadbedingte Gauß-Mischung mit exaktem Anker ist in diesem Bereich tatsächlich so genau. Das wäre selbst ein Befund und müsste verstanden werden.
2. Die Tabellenwerte stammen nicht aus der beschriebenen Formel, sondern aus einer Rekonstruktion der exakten Methode. Deren Definition lag im Paket (`code/score_verteilung.py`, entspricht `01_PRL_CODE/_02_AUSFUEHRUNG/score_verteilung.py`, mit `baue_modell` einschließlich Wechselrate).

**Entscheidender Test (ADR-0007, Schritt 6):** Gl. (5) der Antwort wird unabhängig im Projektcode umgesetzt, nur aus den Paketzutaten. Reproduziert diese Umsetzung die Tabelle auf etwa 1e-3 pp, gilt Erklärung 1. Weicht sie um die selbst genannten 0.01–0.06 pp ab, ist die Tabelle keine Vorhersage der beschriebenen Theorie, und T1-A/B werden als „nicht als Theorietest verwertbar“ markiert. Bis dahin bleibt die Theorie `HYPOTHESIS`.

**Folge für künftige Pakete:** Die exakte Methode liegt nicht mehr als Code bei. Sie wird nur in Worten definiert. In ADR-0007 übernommen (Protokollpunkt 2 und Nachtrag, 2026-11-24).

## Nachrechnung (ADR-0007 Schritt 6, 2026-11-24) — Auffälligkeit geklärt
Gl. (5) wurde unabhängig im Projektcode umgesetzt: `01_PRL_CODE/_08_ERGEBNISSE/_07_EXAKTE_FEHLERRATEN/t1_nachrechnung.py`. Eingaben stammen nur aus dem Paket, nicht aus N1. Die Quadratur ist Gauß-Legendre mit 96 Knoten statt Gauß-Jacobi; die Poisson-Summe läuft bis zum Gewicht 1e-13.

**Zwischengrößen gegen die Antwort:**
- B = (2.1053, 5.4623) und v = (−20.425, −2.205): gleich.
- G0 gegen die Anker: max 0.0628 pp bei T = 500. G0(5000) = 5.2159 %, G0(10⁴) = 1.0394 %: gleich.

| τ (µs) | T* eigen / Antwort / N1 (µs) | P_min eigen / Antwort / N1 (%) | P_min ohne Anker (%) | Fenster eigen (µs) |
|---|---|---|---|---|
| 5 | 1.9668 / 1.967 / 1.9674 | 24.3008 / 24.301 / 24.3012 | 24.2970 | 1.456–2.622 |
| 10 | 2.9402 / 2.940 / 2.9405 | 18.3548 / 18.355 / 18.3551 | 18.3436 | 2.223–3.845 |
| 15 | 3.6185 / 3.618 / 3.6187 | 15.1165 / 15.116 / 15.1166 | 15.1033 | 2.753–4.712 |
| 30 | 4.9382 / 4.938 / 4.9385 | 10.3335 / 10.333 / 10.3336 | 10.3203 | 3.756–6.464 |
| 100 | 7.5964 / 7.596 / 7.5989 | 4.7163 / 4.716 / 4.7164 | 4.7077 | 5.595–10.462 |

**Folgerung:**
- Die eigene Umsetzung gibt die Tabelle der Antwort auf alle Stellen wieder, auch die Fenster. Die Tabelle ist also tatsächlich die Vorhersage der beschriebenen Theorie. Damit gilt Erklärung 1 aus der „Auffälligkeit“: Die Theorie ist hier wirklich so genau.
- **Warum so genau:**
  - Die Zutaten (Pegel, Rauschdichten, Start- und Wechselflächen) sind exakte Quantengrößen. Die beiden ersten Kumulanten je Pfad stimmen daher bis auf Überlappungsterme.
  - Der größte Restfehler ist die Nicht-Gaußförmigkeit ohne Wechsel. Sie liegt zwischen 0.004 und 0.013 pp; gemeint ist hier P_min ohne Anker gegen N1. Der exakte Anker korrigiert ihn mit dem Gewicht e^{−T/τ}.
  - Was übrig bleibt (Varianzsprung je Wechsel, Überlappung kurzer Abschnitte, Mischschwelle), ist bei diesen τ unter 1e-3 pp.
- **Einschränkung:** Der Anker ist selbst eine exakte Rechnung derselben Methode wie N1 (ohne Wechsel). Vorhergesagt und getestet wurde also der *Wechselanteil*, nicht die ganze Fehlerrate aus dem Nichts.
- **Herleitung nachgeprüft:**
  - Gl. (3): j Wechsel erzeugen j+1 Abschnitte mit Dirichlet(1, …, 1). Die Anfangsparität besetzt ⌊j/2⌋+1 davon. Die Summe von k Dirichlet-Komponenten ist Beta(k, j+1−k).
  - Gl. (4): Die Wechsel 1, 3, 5, … führen aus z heraus, das sind ⌈j/2⌉; die übrigen ⌊j/2⌋ führen aus −z heraus.
  - Die Varianz ohne Sprungterm ist eine offengelegte Näherung.
- **Stand nach ADR-0007:** Herleitung nachgeprüft ✓, unabhängige Umsetzung ✓. Offen ist ein registrierter Test außerhalb der Stichprobe (neue τ, die nicht im Paket lagen). Bis dahin bleibt die Theorie `HYPOTHESIS`. Befund F-7.18.

## Test außerhalb der Stichprobe (EXP-T2, 2026-11-24)
Der dritte Schritt nach ADR-0007 ist bestanden, und zwar präzise. Bei τ = 2, 3, 50 und 300 µs, die nicht im Paket lagen, trifft die vorab registrierte Vorhersage die exakte Rechnung auf ≤ 0.0014 pp und ≤ 0.18 % in T*. Auch bei 1 µs hält sie (0.003 pp). Die Theorie wird damit für τ = 1–300 µs (11.99, n̄ = 0.3, Boxcar) als `VERIFIED` geführt, gekennzeichnet als „extern vorgeschlagen, im Projekt geprüft“. Einzelheiten: `EXP-T2_Theorie_ausserhalb.md`, Befund F-7.19.
