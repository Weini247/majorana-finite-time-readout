# Etappe 7 — Korrektur nach externem Gutachten und Startportfolio: Bericht und Gate G7

**Stand:** 2026-11-23, Nachtrag 2026-11-24 (§9) · Testsuite 88/88 (46 aktiv, 42 wissenschaftlich, VAL0–VAL14) · Abbildungen: `_09_ABBILDUNGEN/abbildungen_etappe7.py`

## 1. Ausgangslage
Ein externes Refereegutachten (nicht veröffentlicht) zum öffentlichen Commit `da73cae` (19 Befunde F01–F19, Urteil „große Überarbeitung“) bestätigte zwei Aussagen: den Arbeitspunkt 11.99 und den Boxcar-Nachteil bei zu langer Messung. Es fand aber vier tragende Schwächen (F-7.1):
- Der Bayes-Filterschritt hing bei endlicher Binbreite von der Energienull ab (F02).
- Decoder-Differenzen hatten keine gepaarten Intervalle (F04).
- Der „beste“ Decoder wurde auf Testdaten gewählt (F09).
- Die Kurzclaims waren zu stark (F05/F06).

Etappe 7 hatte zwei Spuren: die Korrektur (K-1 bis K-6) und ein Startportfolio neuer, vorab registrierter Wege (N1, D1, A1/A2, X1).

## 2. Korrektur-Track
| ID | Inhalt | Ergebnis | Befund |
|---|---|---|---|
| K-1 | Eichinvarianter Messschritt M = A_h K A_h | Nulltest < 1e-10, alte Variante als Negativkontrolle | F-7.2 |
| K-2 | Schwellenwahl in der optimalen Menge (F10) | Test mit dem Gegenbeispiel des Gutachtens | F-7.4 |
| K-3 | Fig. 3(e) exakt über Gl. (27) | 1.5e-5 / 9.5e-6 der Skala (VAL4) | F-7.3 |
| K-4 | EXP-K1 und EXP-K2: Decodervergleich neu, gepaart, Auswahl nur auf Kalibrierdaten | siehe §3 | F-7.5 bis F-7.9 |
| K-5 | Claims zurückgenommen bzw. korrigiert, öffentliches Repo korrigiert (`8c88636`) | korrigierter Kurzclaim, §5 | F-7.13 |
| K-6 | Kippwahrscheinlichkeit (F15), Checkpunkte und Fehlerfunktion (F17), Laufmanifeste (F14), `ENVIRONMENT.md` | zwei neue Tests, Manifeste aller Läufe | F-7.14 |

## 3. Ergebnisse
**Decodervergleich (EXP-K1/K2).** ω ∈ {11.99, 12.01}, τ ∈ {∞, 15 µs, 5 µs}, je 2000 Test-Records pro Parität, Bayes auf Filterbin 0.2 mit numerischem Rand (Abbildung `abbildungen/decodervergleich_gepaart.png`):

| Punkt | L* (auf Kalibrierdaten gewählt) | Δ = P(L*) − P(Bayes) | simultanes 95-%-Intervall inkl. Rand |
|---|---|---|---|
| 11.99 / ∞ | MF nominal | 0.05 pp | −0.23 … 0.33 pp |
| 11.99 / 15 µs | MF mit Γ | 1.25 pp | 0.00 … 2.50 pp |
| 11.99 / 5 µs | MF mit Γ | 1.63 pp | 0.30 … 2.95 pp |
| 12.01 / ∞ | MF nominal | 0.28 pp | −0.18 … 0.73 pp |
| **12.01 / 15 µs (Primärpunkt)** | MF mit Γ | **0.95 pp** | −0.25 … 2.15 pp; einseitig **≥ +0.02 pp** |
| 12.01 / 5 µs | MF mit Γ | 1.03 pp | −0.25 … 2.30 pp |

- Bayes-Vorteil am Primärpunkt nach Regel bestätigt, aber knapp; „> 2 pp“ nicht erfüllt; „< 2 pp überall“ nicht gezeigt.
- Ohne Paritätswechsel gibt es keinen messbaren Vorteil.

**Messzeit (K1-C/K2-C).** Siehe `abbildungen/messzeit_korrigiert.png` mit der x-Achse T/τ:
- Bayes bleibt nach seiner kalibrierten Messzeit bis 8 µs flach (Obergrenzen < 1 pp).
- Boxcar und MF nominal steigen an (+1.6 bis +9.2 pp).
- MF mit Γ steigt bei 15 µs ebenfalls an (+2.3/+1.2 pp), bei 5 µs unentschieden.
- Das passt zur Präfix-Dominanz aus dem Gutachten (F05): Ein exakter Filter der Anfangsparität kann mit mehr Daten nicht schlechter werden, lineare Verfahren schon.

**Exakte Rechnung ohne Monte Carlo (N1, VAL12).** Boxcar bei 11.99 und τ = 15 µs: 15.18 % (4 µs) und 19.48 % (8 µs), identisch mit der unabhängigen Rechnung des Gutachtens. Die exakten Score-Verteilungen (`abbildungen/score_verteilung.png`) zeigen den Mechanismus: Paritätswechsel füllen die Lücke zwischen den beiden Score-Maxima. Mit wachsender Messzeit wächst dieser Anteil, und eine feste Schwelle verliert.

**Reproduktion.** Fig. 3(a)/(e) semiklassisch auf ≤ 1.5e-4 des Kurvenmaßstabs, Fig. 3(e) exakt über Gl. (27) auf 1.5e-5 (`abbildungen/reproduktion_fig3.png`). Fig. 3(a) exakt und Fig. 3(c) bleiben offen (F-1.3).

## 4. Startportfolio
| Weg | Stand | Ergebnis |
|---|---|---|
| N1 (exakte Fehlerraten) | **abgeschlossen 2026-11-24** (Nachtrag §9) | Freigabe 40/40 gegen E3/P1; Karten T*(τ): Regel „T* ≈ τ/3“ **widerlegt**, T* wächst sublinear (F-7.15; Abbildung `abbildungen/optimale_messzeit_karten.png`) |
| N2 | = K-1 | abgeschlossen |
| A1/A2 (messabhängige Wechselrate) | Phase 1 intern abgeschlossen | noch nicht veröffentlicht |
| D1 (Endparität) | **abgeschlossen 2026-11-24** (Nachtrag §9) | Nullresultat: Bayes_End ist nirgends um 2 pp gesichert besser als der beste lineare Decoder (F-7.17; Abbildung `abbildungen/endparitaet_d1.png`) |
| T1/T2 (externe Theorie, ADR-0007) | **abgeschlossen 2026-11-24** (Nachtrag §9) | Pfadbedingte Gauß-Mischung `VERIFIED` für τ = 1–300 µs bei 11.99, n̄ = 0.3, Boxcar (F-7.16, F-7.18 bis F-7.20) |
| X1 (Kitaev-Daten) | intern registriert, Phase 0 (Datenzugang) nicht begonnen | — |

## 5. Gültiger Kurzclaim (Stand G7)
„Im nominellen Zweitor-Homodynmodell bei starker Kopplung, η = 0.5 und Zusatzbudget 0.3 hat die stationär gewählte Frequenz 11.99 bei rund 2 und 4 µs für alle drei untersuchten Decoder den kleinsten beobachteten Fehler unter fünf Frequenzen. Unter symmetrischen Paritätswechseln mit 15 µs mittlerer Verweilzeit (effektives Ratenszenario) steigt der Fehler eines Boxcar-Decoders der Anfangsparität bei 11.99 von 15.2 % nach 4 µs auf 19.5 % nach 8 µs (exakte Rechnung ohne Monte Carlo). Mit eichinvariantem Filter, gepaarter Statistik und Verfahrenswahl nur auf Kalibrierdaten ist der Bayes-Filter am vorab benannten Primärpunkt (12.01, 15 µs) dem besten linearen Decoder um 0.95 pp überlegen (einseitige 95-%-Untergrenze einschließlich numerischem Rand +0.02 pp); an den übrigen Punkten mit Wechseln beträgt der Vorteil 1.0–1.6 pp, ohne Wechsel höchstens 0.3 pp. Nach der kalibrierten Messzeit bleibt der Bayes-Filter bis 8 µs flach, Boxcar und nomineller Matched Filter steigen an.“

## 6. Offene Gutachtenpunkte (nicht in K-1 bis K-6)
| ID | Inhalt | Einordnung |
|---|---|---|
| F03 | Das nachträgliche Gauß-Gate in E3 ist keine allgemeine untere Schranke | Dokumentation; E3-Lauf-2-Ergebnisse unberührt, da Gate erfüllt |
| F05 (Rest) | Anfangs-, End- und Momentanparität getrennt auswerten | Endparität = D1 |
| F07 | P1-Gültigkeitsgate: Lesart z < +4 gegen \|z\| < 4, Gates nicht maschinell erzwungen | Dokumentation; ab K1 werden Gates maschinell geprüft (`gates.json`) |
| F08 | P2 ergebnisabhängig ausgelöst, Präregistrierung öffentlich nicht zeitlich belegbar | in Bericht 6 und README offen benannt |
| F11 | Cutoff 8 umgeht in Produktion den stationären Wächter (p₇ ≈ 1e-7) | kleine Konvergenzprüfung (Cutoff 8/12 auf Scores), offen |
| F16 | VAL9-Fenster enden bei T = 200; VAL7 ohne angekündigte unabhängige `smesolve`-Prüfung | Testpflege, offen |
| F19 | Gemeinsamer Generator (`qt.liouvillian`) in mehreren Prüfpfaden | N1 ist unabhängig von der Trajektoriendiskretisierung, nicht vom Generator; offen |

## 7. Grenzen
- Die K1-Testrecords wurden für K2 erneut verwendet, ohne neue Auswahl. Eine unabhängige Bestätigung ist das nicht.
- Der numerische Rand nimmt einen Fehler mindestens erster Ordnung in der Binbreite an; mit zwei Binbreiten ist das nicht prüfbar.
- Paritätswechsel sind symmetrisch, antriebsunabhängig und effektiv; ein Gerätevergleich fehlt.

## 8. Vorschlag zu G7 (zur Freigabe)
1. **Etappe 7 abschließen.** Korrektur-Track erledigt, öffentliches Repo korrigiert.
2. **Portfolio nach Kosten und Aussagekraft:**
   - **N1-Karten** (deterministisch, Stunden, keine Monte-Carlo-Statistik): Sie entscheiden die zurückgenommene Regel „T* ≈ τ/3“ exakt für den Boxcar-Decoder. Kleinster Aufwand, klarer Abschluss einer offenen Frage.
   - **D1 Endparität** (nutzt die gespeicherten K1-Records, keine neue Simulation): beantwortet die für Fehlerkorrektur relevante Frage, bei der der Wonham-Filter strukturell im Vorteil sein sollte (F05).
   - **Etappe 4 (ML-Decoder)** nicht wieder aufnehmen: Ein gelernter Decoder kann den Bayes-Filter höchstens erreichen; die Lücke linear–Bayes (≈ 1 pp) rechtfertigt den Aufwand nicht.
3. **Kleine Restpunkte** F11 und F16 bei Gelegenheit; F03/F07/F08 sind dokumentiert.
4. **Abbruchkriterium:** Nach höchstens zwei weiteren Wegen folgt ein Abschlussbericht. Weitere Optimierung desselben Modells ohne neue Frage ist ausgeschlossen.

## 9. Nachtrag 2026-11-24: Ergebnisse nach Vorlage des Berichts
Seit der Vorlage am 2026-11-23 sind die beiden in §8.2 zuerst vorgeschlagenen Wege (N1-Karten, D1) und die Prüfung einer extern vorgeschlagenen Theorie abgeschlossen.

| Weg | Ergebnis | Status | Befund |
|---|---|---|---|
| N1-Karten | Exakte Boxcar-Fehlerraten ohne Monte Carlo bei τ = 5–100 µs: T*/τ fällt von 0.39 auf 0.076, die Etappe-6-Regel „T* ≈ τ/3“ ist widerlegt. T* wächst sublinear (lokaler Exponent ≈ 0.45). Freigabe: 40/40 Monte-Carlo-Punkte innerhalb ihrer Intervalle | `VERIFIED` | F-7.15 |
| D1 Endparität | Der Bayes-Filter der Endparität ist 0–2 pp besser als der beste lineare Spätfenster-Decoder, nirgends um 2 pp gesichert: Nullresultat. Der Endfehler sättigt bei Wechseln (τ = 5 µs: 22–26 %). Die Anfangsparität als Endparität auszugeben kostet bei 8 µs 13–24 pp | `VERIFIED` | F-7.17 |
| Theorie T1/T2 | Eine extern vorgeschlagene pfadbedingte Gauß-Mischung mit exaktem Anker (ADR-0007) trifft die exakten N1-Karten blind auf ≤ 0.0006 pp. Im Projekt unabhängig nachgerechnet, dann außerhalb der Stichprobe registriert geprüft (τ = 1, 2, 3, 50, 300 µs): \|ΔP\| ≤ 0.003 pp | `VERIFIED` für τ = 1–300 µs, 11.99, n̄ = 0.3, Boxcar; sonst `OPEN` | F-7.16, F-7.18–F-7.20 |

**Zusätzlich zulässige Kurzaussagen (Stand 2026-11-24):**
- „Die optimale Boxcar-Messzeit unter symmetrischen Paritätswechseln wächst sublinear mit der Lebensdauer; T* ≈ τ/3 gilt nicht (exakt, 11.99, τ = 5–100 µs).“
- „Für die Endparität ist ein Matched Filter mit exponentiell vergessendem Gewicht im Modell bis auf ≤ 2 pp so gut wie der volle Bayes-Filter.“
- „Die Boxcar-Fehlerrate unter Wechseln wird bei 11.99, n̄ = 0.3 von einer pfadbedingten Gauß-Mischung aus exakten Zutaten auf etwa 1e-3 pp beschrieben (τ = 1–300 µs; extern vorgeschlagen, im Projekt geprüft).“

**Stand des Vorschlags aus §8:**
- §8.2: N1-Karten und D1 sind erledigt. Offen ist X1 (nur mit Freigabe zum Datendownload).
- §8.4: Damit sind die zwei weiteren Wege abgeschlossen, nach denen ein Abschluss vorgesehen war.
- **Entscheidung G7:** gefallen am 2026-11-26, siehe §10.

## 10. Abschluss (2026-11-26)
Nach dem Nachtrag §9 kamen zwei Ergebnisse hinzu:

| Weg | Ergebnis | Status | Befund |
|---|---|---|---|
| Anforderungskarte (EXP-S1) | Im idealisierten Modell hängt die minimale Boxcar-Fehlerrate nur vom Produkt aus Signalrate I und Lebensdauer τ ab. Für 1 % braucht man I·τ ≈ 254, für 0.1 % I·τ ≈ 3830. Das Bauteilmodell (I = 0.34 µs⁻¹) bräuchte also τ ≈ 0.75 ms bzw. 11 ms (Größenordnung). Am Bauteil im geprüften Bereich τ = 1–300 µs auf ≤ 1 pp richtig | Skalengesetz exakt im idealisierten Modell; Bauteil-Schätzung extrapoliert | F-7.23 |
| Literatur (Volltext) | Gemessene Paritäts-Lebensdauern 14.5 µs bis 22 s; zwei Experimente passen in der Größenordnung zur Anforderungskarte | Lebensdauern `VERIFIED` je Prüftiefe; Einordnung beschreibend | F-7.24 |

**G7-Entscheidung (2026-11-26):** Etappe 7 ist abgeschlossen. X1 (Kitaev-Daten) ist zurückgestellt; Etappe 4 (ML-Decoder) bleibt entfallen.
