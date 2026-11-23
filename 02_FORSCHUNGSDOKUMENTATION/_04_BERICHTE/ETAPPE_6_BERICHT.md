# Etappe 6 — Paritätswechsel während der Messung: Bericht und Gate G6

**Stand:** 2026-11-20 · Commit `f04eb78` · Testsuite 66/66 (37 aktiv, 29 wissenschaftlich)

> **Revision 2026-11-20 (externes Gutachten, Etappe 7):** Die Bayes-Aussagen dieses Berichts sind numerisch nicht abgesichert. Der verwendete Filterschritt hing von der Energienull ab (F-7.2), die Decodervergleiche nutzten keine gepaarten Intervalle (F-7.4). „Flach nach T*“ ist durch überlappende Intervalle nicht belegt, und „≤ 0.15 pp“ gilt nur bei 11.99: Bei 12.01/15 µs beträgt der beobachtete Vorteil 1.90 pp. Die Neubewertung erfolgt in EXP-K1. Bis dahin gilt nur der revidierte Kurzclaim in §4.
>
> **Nachtrag 2026-11-23 (EXP-K1/K2, K-5):** Die Neubewertung ist abgeschlossen (F-7.5 bis F-7.9). Sie nutzt einen eichinvarianten Filter, frische Records, gepaarte Statistik und eine Verfahrenswahl nur auf Kalibrierdaten. Ergebnis: (a) Mit Paritätswechseln ist der Bayes-Filter dem besten linearen Decoder **doch** überlegen, um 0.95 pp am vorab benannten Primärpunkt 12.01/15 µs (Untergrenze +0.02 pp) und 1.0–1.6 pp an den übrigen Punkten mit Wechseln. Ohne Wechsel sind es ≤ 0.3 pp. Q-6B („kein messbarer Vorteil“) ist damit widerlegt; ob der Vorteil überall < 2 pp bleibt, ist offen. (b) „Flach nach T*“ gilt nur für den Bayes-Filter. Der Matched Filter mit Γ-Gewichten steigt bei 15 µs ebenfalls an. (c) Die Boxcar-Aussage (15.2 % → 19.5 % zwischen 4 und 8 µs bei 15 µs) ist exakt ohne Monte Carlo bestätigt. Es gilt der korrigierte Kurzclaim in §4; die Aussagen in §3/§4, die dem widersprechen, sind dort markiert.

## 1. Leitfrage dieser Etappe
Wie verändern Quasiteilchen-Paritätswechsel mit Rate Γ_qp während der Messung die Einzelschuss-Auslese der Majorana-Box? Konkret:
- **Q-6A:** Welche Messzeit ist optimal, und wie hängt die minimale Fehlerrate von Γ_qp ab?
- **Q-6B:** Lohnt sich ein Bayes-(Wonham-)Filter, der Wechsel explizit modelliert, gegenüber linearen Decodern?
- **Q-6C:** Verschiebt sich der fehlerminimale Arbeitspunkt ω?

## 2. Was gebaut und validiert wurde
| Baustein | Ort | Validierung | Status |
|---|---|---|---|
| Paritätswechsel als Telegrafenprozess auf ρ = ρ₊ ⊕ ρ₋ (U = 1 bei ε = 0, φ = 0) | ADR-0006, `_02_AUSFUEHRUNG/paritaetswechsel.py` | VAL10: Rabi-Basis-Überlapp mit Negativkontrolle; Γ = 0 bitgenau wie der alte Code | VERIFIED (F-6.1) |
| Trajektorien mit Poisson-Wechseln (eigener Zufallsstrom) | ebd., `trajektorien_mit_wechsel` | VAL10: Mittelwert gegen gekoppelte Mastergleichung im Raum 2⊗d; Telegrafenstatistik | VERIFIED (F-6.1) |
| Wonham-Filter je Anfangsparität (LLR der Anfangsparität) | ebd., `log_likelihood_quotient_mit_wechsel` | VAL10: Kalibrierung; Filter ohne Wechsel nachweislich überkonfident (< −4 σ) | VERIFIED (F-6.1) |
| Telegrafen-Benchmark, dispersiver Grenzfall | VAL11 | Boxcar aus Quantentrajektorien gegen unabhängige klassische Monte-Carlo-Rechnung, mit und ohne Wechsel, |z| ≤ 1.1 | VERIFIED (F-6.2) |

Die Γ_qp-Werte stammen aus der Literatur (Register §G): 14.5 µs (Microsoft-Tetron, X-Schleife), > 1 ms (Kitaev-Kette), bis ≈ 20 s.

## 3. Ergebnisse
| Befund | Aussage | Status |
|---|---|---|
| F-6.3 | **EXP-P1** (ω = 11.99, Γ_qp⁻¹ ∈ {∞, 1 ms, 100 µs, 15 µs, 5 µs}, T bis 8 µs): P_min = 0.8 / 1.3 / 4.4 / 14 / 23.5 %. Q-6B Nullresultat (größter Bayes-Vorteil 0.15 pp). Optimale endliche Messzeit nur für Γ-blinde Decoder | REPRODUCED (Q-6A), FAILED (Q-6B); **Q-6B revidiert** durch F-7.8 (Bayes-Vorteil mit Wechseln ≈ 1–1.6 pp), „MF_Γ flach“ durch F-7.7 |
| F-6.4 | **EXP-P2** (ω ∈ {11.97, 12.01}, Γ_qp⁻¹ ∈ {15, 5} µs): Nachbarpunkte durchweg schlechter als 11.99 (kleinste Differenz +1.8 pp) | FAILED (Q-6C) |

Kerntabelle EXP-P1 (Testfehlerrate bei T*, T* in µs; 4000 Testrecords je Punkt). **Hinweis 2026-11-23:** Die Bayes-Spalte stammt aus dem alten, von der Energienull abhängigen Filterschritt (F-7.2). Die Werte sind deskriptiv (F-7.4); die gepaarten Vergleiche mit neuem Filter stehen in F-7.6 und F-7.8.

| Γ_qp⁻¹ | MF_nom | MF_Γ | Boxcar | Bayes |
|---|---|---|---|---|
| ∞ | .0095 (8) | .0095 (8) | .0080 (8) | .0083 (8) |
| 1 ms | .0125 (8) | .0125 (8) | .0125 (8) | .0128 (8) |
| 100 µs | .0465 (8) | .0450 (8) | .0505 (6) | .0435 (8) |
| 15 µs | .152 (4) | .141 (4) | .155 (4) | .142 (4) |
| 5 µs | .242 (2) | .235 (4) | .245 (2) | .235 (2) |

Fehlerrate bei T = 8 µs, also bei zu langer Messung: 15 µs: MF_nom .192, Boxcar .192 gegen Bayes .156, MF_Γ .164. 5 µs: .344 / .337 gegen .240 / .240.

Abbildung: `abbildungen/paritaetswechsel_messzeit.png` (Skript `_09_ABBILDUNGEN/abbildungen_etappe6.py`).

## 4. Antwort auf die Leitfrage (Stand G6)
Für die L01-Parameter, n̄* = 0.3, η = 0.5 und symmetrische, antriebsunabhängige Paritätswechsel gilt:

1. **Paritätswechsel begrenzen die Auslese.** Ab Lebensdauern von ≈ 100 µs und darunter dominieren sie die Fehlerrate. Bei 15 µs, der gemessenen Größenordnung im Tetron, liegt P_min bei ≈ 14 %. (**Präzisierung 2026-11-23:** Die 14.5 µs der Quelle beschreiben einen internen Prozess der X-Schleife; hier dienen sie als effektives Szenario für symmetrische Paritätswechsel, Gutachten F13.)
2. **Optimale Messzeit:** Ein Decoder, der Γ_qp nicht kennt, muss die Messzeit auf etwa ein Drittel der Paritätslebensdauer abstimmen. Danach steigt seine Fehlerrate wieder, signifikant bei 15 und 5 µs.
   **Korrektur 2026-11-23:** Der Anstieg ist in EXP-K1 gepaart bestätigt (Boxcar und MF_nom +1.6 bis +9.2 pp bis 8 µs, F-7.7). „Etwa ein Drittel“ beschreibt nur das grobe Raster (T* = 4 µs bei 15 µs, 2 µs bei 5 µs); eine allgemeine Regel folgt daraus nicht.
3. ~~**Die Kenntnis von Γ_qp schafft Robustheit, nicht Genauigkeit.** Bayes und ein linearer Matched Filter mit Γ-Gewichten erreichen dasselbe Minimum wie die Γ-blinden Decoder. Nach T* bleiben sie aber flach. Am Minimum ist der Bayes-Filter dem besten linearen Decoder nicht messbar überlegen.~~
   **Korrektur 2026-11-23 (EXP-K1/K2):** Nach seiner kalibrierten Messzeit bleibt nur der Bayes-Filter bis 8 µs flach (Obergrenzen < 1 pp). Der Matched Filter mit Γ-Gewichten steigt bei 15 µs ebenfalls an (+2.3/+1.2 pp), bei 5 µs ist es unentschieden. Mit Paritätswechseln ist der Bayes-Filter dem besten linearen Decoder überlegen: 0.95 pp am Primärpunkt 12.01/15 µs (einseitige Untergrenze mit numerischem Rand +0.02 pp), 1.0–1.6 pp an den übrigen Punkten mit Wechseln. Ohne Wechsel sind es ≤ 0.3 pp. Ob der Vorteil überall < 2 pp liegt, ist nicht gezeigt (Obergrenzen bis 2.95 pp).
4. **Der Arbeitspunkt bleibt bei ω_stat = 11.99.** Das bestätigt F-3.5 und F-3.7 auch unter Paritätswechsel.
   **Präzisierung 2026-11-23:** Das ist ein beobachteter Abstand von ≥ 1.8 pp auf dem 0.02-Raster, ohne gepaartes Intervall (F-7.4). Für den Boxcar-Decoder hat das Gutachten das Minimum unabhängig ohne Monte Carlo bestätigt.

**Korrigierter Kurzclaim (gültig ab 2026-11-23, nach EXP-K1/K2):** „Im nominellen Zweitor-Homodynmodell bei starker Kopplung, η = 0.5 und Zusatzbudget 0.3 hat die stationär gewählte Frequenz 11.99 bei rund 2 und 4 µs für alle drei untersuchten Decoder den kleinsten beobachteten Fehler unter fünf Frequenzen. Unter symmetrischen Paritätswechseln mit 15 µs mittlerer Verweilzeit (effektives Ratenszenario) steigt der Fehler eines Boxcar-Decoders der Anfangsparität bei 11.99 von 15.2 % nach 4 µs auf 19.5 % nach 8 µs (exakte Rechnung ohne Monte Carlo). Mit eichinvariantem Filter, gepaarter Statistik und Verfahrenswahl nur auf Kalibrierdaten ist der Bayes-Filter am vorab benannten Primärpunkt (12.01, 15 µs) dem besten linearen Decoder um 0.95 pp überlegen (einseitige 95-%-Untergrenze einschließlich numerischem Rand +0.02 pp); an den übrigen Punkten mit Wechseln beträgt der Vorteil 1.0–1.6 pp, ohne Wechsel höchstens 0.3 pp. Nach der kalibrierten Messzeit bleibt der Bayes-Filter bis 8 µs flach, Boxcar und nomineller Matched Filter steigen an.“

Zwischenfassung (2026-11-20, nach Gutachten; überholt durch EXP-K1/K2): „Im nominellen Homodynmodell bei starker Kopplung, η = 0.5 und Budget 0.3 hat die stationär gewählte Frequenz 11.99 bei rund 2 und 4 µs für alle drei untersuchten Decoder den kleinsten beobachteten Fehler unter fünf Frequenzen. Unter symmetrischen Paritätswechseln mit 15 µs mittlerer Verweilzeit steigt der Fehler eines Boxcar-Decoders der Anfangsparität von etwa 15 % nach 4 µs auf etwa 19 % nach 8 µs (unabhängig ohne Monte Carlo bestätigt). Der größte beobachtete Vorteil des numerischen Bayes-Filters gegenüber den verglichenen linearen Verfahren betrug bei kalibrierten Messzeiten 0.15 pp bei 11.99 und 1.90 pp bei 12.01.“

Ursprünglicher, zurückgezogener Kurzclaim: „In einem validierten Homodynmodell der Majorana-Box (Benjadi & Egger 2026, starke Kopplung) mit symmetrischen Paritätswechseln senkt ein Wonham-Filter die minimale Fehlerrate nicht messbar unter die eines linearen Matched Filters. Die Kenntnis der Wechselrate macht die Auslese aber unempfindlich gegen zu lange Messzeiten, während Γ-blinde Decoder ein Optimum bei etwa einem Drittel der Paritätslebensdauer haben.“

Unzulässig:
- „Bayes-Filter sind für Paritätsauslese nutzlos.“ (Begründung: Es wurde nur die Anfangsparität dekodiert, unter symmetrischen Raten und an einem Arbeitspunkt.)
- „Die optimale Messzeit ist allgemein τ/3.“ (Begründung: Das T-Raster ist grob, es wurde ein Regime untersucht.)
- „Der Bayes-Filter ist nie mehr als 0.15 pp besser als der beste lineare Decoder.“ (widerlegt durch EXP-K1/K2)
- „Die Kenntnis von Γ_qp macht jeden Decoder robust gegen zu lange Messzeit.“ (gilt nur für den Bayes-Filter, nicht für MF_Γ)

Methodischer Nebenbefund: In VAL11 ist der Wonham-Filter mit Wechsel ebenfalls nicht besser als Boxcar, obwohl er ohne Wechsel klar besser ist. Ursache: Das Einschwingen des Signals und der Informationsverlust über die Anfangsparität wirken gegeneinander. ~~Das Nullresultat von Q-6B ist also kein Artefakt dieses Modells, sondern tritt schon im einfachsten Grenzfall auf.~~ **Korrektur 2026-11-23:** Der VAL11-Befund gilt für den dispersiven Grenzfall mit dem alten Filterschritt. Am Arbeitspunkt des vollen Modells ist der Bayes-Filter mit neuem Filter messbar besser (F-7.8); der Schluss auf Q-6B entfällt.

## 5. Nicht erledigt in Etappe 6
- **Annahmen außerhalb des Plans (§9):** asymmetrische oder antriebsabhängige (messinduzierte) Vergiftung, Mehrfachquasiteilchen, ε ≠ 0 oder φ ≠ 0 (U ≠ 1), schwache Kopplung.
- **Andere Fragestellung:** Dekodierung der Parität am Ende der Messung (relevant für Fehlerkorrektur), sequentieller Test mit variabler Messzeit.
- **Prozessnotiz:** Kriterium K-6c („EXP-P2 entfällt“) widersprach §6 des Plans. EXP-P2 wurde auf Entscheidung der Projektleitung gerechnet; der Widerspruch ist in der Registrierung dokumentiert.
- **Aus Etappe 1 weiterhin offen, nicht blockierend:** V1-10, V1-12, Eq. (27), Vorzeichenfrage Eq. (22), Autorenfrage.

## 6. Vorschlag zu G6 (zur Freigabe)
1. **Etappe 6 abschließen**, F-6.1 bis F-6.4 wie dokumentiert.
2. **Etappe 4 (ML-Decoder) bleibt gestrichen.** Auch unter Paritätswechsel gibt es keine Lücke zwischen linearem Decoder und Bayes-Filter, die ein gelerntes Modell schließen könnte. **Korrektur 2026-11-23:** Mit neuem Filter besteht eine Lücke von ≈ 1–1.6 pp (F-7.8). Die Begründung für die Streichung ist damit hinfällig; über eine Wiederaufnahme wird bei G7 entschieden.
3. **Öffentliches Repo aktualisieren**: Ergebnisse von Etappe 6, Abbildung, README-Abschnitt. Vorher Bereinigung privater Pfade wie bei Etappe 5.
4. **Optional Etappe 7**, nur mit vorab registrierter Frage. Kandidaten:
   - (a) messinduzierte Vergiftung, Γ_qp wächst mit dem Antrieb. Das ergibt einen echten Zielkonflikt zwischen Signal und Wechseln.
   - (b) Dekodierung der Endparität, wo der Wonham-Filter seinen strukturellen Vorteil ausspielen könnte.
5. **Kontakt zu den Autoren:** Der Stand reicht für ein Gespräch (Reproduktion, endliche Messzeit, Paritätswechsel). 
