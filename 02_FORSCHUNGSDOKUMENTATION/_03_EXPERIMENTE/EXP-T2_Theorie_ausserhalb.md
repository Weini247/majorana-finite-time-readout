# EXP-T2 — Test der pfadbedingten Gauß-Mischung außerhalb der Stichprobe (Etappe 7, ADR-0007 Schritt 6)

**Klasse:** Theorietest · **Status:** ausgewertet 2026-11-24 — **bestanden (präzise)**; Theorie `VERIFIED` für τ = 1–300 µs (F-7.19). Registriert 2026-11-24 vor der exakten Rechnung (Commit `ebead32` im internen Arbeitsrepository).

## Frage
Gilt die Theorie aus EXP-T1 auch bei Paritäts-Lebensdauern, die nicht im Paket lagen und an denen sie nie geprüft wurde? Die Theorie ist Gl. (5) der Blindvorhersage: eine pfadbedingte Gauß-Mischung aus exakten Zutaten mit exaktem wechselfreien Anker. Bestanden ist der letzte von drei Schritten nach ADR-0007, bevor die Theorie als eigene geführt wird (`HYPOTHESIS` → `VERIFIED` für den geprüften Bereich).

## Vorhersage (vor der Rechnung festgelegt)
- **Quelle:** Projektumsetzung `01_PRL_CODE/_08_ERGEBNISSE/_07_EXAKTE_FEHLERRATEN/t1_nachrechnung.py --t2` (F-7.18), Zutaten nur aus dem Paket.
- **Einzige Änderung gegenüber F-7.18:** Die Suche nach T* und nach den Fenstergrenzen beginnt bei T ≥ 100. Darunter wird die Varianz V = D·T + v der Theorie negativ. Bei τ = 15 µs bleibt der Wert unverändert (15.1165 %, 3.6185 µs).
- **Datei:** `11_Processed_Outputs/EXP-T2_Vorhersage_2026-11-24/vorhersage.json`, SHA-256 `c33d09fc2df8b27ac6373daae2e0535aa0b1e3dc36dd6434da83fac110e3d519`. Das Auswerteskript prüft diesen Hash vor dem Start.

| τ (µs) | T* (µs) | T*/τ | P_min (%) | 0.5-pp-Fenster (µs) | P_min ohne Anker (%) | Anker |
|---|---|---|---|---|---|---|
| 1 | 0.6410 | 0.641 | 37.0669 | 0.435–0.940 | 37.0907 | innerhalb |
| 2 | 1.0620 | 0.531 | 32.0069 | 0.751–1.484 | 32.0193 | innerhalb |
| 3 | 1.4095 | 0.470 | 28.6942 | 1.019–1.924 | 28.6988 | innerhalb |
| 50 | 6.0183 | 0.120 | 7.5360 | 4.537–7.992 | 7.5244 | innerhalb |
| 300 | 10.2864 | 0.0343 | 2.0845 | 7.123–15.793 | 2.0811 | **extrapoliert** (T* = 12926 > 10⁴) |

## Kenntnisstand bei der Registrierung
- Bei τ = 1, 2, 3, 50 und 300 µs hat das Projekt **nie** Boxcar-Fehlerraten mit Wechseln exakt gerechnet. Auch die Monte-Carlo-Läufe kannten diese τ nicht (P1: ∞, 1000, 100, 15, 5 µs).
- Bekannt war nur ein Vergleich des reduzierten Telegrafenmodells (VAL13) mit der exakten Rechnung aus einem nicht veröffentlichten Projektteil: bei τ = 1 µs ≤ 0.18 pp, bei kurzem T, optimistisch. Dieses Modell beruht auf denselben Zutaten. Bei 1 µs war daher eine Abweichung in dieser Größe zu erwarten.

## Exakte Referenz
- **Verfahren:** das N1-Kartenverfahren, unverändert (gekippter Liouvillian, Gil-Pelaez), bei ω = 11.99, n̄ = 0.3, Cutoff 8.
  - Grobraster T/τ = 0.02 … 1.00 mit Randregel.
  - Feinraster ±0.02τ, Parabel durch fünf Punkte.
  - Fenster interpoliert aus dem Grobraster.
- **Code:** `exp_n1_karten.karten` erhält dafür nur die Parameter `omegas` und `taus`. Die Standardwerte bleiben die von N1.
- **Freigabe:** Die Freigabe von N1 (40/40 gegen Monte Carlo) und die Vorab-Prüfungen gelten weiter. Methode und Parameter sind dieselben.
- **Konvergenz:** an T* für τ = 1 und 300 µs mit halbem Fourier-Schritt und k-Bereich ×1.5, jeweils < 0.01 pp. Sonst gibt es keine Entscheidung.
- **Skript:** `01_PRL_CODE/_08_ERGEBNISSE/_07_EXAKTE_FEHLERRATEN/exp_t2_ausserhalb.py`.

## Entscheidungsregeln
Entscheidend sind τ ∈ {2, 3, 50, 300} µs. Dabei ist ΔP = P_Vorhersage − P_exakt in pp und ΔT = T*_Vorhersage/T*_exakt − 1.

- **Bestanden:** |ΔP| ≤ 0.05 pp **und** |ΔT| ≤ 2 % an allen vier τ. Die Toleranzen sind die kleinste angegebene P-Unsicherheit der Blindvorhersage und ihre mittlere T*-Unsicherheit.
- **Bestanden (präzise):** zusätzlich |ΔP| ≤ 0.005 pp und |ΔT| ≤ 0.2 % an allen vier τ.
- **Sonst nicht bestanden.** Die Theorie bleibt dann `HYPOTHESIS`, und der Geltungsbereich wird eingegrenzt.
- **Belastungstest τ = 1 µs, beschreibend:**
  - „hält“ bei |ΔP| ≤ 0.05 pp.
  - „grob“ bei ≤ 0.2 pp.
  - sonst „versagt“.
  - Ein Versagen begrenzt den Geltungsbereich, widerlegt aber nicht das Hauptergebnis.
- **τ = 300 µs** prüft zusätzlich die Fortsetzung des Ankers mit konstantem Quotienten über T = 10⁴ hinaus. Scheitert die Theorie nur dort, wird das als Grenze des Ankers vermerkt.
- **Beschreibend:** Fenstergrenzen in Einheiten des Grobrasters (0.02τ) und Rand-Flags der Karten.

## Nach dem Test
- **Bestanden:** Die Theorie wird für τ = 2–300 µs (11.99, n̄ = 0.3) als `VERIFIED` geführt, mit der Kennzeichnung „extern vorgeschlagen, im Projekt geprüft“.
- **Offen bleibt auch dann:** andere ω, andere n̄ und andere Decoder als Boxcar.

## Ergebnis (2026-11-24)
**Lauf:** `EXP-T2_20261124T132115Z`. Der Hash der Vorhersage wurde vor dem Start geprüft. Laufzeit 2 h 40 min mit 6 Prozessen. Ausgaben in `11_Processed_Outputs/EXP-T2_20261124T132115Z/` (`t_stern.csv`, `karten.csv`, `entscheidung.json`).

**Konvergenz:** an T* bei τ = 1 und 300 µs ≤ 1e-13 (halber Fourier-Schritt, k-Bereich ×1.5). Schwelle 0.01 pp erfüllt. Keine Rand-Flags.

| τ (µs) | T* Vorhersage / exakt (µs) | ΔT* | P_min Vorhersage / exakt (%) | ΔP (pp) | Fenster Vorhersage / exakt (µs) | Einstufung |
|---|---|---|---|---|---|---|
| 1 | 0.6410 / 0.6434 | −0.38 % | 37.0669 / 37.0638 | +0.0032 | 0.435–0.940 / 0.438–0.942 | Belastungstest: hält |
| 2 | 1.0620 / 1.0636 | −0.15 % | 32.0069 / 32.0074 | −0.0005 | 0.751–1.484 / 0.753–1.486 | präzise |
| 3 | 1.4095 / 1.4105 | −0.07 % | 28.6942 / 28.6947 | −0.0006 | 1.019–1.924 / 1.020–1.925 | präzise |
| 50 | 6.0183 / 6.0189 | −0.01 % | 7.5360 / 7.5361 | −0.0001 | 4.537–7.992 / 4.653–7.991 | präzise |
| 300 | 10.2864 / 10.3044 | −0.17 % | 2.0845 / 2.0859 | −0.0014 | 7.123–15.793 / 9.560–15.487 | präzise |

**Urteil nach der registrierten Regel: bestanden (präzise).** An allen vier entscheidenden τ gilt |ΔP| ≤ 0.005 pp und |ΔT*| ≤ 0.2 %. Die engste Stelle ist T* bei 300 µs mit 0.175 % gegen die Schwelle von 0.2 %.

**Einordnung:**
- **Anker jenseits von T = 10⁴:** Bei 300 µs liegt das exakte T* bei 12949, also außerhalb der Ankerdaten. Die Fortsetzung mit konstantem Quotienten trägt. Hier liegt auch die größte P-Abweichung der vier Punkte (0.0014 pp). Das passt dazu, dass der Anker dort geschätzt statt gerechnet ist.
- **1 µs:** Die Theorie hält mit 0.003 pp. Das ist rund 50-mal genauer als das reduzierte Telegrafenmodell (≤ 0.18 pp, siehe Kenntnisstand), obwohl beide auf denselben Zutaten beruhen. Der Unterschied ist die pfadbedingte Mischung samt exaktem Anker. Nur die Präzisionsschwelle für T* (0.2 %) wird mit 0.38 % knapp verfehlt; für 1 µs war sie nicht entscheidend.
- **Systematik:** ΔT* ist an allen fünf τ negativ. Die Theorie legt das Optimum also durchweg minimal zu früh. Die Ursache ist nicht geprüft; ein Kandidat ist der vernachlässigte Varianzsprung je Wechsel.
- **Fenster, beschreibend:** Die Obergrenzen stimmen überall auf ≤ 0.31 µs. Die Untergrenzen bei 50 und 300 µs liegen exakt höher (300 µs: 9.56 gegen 7.12 µs). Das ist ein Auflösungseffekt der Referenz: Das exakte Fenster wird linear aus dem Grobraster interpoliert, dessen Schritt bei 300 µs 0.02τ = 6 µs beträgt. Bei konvexer Kurve schiebt die Sehne die Grenze nach innen. Die Vorhersage rechnet ihr Fenster dagegen kontinuierlich.

**Folge nach ADR-0007:** Herleitung nachgeprüft ✓ (F-7.18), unabhängige Umsetzung ✓ (F-7.18), registrierter Test außerhalb der Stichprobe ✓ (F-7.19). Die pfadbedingte Gauß-Mischung wird für τ = 1–300 µs bei ω = 11.99, n̄ = 0.3 und Boxcar-Decoder als `VERIFIED` geführt. Kennzeichnung: **extern vorgeschlagen, im Projekt geprüft**. Für andere ω, andere n̄ und andere Decoder bleibt sie `OPEN`.
