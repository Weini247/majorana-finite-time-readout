# ADR-0007 — Externe Theorieschritte (Blindvorhersagen durch ein externes Sprachmodell)

**Status:** angenommen 2026-11-23, ergänzt 2026-11-24 (Punkt 2, Lehre aus EXP-T1) · **Anlass:** EXP-T1

## Entscheidung
Kommt das Projekt theoretisch nicht weiter, kann die Projektleitung einem externen Sprachmodell eine eng gefasste Theoriefrage stellen. Die Antwort zählt als Forschungsschritt nur, wenn sie das folgende Protokoll durchläuft.

## Protokoll
1. **Eine Leitfrage**, keine allgemeine Erweiterung. Verlangt werden prüfbare Zahlen mit eigener Unsicherheitsangabe.
2. **Blindes Paket:** Das Paket enthält Modell und exakte Zutaten. Es enthält **nicht** die Ergebnisse, an denen die Vorhersage geprüft wird. Das Paket wird vor der Übergabe mit Skript und Zeitstempel committet und auf Lecks geprüft.
   - **Exakte Methode nur in Worten (ergänzt 2026-11-24):** Die Referenzmethode, an der geprüft wird, wird in Worten und Gleichungen beschrieben, aber **nicht als Code** mitgegeben. Code darf nur beiliegen, wenn sich mit ihm die geprüften Größen nicht ausrechnen lassen (zum Beispiel zur Festlegung von Konventionen).
   - Die Leckprüfung fragt deshalb auch: Lässt sich die Prüfgröße mit dem Paket ohne den verlangten Theorieschritt nachrechnen? Wenn ja, ist das Paket nicht blind.
   - Die Leitfrage verlangt eine Angabe, ob und welche numerischen Rechnungen für die Antwort gemacht wurden.
3. **Datenschutz:**
   - Kein Material aus anderen, nicht veröffentlichten Arbeiten.
   - Keine Namen und keine Kontaktbezüge.
   - Interne, nicht veröffentlichte Ergebnisse nur nach ausdrücklicher Freigabe der Projektleitung je Paket.
   - Hochladen und Absenden übernimmt die Projektleitung selbst.
4. **Registrierung vor dem Test:**
   - Die Antwort wird als Datei mit SHA-256-Hash gesichert.
   - Vergleichsregeln werden als `EXP-Tn` registriert und committet, **bevor** die Referenzrechnung angesehen wird.
   - Was das Projekt zu diesem Zeitpunkt schon wusste, wird offen vermerkt.
5. **Test:** gegen exakte Projektrechnungen nach den registrierten Regeln. Negative Ergebnisse bleiben dokumentiert.
6. **Übernahme als eigene Theorie** (`HYPOTHESIS` → `VERIFIED`) erst nach drei Schritten:
   - Das Projekt hat die Herleitung Gleichung für Gleichung nachgeprüft.
   - Die Formeln sind unabhängig im Projektcode umgesetzt und getestet.
   - Mindestens eine registrierte Vorhersage außerhalb der Stichprobe ist bestanden (neue Parameter, die nicht im Paket lagen).
7. **Kennzeichnung:** Übernommene Ansätze werden in Befunden und Berichten als „extern vorgeschlagen, im Projekt geprüft“ gekennzeichnet. Ein Sprachmodell ist keine zitierfähige Quelle. Literaturangaben aus der Antwort werden vor einer Verwendung selbst geprüft.

## Grenzen
- **Übereinstimmung auf gemeinsamer Grundlage ist keine unabhängige Bestätigung.** Nutzen Vorhersage und Referenz dieselbe Näherung, zeigt sie nur Konsistenz.
- **Zur Endlosschleife:** Jeder externe Schritt braucht eine konkrete offene Frage aus dem Projekt. Nach einem gescheiterten Test folgt höchstens eine überarbeitete Runde zu derselben Frage, danach wird sie als offen dokumentiert.
- Eine Beschreibung nur in Worten verhindert einen Nachbau der exakten Methode nicht grundsätzlich, denn das Modell selbst ist beschrieben. Sie macht ihn aber zu eigener Arbeit, die die Antwort offenlegen muss.

## Nachtrag 2026-11-24 — Lehre aus dem ersten Paket (EXP-T1/T2)
- **Was geschah:** Im Paket für EXP-T1 lag der Code der exakten Methode bei (`theorie_paket/code/score_verteilung.py` mit `baue_modell` einschließlich Wechselrate, dazu `operatoren_rwa.py`). Die Antwort traf die exakten N1-Werte 100- bis 1000-mal enger als ihre eigene Unsicherheitsangabe (F-7.16). Damit war zunächst nicht zu unterscheiden, ob die Theorie wirklich so genau ist oder ob die Tabelle aus einem Nachbau der exakten Methode stammt.
- **Wie es geklärt wurde:** erst durch die eigene Umsetzung von Gl. (5) nur aus den Paketzutaten (F-7.18) und den registrierten Test außerhalb der Stichprobe (F-7.19). Die Theorie ist tatsächlich so genau. Die Mehrdeutigkeit hat aber einen zusätzlichen Prüfschritt gekostet und hätte mit einem Paket ohne Methodencode nicht in dieser Form bestanden.
- **Folge:** Punkt 2 des Protokolls ist ergänzt (siehe oben). Außerdem gilt: Trifft eine Antwort deutlich enger als ihre eigene Unsicherheitsangabe, wird die unabhängige Umsetzung (Punkt 6, zweiter Schritt) vor jeder Deutung durchgeführt.
