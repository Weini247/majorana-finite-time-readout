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
