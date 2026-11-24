# Glossary (German → English)

Folder, file and identifier names in this repository are German; the documentation entry point (README) is English. This table translates the names you will meet most often.

## Folders

| German | English |
|---|---|
| `01_PRL_CODE` | code (PRL = ParityReadoutLab) |
| `_01_GRUNDLAGEN_FORMELN` | foundations and formulas |
| `_02_AUSFUEHRUNG` | execution (solvers, integrators, filters) |
| `_03_WISSENSCHAFTLICHE_PRUEFUNGEN` | scientific validations |
| `_04_AUSWERTUNG_DIAGNOSTIK` | evaluation and diagnostics |
| `_05_INFRASTRUKTUR` | infrastructure |
| `_06_TESTS` | unit tests |
| `_08_ERGEBNISSE` | results (experiment scripts) |
| `_09_ABBILDUNGEN` / `abbildungen` | figures |
| `_01_REPRODUKTION` | reproduction |
| `_02_ENDLICHE_MESSZEIT` | finite measurement time |
| `_03_BAYES_ROBUSTHEIT` | Bayesian robustness |
| `_04_PARITAETSWECHSEL` | parity switching |
| `_05_KORREKTUR` | corrections (stage 7) |
| `_07_EXAKTE_FEHLERRATEN` | exact error rates and theory test (stage 7) |
| `_08_ENDPARITAET` | final parity (stage 7) |
| `konfiguration`, `referenzdaten`, `runtime` | configuration, reference data, runtime |
| `02_FORSCHUNGSDOKUMENTATION` | research documentation |
| `_01_ENTSCHEIDUNGEN` | decisions (ADRs) |
| `_02_ETAPPEN` | stages (plans) |
| `_03_EXPERIMENTE` | experiment pre-registrations |
| `_04_BERICHTE` | reports |
| `_05_THEORIE` | theory notes |
| `03_Quellen` | sources |
| `11_Processed_Outputs` | processed outputs |
| `ABB-E7_SCORE_VERTEILUNG` | figure data: stage-7 score distribution |
| `THEORIE-ZUTATEN_Q1` | theory ingredients (exact inputs of the analytic error-rate description, EXP-T1) |
| `Vorhersage`, `Nachrechnung` | prediction, re-computation |

## Validation folders (VAL)

| German | English |
|---|---|
| `ANALYTISCHE_KAVITAET` | analytic cavity |
| `JAYNES_CUMMINGS_LINEARE_ANTWORT` | Jaynes–Cummings linear response |
| `DISPERSIVER_GRENZFALL` | dispersive limit |
| `LOESERUNABHAENGIGKEIT_CUTOFF` | solver independence and Fock cutoff |
| `BENJADI_EGGER_FIG3` | Benjadi & Egger Fig. 3 |
| `VOLLER_HAMILTONOPERATOR_DISPERSIV` | full Hamiltonian, dispersive regime |
| `SMITH_SNR_EINSCHWINGEN` | Smith SNR and ring-up |
| `TRAJEKTORIEN_GAUSS_GRENZFALL` | trajectories, Gaussian limit |
| `BAYES_FILTER_LINEARER_GRENZFALL` | Bayesian filter, linear limit |
| `MAJORANA_KANAL_ABSEITS_RESONANZ` | Majorana channel off resonance |
| `PARITAETSWECHSEL` | parity switching |
| `TELEGRAFEN_BENCHMARK` | telegraph-process benchmark |
| `SCORE_VERTEILUNG` | score distribution (exact, without Monte Carlo) |
| `TELEGRAF_FOURIER` | reduced telegraph model, Fourier inversion |

## Files

| German | English |
|---|---|
| `einheiten.py` | units |
| `operatoren_rwa.py` | RWA operators |
| `abgeleitete_groessen.py` | derived quantities |
| `semiklassik.py` | semiclassical formulas |
| `stationaer_loeser.py` | steady-state solver |
| `fall_ausfuehrung.py` | case execution |
| `homodyn_trajektorien.py` | homodyne trajectories (SME) and Bayesian filter |
| `paritaetswechsel.py` | parity switching and Wonham filter |
| `referenzfaelle(_dispersiv).py` | reference cases (dispersive) |
| `decoder.py`, `fehlermasse.py` | decoders, error metrics |
| `provenienz.py` | provenance |
| `test_parameterpruefung.py` | parameter checks |
| `test_referenzdaten_unveraendert.py` | reference data unchanged |
| `test_messkanal.py` | measurement channel |
| `exp_e1_endliche_messzeit.py` | finite measurement time |
| `exp_e2_kontrollpunkt.py` | control point |
| `exp_e3_bayes_arbeitspunkt.py` | Bayesian working point |
| `exp_e4_robustheit.py` | robustness |
| `exp_p2_arbeitspunkt.py` | working point (with switching) |
| `score_verteilung.py` | exact score distribution (tilted Liouvillian, Fourier inversion) |
| `telegraf_fourier.py` | reduced telegraph model for weighted scores |
| `exp_k1_decodervergleich.py` | corrected decoder comparison (EXP-K1) |
| `exp_k2_bayes_fein.py` | Bayesian filter on the finer bin (EXP-K2) |
| `entscheidung.json`, `vergleiche.json`, `gates.json` | decision, comparisons, validity gates |
| `fehleranzeigen_*.npz` | per-record error indicators (paired) |
| `abbildungen_etappe7.py`, `score_dichte.csv` | stage-7 figures, score density |
| `SCHWELLEN.md` | numerical tolerances (thresholds) |
| `07_BEFUNDE.md` | findings |
| `ETAPPE_n_BERICHT.md` | stage n report |

## Common identifiers and terms

| German | English |
|---|---|
| Arbeitspunkt | working point |
| Messzeit | measurement time |
| Messkanal | measurement channel |
| Parität, Startparität, Endparität | parity, initial parity, final parity |
| Paritätswechsel, Wechselrate | parity switch, switching rate |
| Lebensdauer | lifetime (τ) |
| Fehlerrate, Fehleranzeige | error rate, per-record error indicator |
| Schwelle, kalibriere_schwelle | threshold, calibrate threshold |
| Kalibrierung / Test | calibration / test split |
| Schema (symmetrisch) | integration scheme (symmetric) |
| Trajektorie, Record | trajectory, measurement record |
| Lauf, Probelauf, fortsetzen | run, probe run, resume |
| Registrierung, Entscheidungsregel | pre-registration, decision rule |
| Gültigkeitsgate | validity gate |
| Untergrenze, Obergrenze, Rand | lower bound, upper bound, (numerical) margin |
| gepaart, klassenstratifiziert | paired, stratified by class |
| Filterbin, Binbreite | filter bin, bin width |
| Rauschdichte, Wechselfläche | noise density, switch area |
| Gutachten | (external) review |
| Etappe | stage |
| Befund | finding |
| Bericht | report |
| Quellen | sources |
| Ergebnis, Abbildung | result, figure |
