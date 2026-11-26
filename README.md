# Majorana Finite-Time Readout

**Does the drive frequency that maximises the *steady-state* parity contrast of a Majorana box qubit also minimise the *single-shot error* of a finite, inefficient homodyne measurement?**

In a validated open-system model of a Majorana box coupled to a double quantum dot and a microwave resonator (Benjadi & Egger, PRB 2026), the stationary choice of drive frequency (ω = 11.99 λ₀) gave the smallest observed error among five frequencies at about 2 and 4 µs, for all three decoders studied (boxcar, matched filter, numerical Bayesian filter). Under parameter miscalibration the optimum did not move (Gaussian benchmark).

This is a **pre-registered null result** for the working-point question, not a claim that stationary optimisation is sufficient in general.

**Stage 6** adds quasiparticle poisoning (random parity switches during the measurement); **stage 7** re-tests the decoder claims after an external review. Under symmetric switches with a 15 µs mean dwell time, the error of a boxcar decoder rises from 15.2 % at 4 µs to 19.5 % at 8 µs (exact calculation, no Monte Carlo). With switches, the Bayesian filter beats the best linear decoder by about 1 to 1.6 percentage points (pp). At the pre-registered primary point (ω = 12.01, 15 µs) the advantage is 0.95 pp, with a one-sided 95 % lower bound of +0.02 pp after including the numerical margin. Without switches the difference is at most 0.3 pp. After its calibrated measurement time, only the Bayesian filter stays flat up to 8 µs.

**Stage 7, continued (2026-11-24).** Exact maps of the optimal boxcar measurement time refute the stage-6 rule of thumb "T* ≈ τ/3": T* grows sublinearly with the parity lifetime τ (T*/τ falls from 0.39 at 5 µs to 0.076 at 100 µs). For the *final* parity, a matched filter with exponentially forgetting weights comes within 2 pp of the full Bayesian filter (pre-registered null result). An analytic path-conditioned Gaussian mixture describes the exact boxcar error under switching to about 10⁻³ pp for τ = 1–300 µs; it was proposed externally in a blind test and verified in this project, including a pre-registered out-of-sample test.

**Requirement map (2026-11-26).** In an idealised switching model the minimum boxcar error depends only on the product of signal rate and parity lifetime. A 1 % error needs this product to be about 254, 0.1 % about 3830. For the device model that means a parity lifetime of roughly 1 ms for 1 % and 10 ms for 0.1 %. Measured lifetimes in the literature range from 14.5 µs to 22 s.

> **Correction (2026-11-23).** Versions of this README up to commit `da73cae` stated that the Bayesian filter never beats the best linear decoder by more than 0.15 pp, that a plain linear matched filter loses at most about 1 pp, and that a rate-aware matched filter stays flat after the optimal measurement time. An external review showed that these statements rested on a filter step that depended on the choice of energy zero at finite bin width, on overlapping intervals instead of paired differences, and on picking the best decoder on test data. Stage 7 repeated the comparison with a corrected filter, fresh records, paired statistics and selection on calibration data only (EXP-K1, EXP-K2). The withdrawn statements are listed in `02_FORSCHUNGSDOKUMENTATION/_04_BERICHTE/ETAPPE_6_BERICHT.md`, section 4; the corrected findings are F-7.5 to F-7.9 and F-7.13 in `02_FORSCHUNGSDOKUMENTATION/07_BEFUNDE.md`.

### Status
Independent student research project in theoretical and computational physics. The work follows a pre-registered, validated methodology, but it has not been peer-reviewed. Results hold within the model and assumptions stated under [Scope and limits](#scope-and-limits); they are not an experimentally validated account of Majorana parity readout.

> Folder, file and test names are German; documentation in `02_FORSCHUNGSDOKUMENTATION/` is German. This README summarises it in English.

## Key results

### 1. The stationary working point has the lowest observed error for every decoder

![Error rate vs. drive frequency](abbildungen/fehlerrate_ueber_omega.png)

Single-shot error rate from stochastic-master-equation trajectories (2000 test records per parity and point, Wilson 95 % intervals) at T = 2 µs and 4 µs. Matched filter, boxcar filter and the Bayesian filter (log-likelihood ratio from two conditional states, no calibration) all have their lowest observed error at ω_stat = 11.99 λ₀, at least 3.4 pp below the other four frequencies. The Bayesian values in this figure and in the table below were computed with the earlier filter step (see the correction above) and are descriptive. The ranking does not depend on them: boxcar and matched filter have their minimum at the same frequency, and an independent exact calculation of the boxcar score distribution by the external reviewer confirmed it.

### 2. Error rate vs. measurement time

![Error rate vs. measurement time](abbildungen/fehlerrate_ueber_messzeit.png)

The Gaussian SNR benchmark (lines) agrees with the trajectories except at the resonance point, where the qubit is most saturated. There it is about 1.2–1.4 pp optimistic. The working-point choice is unaffected. In this figure, the EXP-E2K matched-filter points come from an earlier integrator version, and the EXP-E3 points are drawn with a horizontal offset (time × 1.04) for visibility.

### 3. Robustness to miscalibration

![Robustness](abbildungen/robustheit.png)

The working point is calibrated on the nominal model and evaluated with flux phase φ ± 0.1/0.2, t₁ × 0.95/1.05 and κ × 0.8/1.2 (Gaussian benchmark). Miscalibration raises the error rate (0.116 → 0.170 worst case at T = 2 µs) but does not move the optimum on the registered 0.02 grid: the worst-case and mean regrets are zero for both resonator budgets and T ∈ {2, 4, 8} µs. The external review notes that on a finer 0.01 grid, single drift cases at the smaller budget have their Gaussian minimum at 11.98 or 12.00.

| ω (λ₀) | T | Gaussian | Matched filter | Boxcar | Bayesian (earlier filter, descriptive) |
|---|---|---|---|---|---|
| 11.95 | 2 / 4 µs | .269 / .192 | .274 / .195 | .278 / .196 | .272 / .191 |
| 11.97 | 2 / 4 µs | .174 / .091 | .183 / .100 | .185 / .100 | .176 / .089 |
| **11.99** | 2 / 4 µs | .116 / .044 | **.130 / .056** | **.127 / .058** | **.127 / .055** |
| 12.01 | 2 / 4 µs | .174 / .092 | .177 / .099 | .184 / .103 | .179 / .098 |
| 12.03 | 2 / 4 µs | .271 / .195 | .273 / .195 | .275 / .197 | .266 / .188 |

### 4. Parity switching during the measurement (stage 6, corrected in stage 7)

![Error rate vs. measurement time under parity switching, corrected filter](abbildungen/messzeit_korrigiert.png)

Parity switches are modelled as a symmetric telegraph process with rate Γ_qp acting on the joint state of both parity sectors; the decoded quantity is the initial parity. The lifetimes are effective switching scenarios from 5 µs to > 1 ms, motivated by reported time scales (14.5 µs for an internal X-loop process in a tetron device, > 1 ms in a Kitaev chain; literature register, section G). Validation: bit-identical reduction to the switch-free code at Γ_qp = 0, the trajectory mean against the coupled master equation, telegraph statistics, filter calibration, and an independent classical Monte-Carlo benchmark in the dispersive limit (VAL10, VAL11). The figure shows the stage-7 data (EXP-K1, Bayesian filter on bin 0.2 from EXP-K2) against the dimensionless time T/τ; the crosses are exact boxcar values without Monte Carlo. The original stage-6 figure with the earlier filter remains in `abbildungen/paritaetswechsel_messzeit.png`.

| Parity lifetime | Minimum error (EXP-P1) | Best T, rate-blind decoders (coarse grid) | Best linear − Bayes, paired (EXP-K2, ω = 11.99) |
|---|---|---|---|
| ∞ | 0.8 % | ≥ 8 µs | 0.05 pp |
| 1 ms | 1.3 % | ≥ 8 µs | not re-tested |
| 100 µs | 4.4 % | 6–8 µs | not re-tested |
| 15 µs | 14 % | 4 µs | 1.25 pp |
| 5 µs | 23.5 % | 2 µs | 1.63 pp |

With the corrected filter, the Bayesian error at its calibrated measurement time is 13.2 % (15 µs) and 21.6 % (5 µs) at ω = 11.99 (EXP-K2). At ω = 12.01 the paired advantage is 0.28 / 0.95 / 1.03 pp for ∞ / 15 / 5 µs. Whether it stays below 2 pp at all six tested points is not shown: the simultaneous upper bounds reach 2.95 pp.

![Paired decoder comparison](abbildungen/decodervergleich_gepaart.png)

At 15 µs and 5 µs, the rate-blind decoders (boxcar, nominal matched filter) have a significant optimum in the measurement time: between their calibrated time and 8 µs their error rises by 1.6 to 9.2 pp (paired, EXP-K1). The matched filter with rate-aware weights also rises at 15 µs (+2.3 pp at 11.99, +1.2 pp at 12.01) and is undecided at 5 µs. Only the Bayesian filter stays flat (upper bounds below 1 pp, EXP-K1 and EXP-K2). On this coarse time grid, the best time of the rate-blind decoders was about a third of the parity lifetime; this is not a general rule (the exact maps in section 6 refute it). Neighbouring drive frequencies (11.97, 12.01) remained worse than 11.99 under switching (EXP-P2, smallest observed gap 1.8 pp, descriptive).

### 5. Corrections after the external review (stage 7)

- **Filter step.** The exact-exponential measurement step depended on the free choice of the energy zero at finite bin width (RMS log-likelihood ratio 0.21 at bin 0.4). It is replaced by a gauge-invariant symmetric step, guarded by an energy-shift null test (< 1e-10) (F-7.2).
- **Statistics.** Decoder differences are evaluated per record and paired, with one-sided 95 % bounds and Bonferroni correction. Decoder and measurement time are chosen on calibration data only; test data are opened once. The threshold choice is fixed (F-7.4, EXP-K1).
- **Numerical margin.** Filter bins 0.4 and 0.2 differed by up to 0.15 pp. EXP-K2 repeats the Bayesian filter on bin 0.2 and carries the remaining discretisation error as an explicit margin in every decision (F-7.5, F-7.8).
- **Exact error rates without Monte Carlo.** Boxcar and fixed-weight matched-filter error rates under switching follow from a tilted Liouvillian and Fourier inversion (`score_verteilung.py`, VAL12, EXP-N1). They reproduce the reviewer's independent values 0.1285 / 0.0523 (no switching, 2 / 4 µs) and 0.1518 / 0.1948 (15 µs, 4 / 8 µs). The exact score distributions below show why a fixed threshold loses with time under switching: switches fill the gap between the two peaks.

  ![Exact boxcar score distributions](abbildungen/score_verteilung.png)
- **Fig. 3(e).** The exact weak-coupling reference columns follow from Eq. (27) of the paper and are reproduced to 1.5e-5 (magnitude) and 9.5e-6 (phase) of the scale (VAL4, F-7.3). The earlier "not reproduced" statement compared against a different (RWA) model.

  ![Reproduction of Fig. 3(a)/(e)](abbildungen/reproduktion_fig3.png)
- **Telegraph step.** The per-step switching probability is now the odd-jump probability (1 − e^{−2Γh})/2.
- **Reduced telegraph model.** `telegraf_fourier.py` (VAL13) computes weighted-score error rates in a reduced telegraph model whose parameters are taken from the quantum calculation. It enters none of the results above except as an independent cross-check of the requirement map (section 9).

### 6. Exact optimal measurement time under switching (EXP-N1)

![Exact optimal boxcar measurement time](abbildungen/optimale_messzeit_karten.png)

With the exact method of section 5 (no Monte Carlo), the boxcar error rate was mapped over the measurement time for five parity lifetimes at ω = 11.99 and, descriptively, at 12.01. Before the maps were used, the method had to reproduce 40 archived Monte-Carlo points of EXP-E3 and EXP-P1 within their intervals; all 40 did. The maps are converged to better than 1e-13.

| τ | 5 µs | 10 µs | 15 µs | 30 µs | 100 µs |
|---|---|---|---|---|---|
| optimal T* | 1.97 µs | 2.94 µs | 3.62 µs | 4.94 µs | 7.60 µs |
| T*/τ | 0.39 | 0.29 | 0.24 | 0.16 | 0.076 |
| minimum error | 24.30 % | 18.36 % | 15.12 % | 10.33 % | 4.72 % |

T*/τ varies by a factor of 5.2 across these lifetimes, far beyond the pre-registered factor 1.5, so the rule "T* ≈ τ/3" from stage 6 is **refuted** (F-7.15). T* grows sublinearly, with a local exponent of about 0.45 (0.51 at 12.01).

### 7. Decoding the final parity (EXP-D1)

![Final-parity error rates](abbildungen/endparitaet_d1.png)

For error correction, the parity at the *end* of the measurement matters more than the initial one. EXP-D1 compares a Bayesian filter of the current parity (validated against an explicit path sum, VAL14) with the best linear late-window decoder, chosen on calibration data only, on the stored EXP-K1 records (paired, 4000 test records per point). The Bayesian filter is 0 to 2 pp better, but nowhere by the pre-registered 2 pp: the largest simultaneous lower bound is 0.64 pp. This is a **null result**: a matched filter with exponentially forgetting weights is nearly optimal for the final parity (F-7.17). With switches the final-parity error saturates (22–26 % at τ = 5 µs), because old data say nothing about the present parity. Reporting the initial-parity decision as the final parity costs 13 to 24 pp at 8 µs.

### 8. An analytic description of the boxcar error under switching (EXP-T1, EXP-T2)

The exact boxcar error under switching is described by a **path-conditioned Gaussian mixture**: the number of switches is Poisson distributed, the time spent in the initial parity is Beta distributed, and each path contributes a Gaussian score built from exact ingredients of the quantum model (stationary signal levels, noise densities, start-up and switch transient areas). A correction from the exact switch-free error ("anchor") is added with weight e^{−T/τ}.

- **Origin.** The approach was proposed by an external language model in a blind test: it received the model and the exact ingredients, but no error rates with switches and no optimal times (protocol in `ADR-0007_Externe_Theorieschritte.md`). A language model is not a citable source; its raw answer is not published.
- **Checks in this project.** The derivation was checked equation by equation, the formula was reimplemented independently (`_07_EXAKTE_FEHLERRATEN/t1_nachrechnung.py`, with unit tests for its limiting cases), and it was tested against the exact maps: blind at τ = 5–100 µs to ≤ 0.0006 pp in the minimum error and ≤ 0.04 % in T* (F-7.16, F-7.18), then in a pre-registered out-of-sample test at τ = 1, 2, 3, 50 and 300 µs to ≤ 0.003 pp (F-7.19).
- **Status.** Verified for τ = 1–300 µs at ω = 11.99, n̄ = 0.3 and the boxcar decoder only; open elsewhere. Most of its accuracy comes from the exact ingredients and the exact anchor: what it predicts is the switching part of the error, not the whole error from scratch.

### 9. Requirement map: signal rate times lifetime (EXP-S1)

![Requirement map](abbildungen/anforderungskarte_s1.png)

How small can the boxcar error get when the parity switches with mean lifetime τ and the signal delivers information at rate I? In an idealised model (symmetric switches, two levels with equal white noise, no start-up transients, optimal threshold) the path-conditioned Gaussian mixture of section 8 is exact, and the minimum error depends only on the product **I·τ** (scaling law, F-7.23). Here I = k²/2 with k = d/(√D₊ + √D₋), the exponent of the switch-free error, P₀(T) ∝ e^{−IT}. For the device model I = 0.340 µs⁻¹ (1/I = 2.94 µs).

| I·τ | 1 | 17.8 | 75 | 316 | 1334 | 5623 | 10⁵ |
|---|---|---|---|---|---|---|---|
| minimum error | 28.3 % | 7.24 % | 2.62 % | 0.837 % | 0.250 % | 0.0713 % | 0.0054 % |

- **Targets.** 1 % needs I·τ ≈ 254, 0.1 % needs I·τ ≈ 3830. For the device model this means τ ≈ 0.75 ms and 11 ms. These are order-of-magnitude estimates, because they extrapolate far beyond the checked lifetimes.
- **Checks.** Before evaluation: against the discretised telegraph model at I·τ = 3–3000 within 1 % (largest deviation 0.11 %), the switch-free limit, and the scaling law itself. Against the exact device maps (τ = 1–300 µs) the scaling law is off by at most 1 pp, and by at most 0.13 pp for τ ≥ 30 µs; the device is always slightly worse because of start-up and switch transients.
- **Read the other way.** At τ = 15 µs a 1 % boxcar error would need a signal rate about 50 times higher than the device model delivers.
- **Literature (full text, F-7.24).** Measured parity lifetimes: 14.5 µs (tetron, intra-wire process), 1.85–2 ms (Kitaev chain, interferometer), 12.4 ms (tetron, external poisoning), 22 s (InAs–Pb). All four experiments read out via quantum capacitance, not resonator transmission. Mapping two of them onto the scaling law with I = 1/(2 t_SNR=1) gives errors of about 0.95 % and 6.1 %, against reported 1 % and 6 %: consistent in order of magnitude, not a test.

## Scope and limits

- **Model:** effective Majorana box–double dot–resonator model in the rotating-wave approximation with Lindblad dissipation. Parameters follow the strong-coupling set of Benjadi & Egger (t₀ = 5, t₁ = 1, λ = 0.1, κ = 0.04, Γ_φ = 0.1, γ = 0.003, 30 mK, in units of λ₀ = h · 0.2 GHz; 1/λ₀ ≈ 0.8 ns).
- **Measurement:** homodyne detection with efficiency η = 0.5; the resonator budget n̄* = 0.3 limits the additional mean occupation above the thermal background.
- **One working-point parameter** (drive frequency) and one parameter regime. Weak coupling, pulse shaping and combined drifts are not studied. Quasiparticle poisoning is studied only with a symmetric, drive-independent rate and for the initial parity; the rates are effective scenarios.
- **Reference curves of the paper:** the semiclassical curves (Fig. 3a/e) are reproduced to within 1.5e-4 of the curve scale (absolute ≤ 5.2e-5), the exact weak-coupling columns of Fig. 3e via Eq. (27) to 1.5e-5. The exact strong-coupling curves (Fig. 3a) and Fig. 3c are **not** reproduced (missing drive intensity and cutoff; finding F-1.3). All finite-time results build on the independently validated core, not on the paper's exact curves.
- **Decoder comparison (stage 7):** the test records of EXP-K1 were reused for the numerical refinement EXP-K2 without any new selection; this is not an independent confirmation. The discretisation margin assumes an error at least first order in the bin width, which two bin widths cannot test.

## How the results were obtained

- **Pre-registration:** each experiment (`02_FORSCHUNGSDOKUMENTATION/_03_EXPERIMENTE/EXP-*.md`) states its question, grid, statistics and decision rule before any computation. From stage 7 on, registrations are committed in a private working repository before each run, and the run manifest records that commit hash. The public repository receives them together with the results, so the order cannot be verified from the public history alone.
- **Findings register** (`02_FORSCHUNGSDOKUMENTATION/07_BEFUNDE.md`) with explicit status labels: VERIFIED / REPRODUCED / HYPOTHESIS / OPEN / FAILED / BLOCKED. Negative results, failed runs and corrections stay documented.
- **Documented failures:** the first run of the main experiment (EXP-E3, run 1) was invalid. A linearised Rouchon–Ralph step was too coarse away from resonance and produced an apparent matched filter *below* the Gaussian bound, which is impossible. The integrator now uses the exact non-Hermitian propagator; VAL9 guards against this case (finding F-3.4). The second failure, the energy-zero dependence of the filter step, was found by the external review (F-7.2, see above).
- **88 automated checks:** 46 unit tests and 42 scientific validations (VAL0–VAL14), covering the steady state against independent solvers, cutoff convergence, a dispersive SNR reference (Smith et al. 2020), the trajectory ensemble against the master equation, the Bayesian filter in the linear limit, exact score distributions with parity switching, the reduced telegraph model, the final-parity filter, and the limiting cases of the analytic error-rate formula.

## Reproducing

Requires Python 3.12. Pinned dependencies are in `01_PRL_CODE/_05_INFRASTRUKTUR/requirements-lock.txt` (NumPy 2.5, SciPy 1.18, QuTiP 5.3, Matplotlib 3.11). On Linux/macOS replace `Scripts/` with `bin/`.

```bash
python -m venv _UMGEBUNG/venv
_UMGEBUNG/venv/Scripts/python -m pip install -r 01_PRL_CODE/_05_INFRASTRUKTUR/requirements-lock.txt
cd 01_PRL_CODE
../_UMGEBUNG/venv/Scripts/python -B -m _05_INFRASTRUKTUR.run_checks --scope all   # all 88 checks (~23 min)
../_UMGEBUNG/venv/Scripts/python -B -m _09_ABBILDUNGEN.abbildungen_readme           # README figures from committed CSVs
../_UMGEBUNG/venv/Scripts/python -B -m _09_ABBILDUNGEN.abbildungen_etappe6          # stage-6 figure
../_UMGEBUNG/venv/Scripts/python -B -m _09_ABBILDUNGEN.abbildungen_etappe7          # stage-7 figures (--score-rechnen recomputes the score densities, ~10 min)
```

Experiment scripts live in `01_PRL_CODE/_08_ERGEBNISSE/`, one subfolder per stage (e.g. `_05_KORREKTUR/exp_k1_decodervergleich.py`). The full trajectory runs take hours to more than a day on a desktop CPU. Their processed outputs are committed in `11_Processed_Outputs/`, each with its run manifest (parameters, seeds, software versions, lockfile hash, and the commit hash of the private working repository, which cannot be resolved in this public history; `git_dirty` also counts untracked files). Per-record paired error indicators exist from EXP-K1 on; for E3, P1 and P2 only aggregates are stored. Details, including the fixed EXP-E2 dependency of later runs, are in `01_PRL_CODE/_05_INFRASTRUKTUR/ENVIRONMENT.md`.

## Repository layout

Folder and file names are German; see [GLOSSAR.md](GLOSSAR.md) for English translations.

| Path | Content |
|---|---|
| `01_PRL_CODE/_01_GRUNDLAGEN_FORMELN/` | Units, RWA operators, derived quantities, semiclassical formulas |
| `01_PRL_CODE/_02_AUSFUEHRUNG/` | Steady-state solver, homodyne SME integrator, Bayesian filter, parity switching and Wonham filter, exact score distributions |
| `01_PRL_CODE/_03_WISSENSCHAFTLICHE_PRUEFUNGEN/` | Scientific validations VAL0–VAL14 |
| `01_PRL_CODE/_04_AUSWERTUNG_DIAGNOSTIK/` | Decoders, error metrics, Wilson intervals |
| `01_PRL_CODE/_05_INFRASTRUKTUR/` | Configuration, provenance, test runner, dependencies |
| `01_PRL_CODE/_06_TESTS/` | Unit tests |
| `01_PRL_CODE/_08_ERGEBNISSE/` | Experiment scripts per stage: `_01_REPRODUKTION`, `_02_ENDLICHE_MESSZEIT`, `_03_BAYES_ROBUSTHEIT`, `_04_PARITAETSWECHSEL`, `_05_KORREKTUR`, `_07_EXAKTE_FEHLERRATEN`, `_08_ENDPARITAET` |
| `01_PRL_CODE/_09_ABBILDUNGEN/` | Figure scripts (from committed CSVs) |
| `01_PRL_CODE/SCHWELLEN.md` | Every numerical tolerance with its justification |
| `02_FORSCHUNGSDOKUMENTATION/` | Research plan, conventions, findings, experiment registrations, stage reports |
| `03_Quellen/Referenzdaten_Zenodo_20623730/` | Reference data of Benjadi & Egger (CC-BY-4.0), with checksums |
| `11_Processed_Outputs/` | Processed results per run; `THEORIE-ZUTATEN_Q1/` holds the exact inputs of the analytic formula (section 8) |
| `abbildungen/` | Figures of this README |

Start reading at `02_FORSCHUNGSDOKUMENTATION/_04_BERICHTE/ETAPPE_3_BERICHT.md` (stage 3 report), `ETAPPE_6_BERICHT.md` (stage 6 report with the corrected short claim in section 4), `ETAPPE_7_BERICHT.md` (stage 7 report: corrections, open review points, next steps) and `02_FORSCHUNGSDOKUMENTATION/07_BEFUNDE.md` (findings).

## References and data

- S. M. Benjadi, R. Egger, *Parity readout in Majorana box qubits from the dispersive to the resonant regime*, Phys. Rev. B (2026), [arXiv:2603.06482](https://arxiv.org/abs/2603.06482).
- Reference data: S. M. Benjadi, R. Egger, Zenodo (2026), [doi:10.5281/zenodo.20623730](https://doi.org/10.5281/zenodo.20623730), licensed CC-BY-4.0, included unmodified in `03_Quellen/`.

This is independent work, not affiliated with or endorsed by the authors of the reference paper.

## License

Code: MIT (see `LICENSE`). Documentation and figures: CC-BY-4.0. Third-party reference data keeps its original license (CC-BY-4.0, Benjadi & Egger).
