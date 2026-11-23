# Python-Umgebung und Reproduzierbarkeit

**Stand:** 2026-11-23 (K-6, Gutachten F14)

| Komponente | Version |
|---|---|
| Python | CPython 3.12.10, Windows 11 x86-64 (laut Gutachten auch unter Linux mit CPython 3.12.14 lauffähig) |
| NumPy / SciPy / QuTiP / Matplotlib | 2.5.4 / 1.18.1 / 5.3.1 / 3.11.2; direkte Pins in `requirements.txt`, transitive in `requirements-lock.txt` (`pip freeze`) |
| Lockfile | SHA-256 `541021bc5c609c653a2caa163ae82805012b3ff38e4270b72a0d07b89e12c37d` (steht in jedem Laufmanifest) |

**venv** unter `_UMGEBUNG\venv` (gitignored), pip-Cache unter `_UMGEBUNG\pip-cache`. Keine globalen Installationen.

```powershell
py -3.12 -m venv _UMGEBUNG\venv
$env:PIP_CACHE_DIR = "_UMGEBUNG\pip-cache"
$Python = "_UMGEBUNG\venv\Scripts\python.exe"
& $Python -m pip install -r _05_INFRASTRUKTUR\requirements-lock.txt
& $Python -m pip check
```

Aus `01_PRL_CODE`:

```powershell
& $Python -B -m _05_INFRASTRUKTUR.run_checks --scope active                    # 41 aktive Tests, wenige Sekunden
& $Python -B -m _05_INFRASTRUKTUR.run_checks --scope all                       # 79 Tests (41 aktiv, 38 VAL0–VAL13), ≈ 15 min
& $Python -B -m _05_INFRASTRUKTUR.referenzdaten.zenodo_benjadi_egger --laden   # Referenzdaten + Prüfsummen
& $Python -B -m _08_ERGEBNISSE._01_REPRODUKTION.reproduktion_fig3              # EXP-R1
```

## Laufmanifeste
Jeder Lauf schreibt `manifest.json` in `10_Raw_Outputs/<Lauf-ID>/`. Eine Kopie liegt neben den verarbeiteten Ergebnissen in `11_Processed_Outputs/<Lauf-ID>/`. Felder:
- `umgebung`: `git_head` (Commit des privaten Arbeitsrepositorys beim Start; im öffentlichen Repository nicht auflösbar), `git_dirty`, Lockfile-Hash, Python, Plattform, Paketversionen.
- Laufparameter: Modell, Raster, Seeds (`seed_basis`), Trajektorienzahl, Binbreite, Quell-Läufe (`quelle_e2`, `k1_lauf`).
- `git_dirty` beruht auf `git status --porcelain` und zählt auch unversionierte Dateien, etwa noch nicht committete Ausgaben anderer Läufe. `true` heißt also nicht zwingend, dass der Code vom Commit abwich; das klärt nur der Vergleich der Code-Dateien mit `git_head`. Die Werte sind unverändert übernommen.
- Gepaarte Fehleranzeigen pro Record gibt es erst ab EXP-K1 (`fehleranzeigen_*.npz`). Für E3, P1 und P2 sind nur Aggregate gespeichert.

## Abhängigkeitskette der Läufe
Die Arbeitspunkte (I0, θ) stammen aus EXP-E2. E2K, E3, E4, PILOT-E3, P1, P2, K1, VAL9, VAL10 und die README-Abbildungen lesen sie aus dem festen Lauf `EXP-E2_20261109T205736Z` (im Code als Konstante). Ein neuer E2-Lauf bekommt eine neue Lauf-ID und wird von diesen Skripten **nicht** automatisch verwendet. Für eine Neuberechnung der ganzen Kette ist die Konstante anzupassen (bekannte Einschränkung, Gutachten §3 „Reproduktionsweg“).

Versionspins garantieren keine bitidentischen Ergebnisse über Plattformen und BLAS-Bibliotheken hinweg; jeder Lauf schreibt seine tatsächliche Umgebung ins Manifest. Parallele Blöcke haben eigene `SeedSequence`-Kinder, eine andere Blockgröße ändert daher die Records.
