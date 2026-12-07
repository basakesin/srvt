# Running SRVT v3.0.3 on the laptop (Windows 11, i7-12650H, 32 GB)

Spec Section 12: spawn-safe entry point, sleep off on mains power, best-performance mode, Windows
Update paused during runs, pinned environment.

## Python kurulumu (bir kez)
Iki yoldan biri:
* Komut satiri (cmd veya PowerShell): `winget install -e --id Python.Python.3.13`
* Ya da https://www.python.org/downloads/windows/ adresinden "Python 3.13.x Windows installer (64-bit)".
  Kurulumun ilk ekraninda **"Add python.exe to PATH"** kutusunu isaretleyin ve "Install Now" deyin.
Kurulumdan sonra ACIK OLAN komut pencerelerini kapatip yeni bir pencere acin ve `py -3.13 --version`
yazin; `Python 3.13.x` gorunmeli. (Python 3.14 veya 3.12 degil: kilitli paketler 3.13 icindir.)

## One-time setup
1. Python 3.13 (above).
2. In this folder: `setup_env.bat` (creates .venv from requirements-lock.txt and runs the tests).
3. Settings > System > Power: screen and sleep "Never" on mains; power mode "Best performance".
   Settings > Windows Update > Pause updates for the run period.

## Order of runs
1. `run_benchmark.bat` — 4, 6, 8 and 10 workers, full-length runs, about 25 min.
   Output `results\benchmark_windows.json`. Choose the worker count with the highest runs per hour
   whose peak RAM stays below about 24 GB.
2. `run_v10_check.bat` — Windows vs Linux reproducibility, about 3 min. Output `results\v10_windows.json`.
3. `run_fig4_series.bat` — six 1024^2 developmental series (3 arms x 2 modes) and the blinded rating
   package in `results\v6_fig4\rating\`. Give the raters only the `rating` folder; keep
   `results\v6_fig4\KEY_open_after_rating.json` until both rating forms are in.
4. `run_v6_formal.bat J` — formal V6 with J workers: 1,800 runs per arm and mode (7,200 runs),
   frozen in `results\v6_formal_freeze.json`. A stopped run continues where it stopped; a run made
   with different code or settings is redone. At the end the gate checks completeness, seeds, the
   specification, the code manifest and the frozen analysis files before deciding.

## Send back
`results\benchmark_windows.json`, `results\v10_windows.json`, `results\v6_fig4\*.json`,
`results\v6_formal\*.json` (zip) and `results\v6_formal_gate.json`. The .npz files (about 4–5 GB
for the formal bank) are the raw archive; keep them.
