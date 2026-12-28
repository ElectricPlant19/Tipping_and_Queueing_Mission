# Tip-and-Cue Maritime Surveillance Mission & End-to-End SAR Simulator

An end-to-end MATLAB simulation of a **4-satellite Tip-and-Cue (T&C) maritime surveillance constellation** coupled to a physics-based **X-band Synthetic Aperture Radar (SAR) simulator**, **live 3D Mission Control viewer**, **200-trial Monte Carlo validator**, and **real Capella-15 X-band phase-history verification**.

![Tip-and-Cue Live Mission Control](results_tc/tip_and_cue_live.gif)

---

## Highlights

- **4-Satellite LEO Constellation (`satelliteScenario`):** 3 leading passive RF satellites (`RF-1/2/3`, `128 / 113 / 131 km` triangular baselines at `525 km`) + 1 trailing X-band SAR satellite (`SAR-1`, `110 s` trail).
- **Tightly Coupled Raw-TDOA/FDOA EKF:** Ingests raw $[\Delta t_{12}, \Delta t_{13}, \Delta f_{12}, \Delta f_{13}]^T$ with correlated CRLB/clock/oscillator covariance and estimates ship velocity inside the FDOA measurement model—eliminating the `v_ship = 0` bias (`0.38 Hz` RMS = `2.2× σ_FDOA`), detecting **`11.6 km` AIS spoofing**, and achieving calibrated 95% confidence ellipses.
- **Full Event-Driven Tasking & Trigger Gates:** Models RF fix latency, verified `ISL` access, `Spotlight` (`10 km`) vs. `Stripmap` (`30 km`) mode selection, roll/pitch attitude slewing (`35.5°`), and three hard go/no-go gates.
- **Physics-Based End-to-End X-Band SAR Simulator:** Curved LEO orbit with exact zero-Doppler Earth-rotation alignment, 483-scatterer 3D ship with aspect/polarization-dependent canonical RCS, continuous K-distributed ocean swell clutter, tapered two-way antenna pattern, receiver/IF/timing/8-bit ADC impairments, per-pulse 6-DOF **moving-ship kinematics** (reproducing real $\Delta x_{\text{az}} \approx -R_0 v_r / v_g$ displacement!), **BPA** + **RDA/RCMC** processors, and blind **PGA Autofocus**.
- **Interactive 3D Live Viewer:** Plays all 6 mission phases live with flashing RF intercept rays, AIS spoof alert, ISL cue pulse, slewing 3D SAR beam cone, progressive pulse-by-pulse BPA focusing, and MATLAB's built-in `satelliteScenarioViewer`.
- **Real Satellite Data Validation:** Calls the **exact same `sar/Back_Projection.m`** on real unprocessed **Capella-15** X-band `CPHD 1.1.0` phase history over the North Sea (ship + V-shaped Kelvin wake), matching Capella's official processed `GEO` image (`NCC = 0.766` co-registered).

> **Full Physics, Math & Architecture Walkthrough:** See [docs/TECHNICAL_EXPLANATION.md](docs/TECHNICAL_EXPLANATION.md).

---

## Repository Structure

```text
Tipping_and_Queueing_Mission/
├── README.md                          # Project overview, results & quick start
├── docs/
│   └── TECHNICAL_EXPLANATION.md       # Complete physics, equations, architecture & scope
├── .gitignore                         # Excludes >100 MB raw satellite downloads
├── main_SAR_Simulator.m               # Run standalone realistic X-band SAR simulator
├── main_TipAndCue.m                   # Run 4-sat Tip-and-Cue simulation + 4 static reports
├── main_TipAndCue_Live.m              # Run live 3D Mission Control + satelliteScenarioViewer
├── run_TC_MonteCarlo.m                # Run 200-trial statistical Monte Carlo validation
├── test_RealSAR_Capella.m             # Run real Capella-15 CPHD -> shared Back_Projection.m test
├── sar/                               # Core end-to-end SAR simulation & processing modules
│   ├── SAR_Config.m
│   ├── Coordinate_Transform.m
│   ├── Orbit_Propagator.m
│   ├── Ship_Generator.m
│   ├── Ship_Motion_Model.m
│   ├── RCS_Model.m
│   ├── Scene_Reflectivity.m
│   ├── Ocean_Clutter_Model.m
│   ├── LFM_Generator.m
│   ├── Antenna_Model.m
│   ├── Echo_Generator.m
│   ├── Channel_Model.m
│   ├── Range_Compression.m
│   ├── RCMC.m
│   ├── Azimuth_Compression.m
│   ├── Back_Projection.m              # Shared by simulator AND real Capella-15 test
│   ├── Motion_Comp.m                  # Blind iterative Phase Gradient Autofocus (PGA)
│   ├── Performance_Analysis.m
│   └── SAR_Image.m
├── tip_and_cue/                       # RF sensor web, geolocation, EKF, tasking & live UI
│   ├── TC_Config.m
│   ├── TC_Scenario_Setup.m
│   ├── RF_AIS_Channel.m
│   ├── TDOA_FDOA_Solver.m
│   ├── TC_EKF_Tracker.m               # Legacy decoupled v_ship=0 baseline (for comparison)
│   ├── TC_EKF_RawTDOA_FDOA.m          # Tightly coupled raw-TDOA/FDOA EKF
│   ├── TC_Tasking_Logic.m
│   ├── runSARTipAndCue.m
│   ├── TC_Visualize.m
│   └── TC_Live_Viewer.m
├── results/                           # Standalone SAR plots (Windows 1–6)
├── results_tc/                        # T&C plots, Monte Carlo, MP4/GIF, live keyframes
└── real_data/                         # Capella-15 metadata, previews & fetch script
    └── fetch_capella_sample.ps1       # Re-downloads >100 MB raw binaries via AWS S3
```

---

## Quick Start (MATLAB)

Requires **MATLAB** (tested on **R2026b**) with:
- Satellite Communications Toolbox (`satelliteScenario`, `satelliteScenarioViewer`)
- Signal Processing Toolbox (`hamming`, `sinc`, `xcorr`)
- Optimization Toolbox (`lsqnonlin`)

Each entry script automatically adds all subfolders to the MATLAB path:

```matlab
% 1. Standalone realistic X-band SAR simulator (Windows 1–6, incl. PGA & moving ship)
main_SAR_Simulator

% 2. Full 4-satellite Tip-and-Cue mission with moving-ship SAR & 4 report windows
main_TipAndCue

% 3. Interactive 3D Live Mission Control viewer + built-in satelliteScenarioViewer
main_TipAndCue_Live

% 4. 200-trial Monte Carlo statistical validation (biased v=0 vs. raw-TDOA/FDOA EKF)
run_TC_MonteCarlo

% 5. Real Capella-15 X-band CPHD test (run real_data/fetch_capella_sample.ps1 first)
test_RealSAR_Capella
```

To re-fetch the large Capella-15 binaries (ignored by Git due to GitHub's 100 MB limit, no login required):
```powershell
powershell -ExecutionPolicy Bypass -File real_data\fetch_capella_sample.ps1
```

---

## Key Verified Results

### 200-Trial Monte Carlo Validation (`run_TC_MonteCarlo.m`)

| Metric | Legacy Biased `v=0` EKF | Tightly Coupled Raw EKF |
|---|---|---|
| Mean error @ last RF fix | `72.1 m` | **`48.0 m`** |
| 95% ellipse coverage @ last RF fix | `91.0%` | **`96.0%`** |
| Mean error @ `t_SAR_collect` (`Δt = 60 s`) | `198.1 m` | **`113.5 m`** |
| P95 error @ `t_SAR_collect` | `430.9 m` | **`210.6 m`** |
| Mean 95% ellipse semi-major axis | `483.4 m` | **`390.8 m`** |
| 95% coverage @ `t_SAR_collect` | `97.5%` | **`100.0%`** *(conservative)* |
| Mean 2D NEES (ideal = `2.00`) | `1.53` | **`0.75`** *(conservative)* |
| Moving-ship az shift (`16 kn`, `v_r = -4.85 m/s`) | — | **`+454.7 m`** |
| Displaced ship vs. cue (mean / P95) | — | **`453.6 m / 594.3 m`** |
| `P_capture` (`10 km` Spotlight / `±1 km` chip) | — | **`100.0% / 100.0%`** |
| AIS spoof detection rate (`11.6 km` offset) | — | **`100.0%`** |

### Real Capella-15 X-Band Validation (`test_RealSAR_Capella.m`)

| Metric | Shared `Back_Projection.m` | Official Capella GEO |
|---|---|---|
| Co-registered 2D NCC (5×5 smooth dB) | **`0.766`** | — |
| Shift `[East, North]` | `[-10.5 m, -1.5 m]` | — |
| Peak Ship SCR | **`18.83 dB`** | `17.71 dB` |
| Open-Sea Clutter ENL | **`0.70`** | `0.73` |

*(Validation scope: the Capella-15 test validates `sar/Back_Projection.m` focusing math, phase compensation, and WGS-84 projection on real X-band `FX` phase history—not the synthetic echo generator, RDA, or RF Tip-and-Cue chain.)*

---

## Visual Gallery

| Cued Moving-Ship SAR (`+455 m` shift) | Monte Carlo Validation (`N = 200`) |
|---|---|
| ![Cued Moving Ship](results_tc/tc_window4_cued_sar_image.png) | ![Monte Carlo](results_tc/tc_monte_carlo_validation.png) |

| Real Capella-15 CPHD vs. Official GEO | Satellite Motion Errors & PGA Autofocus |
|---|---|
| ![Capella-15 Real Validation](real_data/real_vs_official_capella.png) | ![PGA Autofocus](results/window5_motion_comp_pga.png) |
