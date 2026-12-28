# Technical Explanation: Tip-and-Cue Maritime Surveillance & End-to-End SAR Simulator

This document details the physics, mathematical formulation, software architecture, statistical validation, and real-data verification of the entire `Tipping_and_Queueing_Mission` codebase.

---

## Table of Contents
1. [System Concept & Event-Driven Flow](#1-system-concept--event-driven-flow)
2. [Constellation & Orbital Mechanics](#2-constellation--orbital-mechanics)
3. [VHF AIS RF Cluster, Link Budget & CRLB](#3-vhf-ais-rf-cluster-link-budget--crlb)
4. [TDOA/FDOA Fusion & WGS-84 Constraint](#4-tdoafdoa-fusion--wgs-84-constraint)
5. [Tightly Coupled Raw-TDOA/FDOA EKF (Why EKF?)](#5-tightly-coupled-raw-tdoafdoa-ekf-why-ekf)
6. [Latency Budget, Attitude Slew & Trigger Gates](#6-latency-budget-attitude-slew--trigger-gates)
7. [End-to-End X-Band SAR Physics Pipeline](#7-end-to-end-x-band-sar-physics-pipeline)
8. [Non-Ideal Motion Physics (Orbit Errors & Moving Ships)](#8-non-ideal-motion-physics-orbit-errors--moving-ships)
9. [Monte Carlo Statistical Validation](#9-monte-carlo-statistical-validation)
10. [Real Capella-15 Data Test & Validation Scope](#10-real-capella-15-data-test--validation-scope)
11. [Limitations & Future Extensions](#11-limitations--future-extensions)

---

## 1. System Concept & Event-Driven Flow

A high-resolution X-band SAR satellite observes a narrow swath (`10–30 km`), making blind wide-area maritime search impractical. This project pairs:
- **3 leading passive RF satellites (`RF-1`, `RF-2`, `RF-3`)** that monitor wide oceanic areas for VHF AIS bursts and geolocate emitters via **TDOA/FDOA**.
- **1 trailing X-band SAR satellite (`SAR-1`)** in the same orbital plane (`Δt = 110 s` behind) that receives a predicted target cue over an **Inter-Satellite Link (ISL)**, slews its antenna, and images the moving vessel.

```text
RF-1/2/3 (~128/113/131 km triangle, h = 525 km)
   │  12 VHF AIS bursts (161.975 MHz, 30.1 dB mean SNR)
   ▼
RF_AIS_Channel.m  ──► raw z = [dt_12, dt_13, df_12, df_13]^T + correlated R_cov
   │
   ▼
TC_EKF_RawTDOA_FDOA.m  ──► [E, N, vE, vN] + lead-ahead prediction (dt_lead = 60 s)
   │  + AIS spoof check (|p_EKF - p_AIS| > 3 * sigma)
   ▼
TC_Tasking_Logic.m  ──► ISL check + latency + slew + 3 Trigger Gates
   │  Spotlight (10 km) vs. Stripmap (30 km)
   ▼
runSARTipAndCue.m  ──► injects cue center & per-pulse moving ship into SAR pipeline
   │
   ▼
Back_Projection.m & RDA (RCMC + Azimuth_Compression)  ──► Focused SAR image + HIT/MISS
```

---

## 2. Constellation & Orbital Mechanics

### 2.1 Tip-and-Cue Formation (`tip_and_cue/TC_Scenario_Setup.m`)
Synchronized in MATLAB's `satelliteScenario` using `two-body-keplerian` propagation at altitude $h = 525\text{ km}$, inclination $i = 97.5^\circ$ (sun-synchronous):
- **Leader cluster offsets (`[ΔRAAN, Δν]`):**
  - `RF-1` (Apex): `[0.00°, +0.48°]`
  - `RF-2` (East-Aft): `[+0.56°, -0.36°]`
  - `RF-3` (West-Aft): `[-0.56°, -0.36°]`
  - Resulting triangle baselines at broadside: **`128 km / 113 km / 131 km`** (both cross-track and along-track separation minimize GDOP for TDOA and FDOA).
- **Trailing imager (`SAR-1`):** Same orbital plane, trailing mean anomaly corresponding to `Δt = 110 s`, offset `3.55°` west of the ship so it executes a right-looking pass centered at `38.9°` incidence (`-0.17°` squint).
- **Maritime target:** A moving `platform` following a spherical great-circle path in the Arabian Sea (`15.0°N, 72.0°E`, `16.0 kn` = `8.23 m/s`, course `62°`). Supports three AIS modes:
  - `'normal'` — claimed AIS equals truth
  - `'spoof'` — claimed AIS displaced by `[9.5, 6.8] km` (`11.65 km` total)
  - `'dark'` — sparse bursts (`3` intercepts)

### 2.2 Standalone SAR Curved Orbit & Zero-Doppler Alignment (`sar/Orbit_Propagator.m`)
Exact WGS-84 transforms (`sar/Coordinate_Transform.m`) connect ECI, ECEF, and local ENU:
$$v_s = \sqrt{\frac{\mu}{R_s}}, \qquad \omega_s = \frac{v_s}{R_s}, \qquad v_g \approx v_s \frac{R_E}{R_s}$$
At broadside incidence $\theta_i$, the off-nadir look angle follows the spherical law of sines:
$$\sin\theta_l = \frac{R_E}{R_s}\sin\theta_i$$

**Earth-rotation compensation:** Earth's atmosphere/surface rotates eastward at $\mathbf{v}_{\text{rot}} = \boldsymbol{\omega}_E \times \mathbf{r}_s(0)$. Aligning the ECI velocity naively with the local north/along-track axis creates a `~274 m/s` cross-track ECEF velocity component and a **`-17.65 kHz` Doppler centroid** (wrapping beyond `PRF = 5600 Hz`!). The orbit initializer solves simultaneously for:
1. $\mathbf{v}_{s,\text{ECI}}(0) \cdot \mathbf{r}_s(0) = 0$ (exact circular orbit of radius $R_s$)
2. $(\mathbf{v}_{s,\text{ECI}}(0) - \mathbf{v}_{\text{rot}}) \cdot (\mathbf{r}_s(0) - \mathbf{r}_0) = 0$ (exact zero Doppler centroid, $f_{dc} = 0.0\text{ Hz}$, at $\eta = 0$)

---

## 3. VHF AIS RF Cluster, Link Budget & CRLB

**File:** `tip_and_cue/RF_AIS_Channel.m`

Each AIS burst (`f_c = 161.975 MHz`, `B = 25 kHz`, `P_t = 12.5 W`, `T = 26.67 ms`, `BT = 667`) received by satellite $k \in \{1,2,3\}$ experiences:
$$\text{FSPL}_k = 20\log_{10}\!\left(\frac{4\pi R_k}{\lambda}\right)$$
$$P_{rx,k} = P_t + G_{tx} + G_{rx} - \text{FSPL}_k - L_{\text{iono}} - L_{\text{intf}}$$
With `L_iono = 1.8 dB`, `L_intf = 6.0 dB`, `T_sys = 480 K`, and `NF = 4.0 dB`, mean SNR is **`30.1 dB`**.

Per-satellite thermal TOA/FOA **Cramér-Rao Lower Bound (CRLB)** standard deviations use the effective RMS bandwidth $\beta_{\text{rms}} = B/\sqrt{12}$ and RMS duration $T_{\text{rms}} = T/\sqrt{12}$:
$$\sigma_{\text{TOA},\text{th},k} = \frac{1}{2\pi \beta_{\text{rms}}\sqrt{2\,BT\,\text{SNR}_k}}, \qquad \sigma_{\text{FOA},\text{th},k} = \frac{1}{2\pi T_{\text{rms}}\sqrt{2\,BT\,\text{SNR}_k}}$$
Combined in quadrature with GPS-disciplined clock jitter ($\sigma_{\text{clk}} = 25\text{ ns}$) and oscillator drift ($\sigma_{\text{osc}} = 0.12\text{ Hz}$):
$$\sigma_{t,k} = \sqrt{\sigma_{\text{TOA},\text{th},k}^2 + \sigma_{\text{clk}}^2}, \qquad \sigma_{f,k} = \sqrt{\sigma_{\text{FOA},\text{th},k}^2 + \sigma_{\text{osc}}^2}$$

Differential measurements relative to `RF-1`:
$$\mathbf{z} = \begin{bmatrix} t_2 - t_1 \\ t_3 - t_1 \\ f_2 - f_1 \\ f_3 - f_1 \end{bmatrix}, \qquad \mathbf{R} = \begin{bmatrix} \sigma_{t1}^2+\sigma_{t2}^2 & \sigma_{t1}^2 & 0 & 0 \\ \sigma_{t1}^2 & \sigma_{t1}^2+\sigma_{t3}^2 & 0 & 0 \\ 0 & 0 & \sigma_{f1}^2+\sigma_{f2}^2 & \sigma_{f1}^2 \\ 0 & 0 & \sigma_{f1}^2 & \sigma_{f1}^2+\sigma_{f3}^2 \end{bmatrix}$$
The off-diagonal terms explicitly capture noise correlation from sharing `RF-1` as reference (`σ_TDOA ≈ 44 ns`, `σ_FDOA ≈ 0.17 Hz`).

---

## 4. TDOA/FDOA Fusion & WGS-84 Constraint

**File:** `tip_and_cue/TDOA_FDOA_Solver.m`

Three satellites yield 2 independent TDOA and 2 independent FDOA pairs. Constraining the ship to the **WGS-84 ellipsoid ($h = 0\text{ m}$)** reduces the unknown state to 2D local tangent coordinates `[dEast, dNorth]`. Using Cholesky whitening $\mathbf{R} = \mathbf{L}\mathbf{L}^T$, `lsqnonlin` (Levenberg-Marquardt) minimizes:
$$\min_{\text{lat},\,\text{lon}} \left\|\mathbf{L}^{-1}\big(\mathbf{z} - \mathbf{h}(\text{lat},\text{lon})\big)\right\|^2$$
At convergence, the central-difference Jacobian $\mathbf{H} \in \mathbb{R}^{4\times 2}$ yields the position covariance and 95% confidence ellipse ($\chi^2_{2,\,0.95} = 5.9915$):
$$\mathbf{P}_{\text{geo}} = (\mathbf{H}^T \mathbf{R}^{-1} \mathbf{H})^{-1}, \qquad a_{95} = \sqrt{\chi^2_{2,\,0.95}\,\lambda_1}, \quad b_{95} = \sqrt{\chi^2_{2,\,0.95}\,\lambda_2}$$

**Why single-burst fixes are biased:** Setting $\mathbf{v}_{\text{ship}} = 0$ biases FDOA for a `16 kn` ship by **`0.38 Hz` RMS (`2.2 × σ_FDOA`)**, motivating the tightly coupled EKF below.

---

## 5. Tightly Coupled Raw-TDOA/FDOA EKF (Why EKF?)

**File:** `tip_and_cue/TC_EKF_RawTDOA_FDOA.m`

### Why a Filter?
- Single-burst fixes are noisy (`134.1 m` mean) and cannot reliably predict where a vessel will be `60 s` later.
- At `16 kn` (`8.23 m/s`), the ship travels **`~494 m`** during $\Delta t_{\text{lead}} = 60\text{ s}$.

### Why *Extended* KF?
Raw TDOA and FDOA are **nonlinear** functions of the state $\mathbf{x} = [E,\, N,\, v_E,\, v_N]^T$:
$$\Delta t_{1k}(\mathbf{x}) = \frac{\|\mathbf{p}_{s,k} - \mathbf{p}_t(\mathbf{x})\| - \|\mathbf{p}_{s,1} - \mathbf{p}_t(\mathbf{x})\|}{c}$$
$$\Delta f_{1k}(\mathbf{x}) = -\frac{f_c}{c}\!\left[(\mathbf{v}_{s,k} - \mathbf{v}_t(\mathbf{x}))\cdot\hat{\mathbf{u}}_k - (\mathbf{v}_{s,1} - \mathbf{v}_t(\mathbf{x}))\cdot\hat{\mathbf{u}}_1\right]$$
The EKF linearizes $\mathbf{h}(\mathbf{x})$ at each burst using the $4\times 4$ central-difference Jacobian $\mathbf{H}_k = \partial\mathbf{h}/\partial\mathbf{x}$, performs a **Joseph-form** covariance update for numerical stability, and **eliminates the `v_ship = 0` FDOA bias** because $\mathbf{v}_t(\mathbf{x})$ is predicted directly inside $\dot{R}_k(\mathbf{x})$.

### Lead-Ahead Propagation & Spoof Detection
After the final captured burst, the state and covariance propagate forward over $\Delta t_{\text{lead}} = t_{\text{SAR\_collect}} - t_{\text{RF\_fix}}$:
$$\mathbf{x}_{\text{pred}} = \mathbf{F}\,\mathbf{x}, \qquad \mathbf{P}_{\text{pred}} = \mathbf{F}\,\mathbf{P}\,\mathbf{F}^T + \mathbf{Q}(\Delta t_{\text{lead}})$$
where $\mathbf{Q}$ models velocity random walk (`process_vel_std = 0.35 m/s/√s`). AIS spoofing is flagged whenever $\|\mathbf{p}_{\text{EKF}} - \mathbf{p}_{\text{AIS}}\| > 3\max(a_{95}, 200\text{ m})$.

---

## 6. Latency Budget, Attitude Slew & Trigger Gates

**File:** `tip_and_cue/TC_Tasking_Logic.m`

| Stage | Model | Nominal Value |
|---|---|---|
| RF integration & solver | Fixed processing budget | `5.5 s` |
| ISL relay (`RF-1 → SAR-1`) | Verified with `satelliteScenario` `accessIntervals()` | `1.2 s` |
| Mode selection & uplink | Tasking logic | `0.5 s` |
| Attitude slew + settle | $\theta_{\text{slew}}/\dot{\theta}_{\max} + t_{\text{settle}}$ (`35.5° / 3°/s + 6 s`) | `17.8 s` |
| **Total handoff** | | **`25.0 s`** |
| **Margin before `t_SAR_collect`** | | **`+35.0 s`** |

**3 Mandatory Trigger Gates:**
1. **Timeline:** $t_{\text{now}} + t_{\text{latency}} + t_{\text{slew}} \le t_{\text{look\_end}}$
2. **Geometry:** $20^\circ \le \theta_{\text{inc}} \le 50^\circ$ (`38.9°`)
3. **Swath:** $a_{95} \le \text{swath}/2$ → selects **`Spotlight` (`10 km`)** if $a_{95} \le 5\text{ km}$, else **`Stripmap` (`30 km`)**

---

## 7. End-to-End X-Band SAR Physics Pipeline

Located in `sar/`:
- **Ship model (`Ship_Generator.m` + `RCS_Model.m`):** `483` discrete scatterers across hull, bow, stern, superstructure, bridge, radar mast (`z = 26 m`), and deck structures. Each carries nominal $\sigma_0$ ($\text{m}^2$), unit surface normal $\hat{\mathbf{n}}_i$, random phase $\phi_i$, and canonical scattering mechanism (`trihedral`, `dihedral`, `flat_plate`, `cylinder`) modulated by observation aspect, $f_c$, and polarization (`HH` / `VV` / `HV`). *(Analytical canonical approximation, not full-wave CEM/PO/SBR.)*
- **Continuous ocean clutter (`Ocean_Clutter_Model.m`):** Compound K-distributed sea surface $c(x,y) = \sigma_{\text{sea}}\sqrt{T_{\text{swell}}(x,y)\,g(x,y)}\,z(x,y)$ (directional swell $\lambda_s = 42\text{ m}$, Gamma texture $\nu = 3.5$, circular complex speckle) passed through the **exact inverse SAR forward operator** with $\sqrt{M}$ coherent gain matching so ocean clutter aligns with ship echoes in both BPA and RDA (`ENL = 0.78`, `SCR = 24.3 dB`).
- **Waveform & antenna (`LFM_Generator.m`, `Antenna_Model.m`):** X-band LFM chirp (`f_c = 9.65 GHz`, `B = 100 MHz`, `T_p = 2.0 µs`, `TBP = 200`, $\Delta R = c/(2B) = 1.50\text{ m}$). Separable cosine-on-pedestal two-way aperture pattern (`L_a = 3.0 m`, `W_a = 0.7 m`, `0.008°` RMS pointing jitter).
- **Echoes & channel (`Echo_Generator.m`, `Channel_Model.m`):** Exact WGS-84 slant range $R_i(\eta_m) = \|\mathbf{r}_s(\eta_m) - \mathbf{r}_i(\eta_m)\|$, Fourier-shift continuous delay synthesis, two-way carrier phase $\exp(-j4\pi\Delta R_i/\lambda)$, `1.2 dB` atmospheric loss, `108 MHz` IF bandpass filter, `0.35 ns` timing jitter, `2.0°` LO phase noise, thermal noise (`NF = 4 dB`), and AGC-scaled **8-bit uniform I/Q ADC** (`SQNR = 35.3 dB`, `0.019%` clipping).
- **Range Compression & Focusing:**
  - **BPA (`Back_Projection.m`):** Coherently sums every pulse over the exact curved trajectory with $4\times$ FFT range oversampling:
    $$I(\mathbf{x}) = \sum_{m=1}^{M} w_{az}(m)\,s_{rc}\!\left(\frac{2\Delta R_m(\mathbf{x})}{c}, m\right)e^{+j\frac{4\pi\Delta R_m(\mathbf{x})}{\lambda}}$$
  - **RDA (`RCMC.m`, `Azimuth_Compression.m`):** Range-Doppler FFT, 8-tap Hamming-windowed `sinc` RCMC straightening the parabolic `4.54 m` migration, and exact hyperbolic azimuth matched filter.
- **Layover:** Elevated structures at height $z$ project toward near range by $\Delta y \approx -z/\tan\theta_i$ (`-33.3 m` for the `26 m` mast at $38^\circ$).

---

## 8. Non-Ideal Motion Physics (Orbit Errors & Moving Ships)

- **Satellite trajectory errors & PGA Autofocus (`sar/Motion_Comp.m`):** At $\lambda = 3.11\text{ cm}$, a `1.55 cm` two-way LOS error produces a full $2\pi$ phase cycle. A `±7 cm` orbital ephemeris perturbation creates **`673.9°` RMS** (`±1600°` peak) phase error, completely smearing the ship. Blind iterative **Phase Gradient Autofocus (PGA)** estimates the inter-pulse phase derivative across bright ship range bins and reduces residual phase error to **`49.2°` RMS**, restoring focus without knowing the true orbit.
- **Moving-ship kinematics (`sar/Ship_Motion_Model.m`, enabled inside `runSARTipAndCue.m`):**
  On every pulse, every ship scatterer translates (`16 kn` surge) and rotates (roll `±0.8°`, pitch `±0.4°`, yaw `±0.2°`). A steady radial velocity $v_r$ shifts Doppler by $-2v_r/\lambda$, displacing the imaged ship in azimuth by:
  $$\Delta x_{az} = -R_0\frac{v_r}{v_g}$$
  In the nominal T&C pass ($v_r = -4.85\text{ m/s}$), theoretical shift is **`+455.0 m`** and measured shift is **`+423.5 m`** (`31.5 m` difference from roll/pitch/azimuth-rate smearing). The dark clutter-free hole stays at the true physical hull while the bright ship image appears `+424 m` away—still well inside the `10 km` Spotlight swath.

---

## 9. Monte Carlo Statistical Validation

**Script:** `run_TC_MonteCarlo.m` (`N = 200` randomized trials, `9.93 s`)

| Metric | Legacy Biased `v=0` EKF | Tightly Coupled Raw EKF |
|---|---|---|
| Mean error @ last RF fix | `72.1 m` | **`48.0 m`** |
| 95% ellipse coverage @ last RF fix | `91.0%` *(under-covers)* | **`96.0%`** *(calibrated)* |
| Mean error @ `t_SAR_collect` (`Δt = 60 s`) | `198.1 m` | **`113.5 m`** |
| P95 error @ `t_SAR_collect` | `430.9 m` | **`210.6 m`** |
| Mean 95% semi-major axis @ SAR | `483.4 m` | **`390.8 m`** |
| 95% coverage @ `t_SAR_collect` | `97.5%` | **`100.0%`** *(conservative)* |
| Mean 2D NEES (ideal = `2.00`) | `1.53` | **`0.75`** *(conservative)* |
| Displaced ship vs. cue (mean / P95) | — | **`453.6 m / 594.3 m`** |
| `P_capture` (`10 km` Spotlight / `±1 km` chip) | — | **`100.0% / 100.0%`** |
| AIS spoof detection rate | — | **`100.0%`** |

The `0.75` NEES and `100%` coverage at `t_SAR_collect` reflect conservative `process_vel_std = 0.35 m/s/√s` tuning meant to absorb potential ship maneuvering over the `60 s` lead window.

---

## 10. Real Capella-15 Data Test & Validation Scope

**Script:** `test_RealSAR_Capella.m`

- **Dataset:** `CAPELLA_C15_SM_CPHD_VV_20250313220946_20250313220950` (North Sea, `53.78236°N, 0.28095°E`, X-band `9.65 GHz`, `200 MHz` BW, `VV`, Stripmap, `26.15°` incidence, `HAE = 39.09 m`).
- **Method:** Downloads only the XML header, `12 MB` PVP ephemeris, `8000` real big-endian `CI4` `FX` phase-history pulses (`204.8 MB`), and Capella's official `GEO` TIFF via HTTP Range requests, then executes the **exact same `sar/Back_Projection.m` function** (bistatic SRP mode) onto the matching `387 × 387` UTM-31N grid.
- **Metrics:** Co-registered 2D NCC **`0.766`** (shift `[-10.5 E, -1.5 N] m`, consistent with `TDTropoSRP = 2.51 m` one-way + DEM/ellipsoid offset), SCR **`18.83 dB`** vs. official `17.71 dB`, open-sea ENL **`0.70`** vs. `0.73`.

**Explicit Validation Scope:**
- **Validated by real Capella-15 test:** `sar/Back_Projection.m` coherent focusing, phase compensation, fractional range-bin interpolation, and WGS-84/UTM projection on real spaceborne X-band phase history.
- **Not validated by Capella-15 test:** `Echo_Generator.m`, `RCS_Model.m`, `Ocean_Clutter_Model.m`, `RCMC.m` / `Azimuth_Compression.m` (RDA), `RF_AIS_Channel.m`, `TC_EKF_RawTDOA_FDOA.m`, and `TC_Tasking_Logic.m`. Those are verified internally via analytical physics checks and Monte Carlo consistency.

---

## 11. Limitations & Future Extensions

- Point-target canonical RCS does not capture full-wave multi-bounce cavity scattering, shadowing, or Bragg sea-surface hydrodynamics.
- Synthetic AIS measurements use CRLB + Gaussian clock/oscillator models rather than full GMSK waveform demodulation & multi-emitter co-channel interference (collision handling).
- Moving-target SAR refocusing (velocity-matched azimuth chirp rate / GMTI / dual-channel ATI) is not yet applied after detection.
- Future Sentinel-1 Stripmap/IW Level-0 RAW ingestion would extend real-data validation to `Range_Compression.m`, `RCMC.m`, and `Azimuth_Compression.m`.
