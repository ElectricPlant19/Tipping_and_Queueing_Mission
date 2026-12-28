%% MAIN_SAR_SIMULATOR  Operationally Realistic End-to-End Satellite SAR Simulator
%
%  Pipeline (Items A–F):
%    1. Configuration               (SAR_Config.m)
%    2. Curved LEO Orbit + Errs [E] (Orbit_Propagator.m, Coordinate_Transform.m)
%    3. Ship RCS & Ocean Field [AB] (Ship_Generator.m, RCS_Model.m,
%                                    Scene_Reflectivity.m, Ocean_Clutter_Model.m)
%    4. LFM Chirp & Antenna    [C]  (LFM_Generator.m, Antenna_Model.m)
%    5. Raw Echoes & Rx/ADC    [D]  (Echo_Generator.m, Channel_Model.m)
%    6. SAR Processing:
%         - Range Compression       (Range_Compression.m)
%         - Back Projection (BPA)   (Back_Projection.m)
%         - Range-Doppler (RDA)     (RCMC.m, Azimuth_Compression.m)
%         - Motion Comp (PGA)  [E]  (Motion_Comp.m)           -> Window 5
%         - Moving Ship Demo   [F]  (Ship_Motion_Model.m)     -> Window 6
%    7. Metrics & 6 Windows         (Performance_Analysis.m, SAR_Image.m)

clear; clc; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));
t_total = tic;

fprintf('=== Starting Operationally Realistic Satellite SAR Simulation ===\n');

%% 1. Configuration
cfg = SAR_Config();

%% 2. Orbit Propagation (True Perturbed + Nominal Navigation Trajectory)
t0 = tic;
orb = Orbit_Propagator(cfg);
fprintf('[1/8] Orbit propagated (%s): M = %d pulses, R0 = %.2f km, f_dc = %.1f Hz  (%.2f s)\n', ...
    cfg.sim.orbit_mode, orb.M, orb.R0/1e3, orb.doppler_centroid_Hz, toc(t0));

%% 3. Ship Geometry (w/ Canonical RCS) & Scene Transforms
t0 = tic;
ship  = Ship_Generator(cfg);
scene = Scene_Reflectivity(cfg, orb, ship);
fprintf('[2/8] Ship scene ready: %d scatterers, Pol = %s  (%.2f s)\n', ...
    ship.N, upper(cfg.rcs.polarization), toc(t0));

%% 4. LFM Chirp Waveform
t0 = tic;
wf = LFM_Generator(cfg, orb);
fprintf('[3/8] LFM waveform: B = %.0f MHz, Tp = %.1f us, Nr = %d, TBP = %.0f  (%.2f s)\n', ...
    wf.B/1e6, wf.Tp*1e6, wf.Nr, wf.TBP, toc(t0));

%% 5. Ocean Swell Clutter + Ship Echoes + Channel/ADC Impairments
t0 = tic;
[D_clutter, ocean_info] = Ocean_Clutter_Model(cfg, orb, wf, ship);
t_oc = toc(t0);

t0 = tic;
[D_ship, echo_info] = Echo_Generator(cfg, orb, wf, ship, false);
[D_raw, ch]         = Channel_Model(cfg, orb, wf, D_ship + D_clutter);
fprintf('[4/8] Echoes: ocean K-dist %.2f s + ship %.2f s (SQNR = %.1f dB, %d-bit ADC)\n', ...
    t_oc, toc(t0), ch.sqnr_dB, ch.adc_bits);

%% 6. SAR Signal Processing (Primary Scene: Windows 3–4)
t0 = tic;
[s_rc, ~] = Range_Compression(D_raw, wf);
fprintf('[5/8] Range compression complete  (%.2f s)\n', toc(t0));

t0 = tic;
[I_bpa, bpa_info] = Back_Projection(s_rc, cfg, orb, wf, scene);
fprintf('[6/8] Back Projection (BPA) focused [%d x %d]  (%.2f s)\n', ...
    bpa_info.N_rg, bpa_info.N_az, toc(t0));

if cfg.sim.enable_rd_proc
    t0 = tic;
    [S_rcmc, rcmc_info] = RCMC(s_rc, cfg, orb, wf);
    [I_rda, rda_info]   = Azimuth_Compression(S_rcmc, cfg, orb, wf, rcmc_info);
    fprintf('[6b/8] Range-Doppler (RDA + RCMC) focused  (%.2f s)\n', toc(t0));
else
    S_rcmc = []; I_rda = []; rda_info = struct();
end

%% 7. Item [E]: Satellite Motion Error & PGA Autofocus Demo (Window 5)
moco_res  = [];
moco_info = [];
if cfg.sim.run_moco_demo && cfg.moco.enable_motion_err
    t0 = tic;
    D_ship_err = Echo_Generator(cfg, orb, wf, ship, true);
    [D_raw_err, ~] = Channel_Model(cfg, orb, wf, D_ship_err + D_clutter);
    [s_rc_err, ~]  = Range_Compression(D_raw_err, wf);

    % Uncompensated BPA (uses nominal nav orbit orb.pos_ecef!)
    [I_uncomp, ~] = Back_Projection(s_rc_err, cfg, orb, wf, scene);

    % PGA residual motion compensation (blind to true ephemeris!)
    [s_rc_comp, moco_info] = Motion_Comp(s_rc_err, cfg, orb, wf);
    [I_comp, ~] = Back_Projection(s_rc_comp, cfg, orb, wf, scene);

    moco_res.I_uncomp = I_uncomp;
    moco_res.I_comp   = I_comp;
    moco_res.info     = moco_info;
    fprintf('[7a/8] Motion error + PGA autofocus: %.1f deg -> %.1f deg RMS  (%.2f s)\n', ...
        moco_info.rms_before_deg, moco_info.rms_after_deg, toc(t0));
end

%% 8. Item [F]: Moving & Rotating Ship Demo (Window 6)
mov_res  = [];
mov_info = [];
if cfg.sim.run_ship_motion_demo
    t0 = tic;
    cfg_mov = cfg;
    cfg_mov.ship_motion.enabled = true;
    [D_ship_mov, e_mov] = Echo_Generator(cfg_mov, orb, wf, ship, false);
    [D_raw_mov, ~]      = Channel_Model(cfg_mov, orb, wf, D_ship_mov + D_clutter);
    [s_rc_mov, ~]       = Range_Compression(D_raw_mov, wf);
    [I_moving, ~]       = Back_Projection(s_rc_mov, cfg, orb, wf, scene);

    % Measure azimuth displacement using ship-power centroid offset (robust to roll smear)
    thr_s = 0.08 * max(abs(I_bpa(:)).^2);
    thr_m = 0.08 * max(abs(I_moving(:)).^2);
    w_s = max(abs(I_bpa).^2 - thr_s, 0);
    w_m = max(abs(I_moving).^2 - thr_m, 0);
    az_cen_s = sum(sum(w_s, 1) .* bpa_info.az_vec) / max(sum(w_s(:)), 1e-12);
    az_cen_m = sum(sum(w_m, 1) .* bpa_info.az_vec) / max(sum(w_m(:)), 1e-12);
    az_shift_meas_m = az_cen_m - az_cen_s;

    mov_res.I_moving          = I_moving;
    mov_res.az_shift_theory_m = e_mov.az_shift_theory_m;
    mov_res.az_shift_meas_m   = az_shift_meas_m;
    mov_info = mov_res;
    fprintf('[7b/8] Moving ship demo: theory shift %.1f m | measured %.1f m  (%.2f s)\n', ...
        e_mov.az_shift_theory_m, az_shift_meas_m, toc(t0));
end

%% 9. Performance Analysis & Generate All 6 Visualization Windows
metrics = Performance_Analysis(cfg, orb, ship, scene, I_bpa, bpa_info, ...
    I_rda, rda_info, ch, ocean_info, moco_info, mov_info);

t0 = tic;
SAR_Image(cfg, orb, ship, scene, wf, D_raw, s_rc, S_rcmc, I_bpa, bpa_info, ...
    I_rda, rda_info, metrics, ocean_info, moco_res, mov_res, ch);
fprintf('[8/8] All 6 visualization windows exported  (%.2f s)\n', toc(t0));
if cfg.sim.save_figures
    fprintf('      Saved PNG figures to: %s\n', cfg.sim.output_dir);
end

fprintf('=== Total Runtime: %.2f s ===\n', toc(t_total));
