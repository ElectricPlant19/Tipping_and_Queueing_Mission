%% MAIN_TIPANDCUE  Event-Driven 4-Satellite Tip-and-Cue (T&C) Simulation
%  Upgraded with:
%    - Tightly coupled RAW TDOA/FDOA EKF (models v_ship inside h(x), removing
%      the v_ship = 0 FDOA bias from decoupled single-burst fixes)
%    - Per-pulse moving-ship kinematics inside runSARTipAndCue (reproducing
%      real azimuth displacement dx = -R0 * v_r / v_g and rotational smear)
%    - Side-by-side comparison vs. legacy decoupled v_ship = 0 baseline

clear; clc; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));
t_total = tic;

fprintf('=== Starting 4-Satellite Tip-and-Cue (T&C) Maritime Simulation ===\n');

%% 1. Configuration & Scenario Setup
tc = TC_Config();
rng(tc.sim.rng_seed);

t0 = tic;
scen = TC_Scenario_Setup(tc);
fprintf('[1/6] Scenario built: 3 RF sats (baselines %.0f/%.0f/%.0f km) + SAR-1 trail %.0f s  (%.2f s)\n', ...
    scen.baselines_km(1), scen.baselines_km(2), scen.baselines_km(3), ...
    tc.constell.sar_trail_s, toc(t0));
fprintf('      Ship: %.1f kn, course %.0f deg, AIS mode = %s\n', ...
    tc.ship.speed_knots, tc.ship.course_deg, upper(tc.ship.mode));

%% 2. Event-Driven Raw RF Capture Loop
t0 = tic;
vis_idx = find(scen.rf_all_vis);
[~, i_rf_ctr] = min(abs(scen.t_vec(vis_idx) - tc.constell.rf_pass_time_s));
span_bursts = tc.solver.max_bursts;
if strcmpi(tc.ship.mode, 'dark'), span_bursts = tc.ais.dark_burst_count; end
step_s  = round(tc.ais.burst_interval_s / tc.sim.sample_time_s);
half_sp = floor((span_bursts - 1) / 2) * step_s;
i_start = max(vis_idx(1),   vis_idx(i_rf_ctr) - half_sp);
i_end   = min(vis_idx(end), i_start + (span_bursts - 1) * step_s);
burst_indices = i_start:step_s:i_end;
burst_indices = burst_indices(scen.rf_all_vis(burst_indices));

init_guess = [scen.ship_lat(burst_indices(1)) + 0.015, ...
              scen.ship_lon(burst_indices(1)) - 0.015];
meases = []; fixes = [];
for b = 1:numel(burst_indices)
    meas_b = RF_AIS_Channel(tc, scen, burst_indices(b));
    % Keep single-burst v_ship=0 fixes ONLY for warm-start & bias comparison
    fix_b  = TDOA_FDOA_Solver(tc, scen, meas_b, init_guess);
    init_guess = [fix_b.lat_deg, fix_b.lon_deg];
    if isempty(meases), meases = meas_b; fixes = fix_b;
    else, meases(b) = meas_b; fixes(b) = fix_b; end %#ok<SAGROW>
end
fprintf('[2/6] Captured %d raw AIS bursts | mean SNR = %.1f dB | legacy v=0 fix err = %.1f m  (%.2f s)\n', ...
    numel(fixes), mean(vertcat(meases.snr_dB), 'all'), mean([fixes.pos_err_m]), toc(t0));

%% 3. Tightly Coupled RAW-TDOA/FDOA EKF (Models v_ship in Measurement Model!)
valid_sar_idx = find(scen.sar_valid_win);
[~, rel_opt]  = min(abs(scen.sar_squint_deg(valid_sar_idx)));
i_sar_opt     = valid_sar_idx(rel_opt);
t_sar_collect = scen.t_vec(i_sar_opt);
t_now_s       = fixes(end).t_s;

[pred, track]       = TC_EKF_RawTDOA_FDOA(tc, scen, meases, fixes(1), t_sar_collect);
[pred_old, ~]       = TC_EKF_Tracker(tc, scen, fixes, t_sar_collect);
track.fix_enu       = zeros(numel(fixes), 2);
for b = 1:numel(fixes)
    d_en = Coordinate_Transform('ecef2enu', fixes(b).pos_ecef, ...
        track.lat0_ref, track.lon0_ref, 0, scen.cfg_wgs);
    track.fix_enu(b, :) = d_en(1:2);
end

% Measure true ship-velocity FDOA bias if v_ship = 0 is wrongly assumed
fdoa_bias_v0 = zeros(numel(meases), 2);
for b = 1:numel(meases)
    idx_b = meases(b).idx_t;
    p_t = scen.ship_pos_ecef(idx_b, :); v_t = scen.ship_vel_ecef(idx_b, :);
    df_v = zeros(1, 3);
    for k = 1:3
        u_k = (scen.rf_pos_ecef(idx_b,:,k) - p_t); u_k = u_k / norm(u_k);
        df_v(k) = (tc.ais.fc_hz / tc.const.c) * dot(v_t, u_k);
    end
    fdoa_bias_v0(b, :) = [df_v(2) - df_v(1), df_v(3) - df_v(1)];
end

% AIS Spoof Detection using unbiased EKF position
i_last = fixes(end).idx_t;
spoof_alert.detected = false; spoof_alert.offset_km = 0;
if strcmpi(tc.ship.mode, 'spoof')
    p_ais = Coordinate_Transform('lla2ecef', scen.ais_lat(i_last), scen.ais_lon(i_last), 0, scen.cfg_wgs);
    p_ekf = Coordinate_Transform('lla2ecef', track.est_lla(end,1), track.est_lla(end,2), 0, scen.cfg_wgs);
    d_km  = norm(p_ekf - p_ais) / 1e3;
    if d_km > 3 * max(track.a95_m(end) / 1e3, 0.2)
        spoof_alert.detected = true; spoof_alert.offset_km = d_km;
    end
end

fprintf('[3/6] Raw-TDOA/FDOA EKF (dt=%.1f s): est %.1f kn, %.1f deg | 95%% ellipse = %.0f x %.0f m\n', ...
    pred.dt_lead_s, pred.speed_kn, pred.course_deg, pred.ellipse_95.a_m, pred.ellipse_95.b_m);
fprintf('      v_ship=0 FDOA bias removed: RMS %.2f Hz (%.1f x sigma_FDOA) | final NEES = %.2f\n', ...
    rms(fdoa_bias_v0(:)), rms(fdoa_bias_v0(:))/mean(vertcat(meases.sig_fdoa_hz),'all'), track.nees_pos(end));
if spoof_alert.detected
    fprintf('      [ALERT] AIS SPOOF DETECTED: RF fix disagrees with AIS by %.2f km!\n', spoof_alert.offset_km);
end

%% 4. Tasking Logic & 3 Trigger Gates
task = TC_Tasking_Logic(tc, scen, pred, t_now_s);
fprintf('[4/6] Tasking Gate: ISL=%d | Time=%d (margin +%.1f s) | Geom=%d (inc %.1f deg) | Swath=%d (%s) => CUE=%d\n', ...
    task.isl_access, task.gate_time, task.margin_s, task.gate_geom, task.inc_req_deg, ...
    task.gate_swath, task.sar_mode, task.cue_approved);

%% 5. Invoke Existing End-to-End SAR Pipeline WITH PER-PULSE MOVING SHIP
t0 = tic;
sarSatState.pos_ecef        = scen.sar_pos_ecef(i_sar_opt, :);
sarSatState.vel_ecef        = scen.sar_vel_ecef(i_sar_opt, :);
sarSatState.altitude_m      = norm(sarSatState.pos_ecef) - tc.const.Re;
sarSatState.inc_deg         = task.inc_req_deg;
sarSatState.inclination_deg = tc.constell.inclination_deg;
sarSatState.look_side       = 'right';
sarSatState.pass_direction  = 'ascending';

groundTruthShip.lat_deg    = scen.ship_lat(i_sar_opt);
groundTruthShip.lon_deg    = scen.ship_lon(i_sar_opt);
groundTruthShip.pos_ecef   = scen.ship_pos_ecef(i_sar_opt, :);
groundTruthShip.course_deg = tc.ship.course_deg;
groundTruthShip.speed_mps  = tc.ship.speed_mps;

sar_res = runSARTipAndCue(sarSatState, pred, pred.ellipse_95, groundTruthShip, task, tc);
fprintf('[5/6] Cued MOVING-SHIP SAR complete (%.2f s) | Chip = +/-%.0f m\n', ...
    toc(t0), sar_res.chip_half_m);

% Honest old vs new cue error
err_old_m = norm(pred_old.pos_ecef - groundTruthShip.pos_ecef);
err_new_m = sar_res.cue_err_true_m;

%% 6. Summary Table & 4 Updated Visualization Windows
fprintf('\n======================================================================\n');
fprintf('  TIP-AND-CUE (T&C) — MOVING-SHIP SAR & UNBIASED RAW-TDOA/FDOA EKF\n');
fprintf('======================================================================\n');
fprintf('  Constellation          : 3 RF (%.0f/%.0f/%.0f km) + SAR-1 (%.0f s trail)\n', ...
    scen.baselines_km(1), scen.baselines_km(2), scen.baselines_km(3), tc.constell.sar_trail_s);
fprintf('  Vessel (moving!)       : %.1f kn @ %.0f deg | v_r = %.2f m/s | AIS = %s\n', ...
    tc.ship.speed_knots, tc.ship.course_deg, sar_res.v_radial_mps, upper(tc.ship.mode));
fprintf('  v_ship=0 FDOA bias     : %.2f Hz RMS (%.1f x sigma_FDOA)\n', ...
    rms(fdoa_bias_v0(:)), rms(fdoa_bias_v0(:))/mean(vertcat(meases.sig_fdoa_hz),'all'));
fprintf('  Cue Err (old vs new)   : %.1f m (biased v=0) -> %.1f m (raw EKF)\n', ...
    err_old_m, err_new_m);
fprintf('  95%% Conf Ellipse       : %.1f m x %.1f m (raw EKF, dt=%.0f s)\n', ...
    pred.ellipse_95.a_m, pred.ellipse_95.b_m, pred.dt_lead_s);
fprintf('  SAR Mode / Slew        : %s (%.0f km) | slew %.1f deg | inc %.1f deg\n', ...
    task.sar_mode, task.swath_width_m/1e3, task.slew_angle_deg, task.inc_req_deg);
fprintf('  Latency Margin         : +%.1f s  |  Gate: %s\n', ...
    task.margin_s, ternary(task.cue_approved, 'APPROVED', 'REJECTED'));
fprintf('----------------------------------------------------------------------\n');
fprintf('  Moving-ship Az Shift   : theory %.1f m | measured %.1f m\n', ...
    sar_res.az_shift_theory_m, sar_res.az_shift_meas_m);
fprintf('  Imaged Ship vs Cue Ctr : %.1f m (az %.1f, rg %.1f)\n', ...
    sar_res.sar_loc_err_m, sar_res.sar_peak_az_m, sar_res.sar_peak_rg_m);
fprintf('  Imaged vs Shifted Truth: %.1f m (physical hull err = %.1f m)\n', ...
    sar_res.sar_vs_theory_err_m, sar_res.sar_vs_truth_err_m);
fprintf('  Doppler Offset (incl vr): %.1f Hz | dRCM = %.4f m\n', ...
    sar_res.doppler_offset_hz, sar_res.rcm_residual_m);
fprintf('  Spotlight 10 km Swath  : %s\n', ternary(sar_res.capture_swath_hit, 'HIT', 'MISS'));
fprintf('  Local Chip (+/-%.0f m) : %s\n', ...
    sar_res.chip_half_m, ternary(sar_res.capture_chip_hit, 'HIT', 'MISS'));
fprintf('======================================================================\n\n');

t0 = tic;
TC_Visualize(tc, scen, fixes, meases, track, pred, task, sar_res, spoof_alert);
fprintf('[6/6] Exported 4 updated T&C windows to %s  (%.2f s)\n', tc.sim.output_dir, toc(t0));
fprintf('=== Total T&C Runtime: %.2f s ===\n', toc(t_total));

function out = ternary(cond, a, b)
    if cond, out = a; else, out = b; end
end
