%% MAIN_TIPANDCUE_LIVE  Interactive 3D Viewer & Real-Time Detection/Imaging
%  Runs the complete 4-satellite Tip-and-Cue simulation, then launches:
%    1. Dark-theme 3D Live Mission Control Viewer (TC_Live_Viewer.m)
%       - Real-time orbital pass, RF intercept rays, AIS spoof alert,
%         animated ISL cue pulse, slewing 3D SAR beam cone, and progressive
%         coherent Back-Projection SAR image formation!
%       - Also exports MP4 video + animated GIF + phase keyframes to results_tc/
%    2. Interactive MATLAB satelliteScenarioViewer (when run in Desktop GUI)

clear; clc; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));
t_total = tic;

fprintf('=== Tip-and-Cue Live 3D Viewer & Real-Time Imaging ===\n');

%% 1. Run Full End-to-End Tip-and-Cue Data Pipeline
tc = TC_Config();
rng(tc.sim.rng_seed);

scen = TC_Scenario_Setup(tc);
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
    fix_b  = TDOA_FDOA_Solver(tc, scen, meas_b, init_guess);
    init_guess = [fix_b.lat_deg, fix_b.lon_deg];
    if isempty(meases), meases = meas_b; fixes = fix_b;
    else, meases(b) = meas_b; fixes(b) = fix_b; end %#ok<SAGROW>
end

valid_sar_idx = find(scen.sar_valid_win);
[~, rel_opt]  = min(abs(scen.sar_squint_deg(valid_sar_idx)));
i_sar_opt     = valid_sar_idx(rel_opt);
t_sar_collect = scen.t_vec(i_sar_opt);

[pred, track] = TC_EKF_Tracker(tc, scen, fixes, t_sar_collect);

i_last = fixes(end).idx_t;
spoof_alert.detected = false; spoof_alert.offset_km = 0;
if strcmpi(tc.ship.mode, 'spoof')
    p_ais = Coordinate_Transform('lla2ecef', scen.ais_lat(i_last), scen.ais_lon(i_last), 0, scen.cfg_wgs);
    d_km  = norm(fixes(end).pos_ecef - p_ais) / 1e3;
    if d_km > 3 * max(fixes(end).ellipse_95.a_m / 1e3, 0.2)
        spoof_alert.detected = true; spoof_alert.offset_km = d_km;
    end
end

task = TC_Tasking_Logic(tc, scen, pred, fixes(end).t_s);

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

%% 2. Open Built-in MATLAB 3D satelliteScenarioViewer IMMEDIATELY (Interactive)
is_headless = strcmpi(getenv('MATLAB_BATCH_MODE'), '1') || batchStartupOptionUsed;
if ~is_headless
    fprintf('[2/3] Opening built-in 3D satelliteScenarioViewer...\n');
    try
        v = satelliteScenarioViewer(scen.sc, 'ShowDetails', true);
        try
            show(scen.ac_isl);
        catch
            % ISL access line is automatically shown on viewer when created
        end
        try
            camtarget(v, scen.vessel);
        catch
        end
        play(scen.sc, 'PlaybackSpeedMultiplier', 15);
    catch ME
        warning('main_TipAndCue_Live:ViewerFailed', ...
            'Could not open satelliteScenarioViewer: %s', ME.message);
    end
end

%% 3. Run Cued SAR Pipeline & Launch Custom 3D Live Mission Control Viewer
fprintf('[3/3] Running cued SAR pipeline & launching 3D Live Mission Control...\n');
sar_res = runSARTipAndCue(sarSatState, pred, pred.ellipse_95, groundTruthShip, task, tc);
fprintf('      Cue err = %.1f m | Chip HIT = %d | Mode = %s\n', ...
    sar_res.cue_err_true_m, sar_res.capture_chip_hit, task.sar_mode);

% Set export_media = true if you also want to re-record MP4/GIF/PNGs
export_media = is_headless;
opts.save_video = export_media;
opts.save_gif   = export_media;
opts.save_keys  = export_media;
opts.fps        = 10;
viewer_out = TC_Live_Viewer(tc, scen, fixes, meases, track, pred, task, sar_res, spoof_alert, opts);

fprintf('=== Live Viewer Complete (%.2f s | %d frames) ===\n', toc(t_total), viewer_out.n_frames);
