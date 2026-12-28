%% RUN_TC_MONTECARLO  Statistical Monte Carlo Validation of Tip-and-Cue
%  Compares:
%    1. Legacy decoupled v_ship = 0 TDOA/FDOA solver + EKF (biased FDOA!)
%    2. Tightly coupled RAW-TDOA/FDOA EKF (models v_ship inside h(x)!)
%
%  Reports over N_mc independent randomized trials:
%    - Empirical 95% confidence ellipse coverage at t_RF_fix & t_SAR_collect
%    - Mean 2D NEES (expected value = 2.00 for a calibrated filter)
%    - Mean & 95th-percentile cue error [m]
%    - Capture Probability P_capture (INCLUDING moving-target azimuth shift!)
%    - AIS spoof detection rate (%)

clear; clc; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));
t_start = tic;

N_mc = 200;
tc   = TC_Config();
scen = TC_Scenario_Setup(tc);

% Fixed AIS burst indices & optimal SAR collect time
vis_idx = find(scen.rf_all_vis);
[~, i_rf_ctr] = min(abs(scen.t_vec(vis_idx) - tc.constell.rf_pass_time_s));
step_s  = round(tc.ais.burst_interval_s / tc.sim.sample_time_s);
half_sp = floor((tc.solver.max_bursts - 1) / 2) * step_s;
i_start = max(vis_idx(1), vis_idx(i_rf_ctr) - half_sp);
i_end   = min(vis_idx(end), i_start + (tc.solver.max_bursts - 1) * step_s);
burst_indices = i_start:step_s:i_end;
burst_indices = burst_indices(scen.rf_all_vis(burst_indices));

valid_sar_idx = find(scen.sar_valid_win);
[~, rel_opt]  = min(abs(scen.sar_squint_deg(valid_sar_idx)));
i_sar_opt     = valid_sar_idx(rel_opt);
t_sar_collect = scen.t_vec(i_sar_opt);
p_true_col    = scen.ship_pos_ecef(i_sar_opt, :);
lat_col_tr    = scen.ship_lat(i_sar_opt);
lon_col_tr    = scen.ship_lon(i_sar_opt);

% Moving-target azimuth displacement at SAR collect (16 kn, course 62 deg)
cfg_tmp = SAR_Config();
cfg_tmp.scene.lat_deg = lat_col_tr; cfg_tmp.scene.lon_deg = lon_col_tr;
cfg_tmp.orbit.altitude_m = norm(scen.sar_pos_ecef(i_sar_opt,:)) - tc.const.Re;
cfg_tmp.orbit.incidence_deg = scen.sar_inc_deg(i_sar_opt);
orb_tmp = Orbit_Propagator(cfg_tmp);
t_az_hdg = mod(atan2d(orb_tmp.t_az_enu(1), orb_tmp.t_az_enu(2)), 360.0);
hdg_rel  = mod(t_az_hdg - tc.ship.course_deg, 360.0);
v_rg     = tc.ship.speed_mps * sind(hdg_rel);
v_r      = v_rg * sind(orb_tmp.incidence_deg);
az_shift_m = -orb_tmp.R0 * (v_r / orb_tmp.vg);

fprintf('=== Monte Carlo Validation (%d trials | moving-target shift = %.1f m) ===\n', N_mc, az_shift_m);

% Storage arrays
err_old_fix = zeros(N_mc, 1); err_new_fix = zeros(N_mc, 1);
err_old_col = zeros(N_mc, 1); err_new_col = zeros(N_mc, 1);
in95_old_fix = false(N_mc, 1); in95_new_fix = false(N_mc, 1);
in95_old_col = false(N_mc, 1); in95_new_col = false(N_mc, 1);
nees_old_col = zeros(N_mc, 1); nees_new_col = zeros(N_mc, 1);
err_en_new   = zeros(N_mc, 2);
err_en_old   = zeros(N_mc, 2);
a95_new_col  = zeros(N_mc, 1);
a95_old_col  = zeros(N_mc, 1);
hit_swath_10km = false(N_mc, 1);
hit_chip_1km   = false(N_mc, 1);
spoof_det      = false(N_mc, 1);
app_tot_err    = zeros(N_mc, 1);

% Exact true ship position at last RF burst
i_last_rf = burst_indices(end);
lat_rf_tr = scen.ship_lat(i_last_rf);
lon_rf_tr = scen.ship_lon(i_last_rf);

chi2_95 = tc.solver.chi2_95;

for t_i = 1:N_mc
    rng(10000 + t_i);
    init_guess = [scen.ship_lat(burst_indices(1)) + 0.01, ...
                  scen.ship_lon(burst_indices(1)) - 0.01];
    meases = []; fixes = [];
    for b = 1:numel(burst_indices)
        mb = RF_AIS_Channel(tc, scen, burst_indices(b));
        fb = TDOA_FDOA_Solver(tc, scen, mb, init_guess);
        init_guess = [fb.lat_deg, fb.lon_deg];
        if isempty(meases), meases = mb; fixes = fb;
        else, meases(b) = mb; fixes(b) = fb; end %#ok<SAGROW>
    end

    % 1. Legacy decoupled (v_ship = 0) EKF
    [p_old, tr_old] = TC_EKF_Tracker(tc, scen, fixes, t_sar_collect);
    % 2. Tightly coupled RAW-TDOA/FDOA EKF (models v_ship inside h(x))
    [p_new, tr_new] = TC_EKF_RawTDOA_FDOA(tc, scen, meases, fixes(1), t_sar_collect);

    % Errors at last RF burst (filter convergence)
    e_rf_old = Coordinate_Transform('ecef2enu', ...
        Coordinate_Transform('lla2ecef', tr_old.est_lla(end,1), tr_old.est_lla(end,2), 0, scen.cfg_wgs), ...
        lat_rf_tr, lon_rf_tr, 0, scen.cfg_wgs);
    e_rf_new = Coordinate_Transform('ecef2enu', ...
        Coordinate_Transform('lla2ecef', tr_new.est_lla(end,1), tr_new.est_lla(end,2), 0, scen.cfg_wgs), ...
        lat_rf_tr, lon_rf_tr, 0, scen.cfg_wgs);
    e_rf_old = e_rf_old(1:2).'; e_rf_new = e_rf_new(1:2).';
    err_old_fix(t_i) = norm(e_rf_old);
    err_new_fix(t_i) = norm(e_rf_new);
    in95_old_fix(t_i) = (e_rf_old.' * (tr_old.P_final(1:2,1:2) \ e_rf_old)) <= chi2_95;
    in95_new_fix(t_i) = (e_rf_new.' * (tr_new.P_final(1:2,1:2) \ e_rf_new)) <= chi2_95;

    % Errors at t_SAR_collect (lead-ahead prediction)
    e_col_old = Coordinate_Transform('ecef2enu', p_old.pos_ecef, lat_col_tr, lon_col_tr, 0, scen.cfg_wgs);
    e_col_new = Coordinate_Transform('ecef2enu', p_new.pos_ecef, lat_col_tr, lon_col_tr, 0, scen.cfg_wgs);
    e_col_old = e_col_old(1:2).'; e_col_new = e_col_new(1:2).';
    err_en_old(t_i, :) = e_col_old.';
    err_en_new(t_i, :) = e_col_new.';
    err_old_col(t_i)   = norm(e_col_old);
    err_new_col(t_i)   = norm(e_col_new);

    n_old = e_col_old.' * (p_old.P_pos_enu \ e_col_old);
    n_new = e_col_new.' * (p_new.P_pos_enu \ e_col_new);
    nees_old_col(t_i) = n_old;
    nees_new_col(t_i) = n_new;
    in95_old_col(t_i) = n_old <= chi2_95;
    in95_new_col(t_i) = n_new <= chi2_95;
    a95_old_col(t_i)  = p_old.ellipse_95.a_m;
    a95_new_col(t_i)  = p_new.ellipse_95.a_m;

    % Total apparent displaced ship offset (true cue err + moving-target az shift!)
    d_az_e = -dot(e_col_new, orb_tmp.t_az_enu(1:2));
    d_rg_e = -dot(e_col_new, orb_tmp.t_rg_enu(1:2));
    app_az = d_az_e + az_shift_m;
    app_rg = d_rg_e;
    app_tot_err(t_i)    = hypot(app_az, app_rg);
    hit_swath_10km(t_i) = (app_tot_err(t_i) <= tc.sar_task.spot_swath_m / 2);
    hit_chip_1km(t_i)   = (abs(app_az) <= 1000) && (abs(app_rg) <= 1000);

    % Spoof detection check
    p_ais = Coordinate_Transform('lla2ecef', scen.ais_lat(i_last_rf), scen.ais_lon(i_last_rf), 0, scen.cfg_wgs);
    p_est = Coordinate_Transform('lla2ecef', tr_new.est_lla(end,1), tr_new.est_lla(end,2), 0, scen.cfg_wgs);
    spoof_det(t_i) = (norm(p_est - p_ais) > 3 * max(tr_new.a95_m(end), 200));
end

%% Summary Table
fprintf('\n======================================================================\n');
fprintf('  MONTE CARLO VALIDATION SUMMARY  (N = %d trials)\n', N_mc);
fprintf('======================================================================\n');
fprintf('  Metric                         | Biased v=0 EKF | Raw-TDOA/FDOA EKF\n');
fprintf('---------------------------------+----------------+-------------------\n');
fprintf('  Mean err @ RF fix (m)          | %10.1f     | %10.1f\n', mean(err_old_fix), mean(err_new_fix));
fprintf('  95%% coverage @ RF fix (%%)      | %10.1f%%    | %10.1f%%\n', 100*mean(in95_old_fix), 100*mean(in95_new_fix));
fprintf('  Mean err @ SAR collect (m)     | %10.1f     | %10.1f\n', mean(err_old_col), mean(err_new_col));
fprintf('  P95 err @ SAR collect (m)      | %10.1f     | %10.1f\n', prctile_local(err_old_col,95), prctile_local(err_new_col,95));
fprintf('  Mean 95%% ellipse semi-maj (m)  | %10.1f     | %10.1f\n', mean(a95_old_col), mean(a95_new_col));
fprintf('  95%% coverage @ SAR (%%)         | %10.1f%%    | %10.1f%%\n', 100*mean(in95_old_col), 100*mean(in95_new_col));
fprintf('  Mean 2D NEES (ideal = 2.00)    | %10.2f     | %10.2f\n', mean(nees_old_col), mean(nees_new_col));
fprintf('---------------------------------+----------------+-------------------\n');
fprintf('  Moving-ship Az Shift           : %.1f m (16 kn, v_r = %.2f m/s)\n', az_shift_m, v_r);
fprintf('  Displaced ship vs cue (mean)   : %.1f m (P95 = %.1f m)\n', mean(app_tot_err), prctile_local(app_tot_err,95));
fprintf('  P_capture (10 km Spotlight)    : %.1f%%\n', 100*mean(hit_swath_10km));
fprintf('  P_capture (+/-1 km fine chip)  : %.1f%%\n', 100*mean(hit_chip_1km));
fprintf('  AIS Spoof Detection Rate       : %.1f%%\n', 100*mean(spoof_det));
fprintf('  Runtime                        : %.2f s\n', toc(t_start));
fprintf('======================================================================\n\n');

%% Export Validation Figure
fig_vis = 'on';
if strcmpi(getenv('MATLAB_BATCH_MODE'), '1') || batchStartupOptionUsed, fig_vis = 'off'; end

f = figure('Name', 'Tip-and-Cue Monte Carlo Validation', ...
    'Color', 'w', 'Position', [40, 60, 1380, 480], 'Visible', fig_vis);
tl = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

% Panel 1: 2D Error Cloud vs Nominal 95% Ellipse
ax1 = nexttile(tl);
hold(ax1, 'on'); grid(ax1, 'on'); axis(ax1, 'equal');
scatter(ax1, err_en_old(:,1), err_en_old(:,2), 18, [0.85 0.35 0.35], 'filled', ...
    'MarkerFaceAlpha', 0.45, 'DisplayName', sprintf('Biased v=0 (cov=%.0f%%)', 100*mean(in95_old_col)));
scatter(ax1, err_en_new(:,1), err_en_new(:,2), 20, [0.10 0.50 0.85], 'filled', ...
    'MarkerFaceAlpha', 0.60, 'DisplayName', sprintf('Raw EKF (cov=%.0f%%)', 100*mean(in95_new_col)));
th = linspace(0, 2*pi, 120);
plot(ax1, mean(a95_new_col)*cos(th), mean(a95_new_col)*sin(th), 'b-', 'LineWidth', 1.8, ...
    'DisplayName', sprintf('Mean 95%% (%.0f m)', mean(a95_new_col)));
xlabel(ax1, 'East Cue Error (m)'); ylabel(ax1, 'North Cue Error (m)');
title(ax1, sprintf('Cue Error Cloud @ SAR Collect (N = %d)', N_mc));
legend(ax1, 'Location', 'best', 'FontSize', 7.5);

% Panel 2: Empirical 95% Coverage Comparison
ax2 = nexttile(tl);
vals = [100*mean(in95_old_fix), 100*mean(in95_new_fix); ...
        100*mean(in95_old_col), 100*mean(in95_new_col)];
b = bar(ax2, vals);
b(1).FaceColor = [0.85 0.35 0.35]; b(2).FaceColor = [0.12 0.55 0.85];
hold(ax2, 'on'); yline(ax2, 95, 'k--', 'LineWidth', 1.6, 'DisplayName', 'Nominal 95%');
xticklabels(ax2, {'@ Last RF Fix', '@ SAR Collect'});
ylim(ax2, [0, 108]); grid(ax2, 'on');
ylabel(ax2, 'Empirical Coverage (%)');
title(ax2, '95% Ellipse Calibration');
legend(ax2, {'Biased v=0 EKF', 'Raw-TDOA/FDOA EKF', 'Nominal 95%'}, 'Location', 'south', 'FontSize', 7.5);

% Panel 3: Displaced Moving-Ship Offset vs 1 km Chip & 5 km Half-Swath
ax3 = nexttile(tl);
histogram(ax3, app_tot_err, 22, 'FaceColor', [0.15 0.65 0.45], 'EdgeColor', 'w', ...
    'DisplayName', 'Total displaced offset');
hold(ax3, 'on');
xline(ax3, 1000, 'b--', 'LineWidth', 1.6, 'DisplayName', '1 km chip half-width');
grid(ax3, 'on');
xlabel(ax3, 'Imaged Ship Offset from Cue Center (m)');
ylabel(ax3, 'Trial Count');
title(ax3, sprintf('Moving-Ship Offset (P_{10km}=%.0f%%, P_{1km}=%.0f%%)', ...
    100*mean(hit_swath_10km), 100*mean(hit_chip_1km)));
legend(ax3, 'Location', 'northeast', 'FontSize', 7.5);

sgtitle(tl, sprintf('Tip-and-Cue Monte Carlo Validation (N = %d | 16 kn Moving Ship | Az Shift = %.0f m)', ...
    N_mc, az_shift_m), 'FontWeight', 'bold', 'FontSize', 12);

out_png = fullfile(tc.sim.output_dir, 'tc_monte_carlo_validation.png');
if ~exist(tc.sim.output_dir, 'dir'), mkdir(tc.sim.output_dir); end
exportgraphics(f, out_png, 'Resolution', 150);
fprintf('Saved Monte Carlo plot: %s\n', out_png);

%% Toolbox-free percentile helper
function v = prctile_local(x, p)
    xs = sort(x(:));
    k  = max(1, min(numel(xs), ceil((p/100) * numel(xs))));
    v  = xs(k);
end
