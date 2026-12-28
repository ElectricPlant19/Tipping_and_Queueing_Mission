function TC_Visualize(tc, scen, fixes, meases, track, pred, task, sar_res, spoof_alert)
%TC_VISUALIZE Generates 4 publication-quality Tip-and-Cue (T&C) figures:
%   T&C Window 1: 4-Satellite LEO formation, baselines & access windows
%   T&C Window 2: Maritime geolocation, spoof detection, EKF & 95% ellipse
%   T&C Window 3: Latency/slew waterfall timeline, SAR geometry & residuals
%   T&C Window 4: Cued focused SAR image (cue crosshair, ship offset & zoom)

if tc.sim.save_figures && ~exist(tc.sim.output_dir, 'dir')
    mkdir(tc.sim.output_dir);
end

fig_vis = 'on';
if strcmpi(getenv('MATLAB_BATCH_MODE'), '1') || batchStartupOptionUsed
    fig_vis = 'off';
end

%% ========================================================================
%  T&C WINDOW 1 — Constellation Formation, Baselines & Access Windows
% =========================================================================
f1 = figure('Name', 'T&C Window 1 - 4-Satellite Formation and Access', ...
    'Color', 'w', 'Position', [40, 60, 1340, 560], 'Visible', fig_vis);
tl1 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

% Panel 1a: 3D Earth + 4-Satellite Trajectories (ECEF km)
ax11 = nexttile(tl1);
hold(ax11, 'on');
[sx, sy, sz] = sphere(40);
Re_km = tc.const.Re / 1e3;
surf(ax11, Re_km*sx, Re_km*sy, Re_km*sz, 'FaceColor', [0.82 0.90 0.97], ...
    'EdgeColor', [0.65 0.75 0.85], 'EdgeAlpha', 0.2, 'FaceAlpha', 0.92, 'HandleVisibility', 'off');

rf_cols = {[0.05 0.45 0.85], [0.00 0.65 0.65], [0.15 0.70 0.30]};
[~, i_rf] = min(abs(scen.t_vec - tc.constell.rf_pass_time_s));
for k = 1:3
    p_km = scen.rf_pos_ecef(:, :, k) / 1e3;
    plot3(ax11, p_km(:,1), p_km(:,2), p_km(:,3), '-', 'Color', rf_cols{k}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('RF-%d', k));
    scatter3(ax11, p_km(i_rf,1), p_km(i_rf,2), p_km(i_rf,3), 65, rf_cols{k}, 'filled', ...
        'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
end
sar_km = scen.sar_pos_ecef / 1e3;
plot3(ax11, sar_km(:,1), sar_km(:,2), sar_km(:,3), 'r-', 'LineWidth', 2.0, 'DisplayName', 'SAR-1 (Trailing)');
scatter3(ax11, sar_km(i_rf,1), sar_km(i_rf,2), sar_km(i_rf,3), 80, 'r', 's', 'filled', ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'SAR-1 at RF pass');

% Draw ISL line RF-1 -> SAR-1 at RF fix time
p1 = scen.rf_pos_ecef(i_rf, :, 1) / 1e3;
ps = sar_km(i_rf, :);
plot3(ax11, [p1(1) ps(1)], [p1(2) ps(2)], [p1(3) ps(3)], 'm--', 'LineWidth', 1.5, 'DisplayName', 'ISL Cue Link');

sh_km = scen.ship_pos_ecef / 1e3;
scatter3(ax11, sh_km(i_rf,1), sh_km(i_rf,2), sh_km(i_rf,3), 75, [0.95 0.50 0.05], 'd', 'filled', ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'Vessel (Arabian Sea)');

axis(ax11, 'equal'); grid(ax11, 'on');
view(ax11, sh_km(i_rf,:)/norm(sh_km(i_rf,:)) + [0.45, -0.35, 0.25]);
xlabel(ax11, 'ECEF X (km)'); ylabel(ax11, 'ECEF Y (km)'); zlabel(ax11, 'ECEF Z (km)');
title(ax11, '4-Sat LEO T&C Formation (h = 525 km)');
legend(ax11, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 7.5);

% Panel 1b: Ground Tracks & Triangular RF Baseline Inset
ax12 = nexttile(tl1);
hold(ax12, 'on');
for k = 1:3
    plot(ax12, scen.rf_lla(:, 2, k), scen.rf_lla(:, 1, k), '-', 'Color', rf_cols{k}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('RF-%d', k));
    scatter(ax12, scen.rf_lla(i_rf, 2, k), scen.rf_lla(i_rf, 1, k), 65, rf_cols{k}, 'filled', ...
        'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
end
% Triangle connecting RF-1, RF-2, RF-3
tri_lon = [scen.rf_lla(i_rf, 2, 1), scen.rf_lla(i_rf, 2, 2), scen.rf_lla(i_rf, 2, 3), scen.rf_lla(i_rf, 2, 1)];
tri_lat = [scen.rf_lla(i_rf, 1, 1), scen.rf_lla(i_rf, 1, 2), scen.rf_lla(i_rf, 1, 3), scen.rf_lla(i_rf, 1, 1)];
plot(ax12, tri_lon, tri_lat, 'k:', 'LineWidth', 1.4, 'HandleVisibility', 'off');
plot(ax12, scen.sar_lla(:, 2), scen.sar_lla(:, 1), 'r--', 'LineWidth', 1.4, 'DisplayName', 'SAR-1 track');
plot(ax12, scen.ship_lon, scen.ship_lat, '-', 'Color', [0.95 0.45 0.05], 'LineWidth', 2.2, 'DisplayName', 'Ship track');
scatter(ax12, scen.ship_lon(i_rf), scen.ship_lat(i_rf), 75, [0.95 0.45 0.05], 'd', 'filled', ...
    'MarkerEdgeColor', 'k', 'HandleVisibility', 'off');
grid(ax12, 'on'); axis(ax12, 'equal');
xlim(ax12, [65, 74]); ylim(ax12, [4, 26]);
xlabel(ax12, 'Longitude (deg E)'); ylabel(ax12, 'Latitude (deg N)');
title(ax12, sprintf('Ground Tracks (Baselines: %.0f / %.0f / %.0f km)', ...
    scen.baselines_km(1), scen.baselines_km(2), scen.baselines_km(3)));
legend(ax12, 'Location', 'northwest', 'FontSize', 7.5);

% Panel 1c: Synchronized Access Timeline (satelliteScenario)
ax13 = nexttile(tl1);
hold(ax13, 'on');
t = scen.t_vec;
plot_interval(ax13, t, scen.rf_all_vis, 3, [0.10 0.55 0.85]);
plot_interval(ax13, t, scen.isl_status, 2, [0.65 0.25 0.80]);
plot_interval(ax13, t, scen.sar_valid_win, 1, [0.85 0.20 0.20]);

% Mark captured AIS bursts and SAR collect time
burst_t = [fixes.t_s];
scatter(ax13, burst_t, 3 * ones(size(burst_t)), 28, 'y', 'filled', 'MarkerEdgeColor', 'k', ...
    'DisplayName', 'AIS bursts');
xline(ax13, task.t_now_s, 'b--', 'LineWidth', 1.3, 'DisplayName', sprintf('RF cue (%.0f s)', task.t_now_s));
xline(ax13, task.t_collect_s, 'r--', 'LineWidth', 1.5, 'DisplayName', sprintf('SAR collect (%.0f s)', task.t_collect_s));

yticks(ax13, [1, 2, 3]);
yticklabels(ax13, {'SAR 20-50° Win', 'ISL (RF1-SAR1)', '3-Sat RF Vis'});
ylim(ax13, [0.3, 3.7]); xlim(ax13, [0, tc.sim.duration_s]);
grid(ax13, 'on');
xlabel(ax13, 'Scenario Time (s)');
title(ax13, sprintf('Access Windows (SAR Trail = %.0f s)', tc.constell.sar_trail_s));
legend(ax13, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 7.5);

sgtitle(tl1, 'T&C Window 1 — 4-Satellite Constellation Geometry & Synchronized Access', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  T&C WINDOW 2 — Maritime Geolocation, Spoof Detection, EKF & 95% Ellipse
% =========================================================================
f2 = figure('Name', 'T&C Window 2 - TDOA/FDOA Geolocation and EKF', ...
    'Color', 'w', 'Position', [60, 55, 1300, 560], 'Visible', fig_vis);
tl2 = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% Local ENU helper centered at EKF origin
lat0 = track.lat0_ref; lon0 = track.lon0_ref;
to_en = @(la, lo) lla_to_en_vec(la, lo, lat0, lon0, scen.cfg_wgs);

% Panel 2a: Wide Theater View (Shows AIS Spoofing Alert if enabled!)
ax21 = nexttile(tl2);
hold(ax21, 'on');
sh_en  = to_en(scen.ship_lat, scen.ship_lon) / 1e3;
plot(ax21, sh_en(:,1), sh_en(:,2), 'k-', 'LineWidth', 1.8, 'DisplayName', 'True vessel track');
if strcmpi(tc.ship.mode, 'spoof')
    ais_en = to_en(scen.ais_lat, scen.ais_lon) / 1e3;
    plot(ax21, ais_en(:,1), ais_en(:,2), 'm--', 'LineWidth', 1.8, 'DisplayName', 'Spoofed AIS claimed');
end
[~, i_col] = min(abs(scen.t_vec - pred.t_collect_s));
sh_col_en = to_en(scen.ship_lat(i_col), scen.ship_lon(i_col)) / 1e3;
plot(ax21, track.fix_enu(:,1)/1e3, track.fix_enu(:,2)/1e3, 'bo', 'MarkerSize', 5, 'DisplayName', 'TDOA/FDOA fixes');
plot(ax21, track.est_enu(:,1)/1e3, track.est_enu(:,2)/1e3, 'g-', 'LineWidth', 2.0, 'DisplayName', 'EKF track');
scatter(ax21, pred.enu_m(1)/1e3, pred.enu_m(2)/1e3, 80, 'r', 'x', 'LineWidth', 2.0, 'DisplayName', 'EKF pred @ SAR');
scatter(ax21, sh_col_en(1), sh_col_en(2), 65, [0.95 0.50 0.05], 'd', 'filled', ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'True ship @ SAR');
grid(ax21, 'on'); axis(ax21, 'equal');
xlabel(ax21, 'East (km)'); ylabel(ax21, 'North (km)');
if spoof_alert.detected
    title(ax21, sprintf('Theater View — SPOOF DETECTED (%.1f km mismatch!)', spoof_alert.offset_km), ...
        'Color', [0.75 0 0]);
else
    title(ax21, sprintf('Theater View — Mode: %s', upper(tc.ship.mode)));
end
legend(ax21, 'Location', 'northwest', 'FontSize', 7.5);

% Panel 2b: Zoomed Geolocation & Lead-Ahead 95% Confidence Ellipse [m]
ax22 = nexttile(tl2);
hold(ax22, 'on');
plot(ax22, sh_en(:,1)*1e3, sh_en(:,2)*1e3, 'k-', 'LineWidth', 1.4, 'DisplayName', 'True trajectory');
plot(ax22, track.fix_enu(:,1), track.fix_enu(:,2), 'bo', 'MarkerSize', 6, 'LineWidth', 1.2, 'DisplayName', 'Single-burst fixes');
plot(ax22, track.est_enu(:,1), track.est_enu(:,2), 'g-s', 'MarkerSize', 4, 'LineWidth', 1.6, 'DisplayName', 'EKF filtered');

% First & last single-burst 95% ellipses
e1 = fixes(1).ellipse_95.xy_pts + track.fix_enu(1, :);
eN = fixes(end).ellipse_95.xy_pts + track.fix_enu(end, :);
plot(ax22, e1(:,1), e1(:,2), 'c--', 'LineWidth', 1.0, 'DisplayName', 'Single-burst 95% (first)');
plot(ax22, eN(:,1), eN(:,2), 'b--', 'LineWidth', 1.2, 'DisplayName', 'Single-burst 95% (last)');

% Expanded lead-ahead 95% uncertainty ellipse at t_SAR_collect
ep = pred.ellipse_95.xy_abs;
fill(ax22, ep(:,1), ep(:,2), [1.0 0.85 0.85], 'FaceAlpha', 0.45, 'EdgeColor', 'r', ...
    'LineWidth', 1.8, 'DisplayName', sprintf('Lead-ahead 95%% (a = %.0f m)', pred.ellipse_95.a_m));
scatter(ax22, pred.enu_m(1), pred.enu_m(2), 95, 'r', 'x', 'LineWidth', 2.2, 'DisplayName', 'SAR cue center');
scatter(ax22, sh_col_en(1)*1e3, sh_col_en(2)*1e3, 85, [0.95 0.50 0.05], 'd', 'filled', ...
    'MarkerEdgeColor', 'k', 'DisplayName', sprintf('True ship (err = %.0f m)', sar_res.cue_err_true_m));

% Zoom cleanly around track + predicted ellipse
all_x = [track.fix_enu(:,1); ep(:,1); sh_col_en(1)*1e3];
all_y = [track.fix_enu(:,2); ep(:,2); sh_col_en(2)*1e3];
pad_x = max(150, 0.15 * (max(all_x) - min(all_x)));
pad_y = max(150, 0.15 * (max(all_y) - min(all_y)));
xlim(ax22, [min(all_x)-pad_x, max(all_x)+pad_x]);
ylim(ax22, [min(all_y)-pad_y, max(all_y)+pad_y]);
grid(ax22, 'on'); axis(ax22, 'equal');
xlabel(ax22, 'East Offset (m)'); ylabel(ax22, 'North Offset (m)');
title(ax22, sprintf('EKF Lead-Ahead (\\Deltat = %.0f s | Est %.1f kn, %.0f\\circ)', ...
    pred.dt_lead_s, pred.speed_kn, pred.course_deg));
legend(ax22, 'Location', 'best', 'FontSize', 7.2);

sgtitle(tl2, 'T&C Window 2 — WGS-84 TDOA/FDOA Fusion, EKF Tracking & 95% Uncertainty Ellipse', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  T&C WINDOW 3 — Latency Waterfall, Attitude Slew & Geolocation Errors
% =========================================================================
f3 = figure('Name', 'T&C Window 3 - Latency Budget and Tasking Geometry', ...
    'Color', 'w', 'Position', [80, 50, 1340, 480], 'Visible', fig_vis);
tl3 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

% Panel 3a: Tip-and-Cue Latency & Slew Waterfall
ax31 = nexttile(tl3);
hold(ax31, 'on');
t0_rf = fixes(1).t_s;
t_now = task.t_now_s;
stages = { ...
    'RF Burst Capture',  t0_rf,                                   t_now - t0_rf,      [0.12 0.50 0.85]; ...
    'RF Solver / Fix',   t_now,                                   task.t_rf_fix_s,    [0.20 0.68 0.75]; ...
    'ISL Relay',         t_now + task.t_rf_fix_s,                 task.t_isl_s,       [0.65 0.25 0.80]; ...
    'Mode & Tasking',    t_now + task.t_rf_fix_s + task.t_isl_s,  task.t_tasking_s,   [0.95 0.60 0.10]; ...
    'SAR Slew + Settle', t_now + task.t_latency_s,                task.t_slew_s,      [0.85 0.22 0.22]; ...
    'SAR Collect Margin',task.t_ready_s,                          max(task.margin_s,0), [0.20 0.72 0.35] };

for i = 1:size(stages, 1)
    y_pos = size(stages, 1) + 1 - i;
    rectangle(ax31, 'Position', [stages{i,2}, y_pos - 0.32, max(stages{i,3}, 0.5), 0.64], ...
        'FaceColor', stages{i,4}, 'EdgeColor', 'k', 'LineWidth', 0.8);
    text(ax31, stages{i,2} + stages{i,3} + 2.5, y_pos, sprintf('%.1f s', stages{i,3}), ...
        'FontSize', 8, 'VerticalAlignment', 'middle', 'FontWeight', 'bold');
end
xline(ax31, task.t_collect_s, 'r--', 'LineWidth', 1.6, 'Label', 'SAR Collect', 'LabelVerticalAlignment', 'bottom');
yticks(ax31, 1:size(stages,1));
yticklabels(ax31, flipud(stages(:,1)));
ylim(ax31, [0.3, size(stages,1)+0.7]);
xlim(ax31, [max(0, t0_rf-15), task.t_collect_s + 30]);
grid(ax31, 'on');
xlabel(ax31, 'Scenario Time (s)');
title(ax31, sprintf('Latency Waterfall (Margin = +%.1f s | %s)', task.margin_s, task.sar_mode));

% Panel 3b: SAR-1 Incidence Angle & Valid 20–50 deg Envelope
ax32 = nexttile(tl3);
hold(ax32, 'on');
patch(ax32, [0 tc.sim.duration_s tc.sim.duration_s 0], ...
    [tc.sar_task.inc_min_deg tc.sar_task.inc_min_deg tc.sar_task.inc_max_deg tc.sar_task.inc_max_deg], ...
    [0.85 0.96 0.85], 'EdgeColor', 'none', 'DisplayName', 'Valid 20–50° band');
plot(ax32, scen.t_vec, scen.sar_inc_deg, 'r-', 'LineWidth', 2.0, 'DisplayName', 'SAR-1 incidence');
scatter(ax32, task.t_collect_s, task.inc_req_deg, 80, 'r', 'filled', 'MarkerEdgeColor', 'k', ...
    'DisplayName', sprintf('Collect (%.1f° | slew %.1f°)', task.inc_req_deg, task.slew_angle_deg));
yline(ax32, tc.sar_task.inc_min_deg, 'g--', 'HandleVisibility', 'off');
yline(ax32, tc.sar_task.inc_max_deg, 'g--', 'HandleVisibility', 'off');
grid(ax32, 'on'); xlim(ax32, [0, tc.sim.duration_s]); ylim(ax32, [10, 85]);
xlabel(ax32, 'Scenario Time (s)'); ylabel(ax32, 'Incidence Angle (deg)');
title(ax32, sprintf('SAR-1 Look Geometry (Squint = %.2f°)', task.squint_deg));
legend(ax32, 'Location', 'northeast', 'FontSize', 7.5);

% Panel 3c: Per-Burst TDOA/FDOA Error & EKF Error Convergence
ax33 = nexttile(tl3);
hold(ax33, 'on');
fix_err = [fixes.pos_err_m];
ekf_err = vecnorm(track.est_enu(:, 1:2) - track.true_enu, 2, 2).';
plot(ax33, [fixes.t_s], fix_err, 'bo-', 'LineWidth', 1.5, 'DisplayName', 'Single-burst fix err');
plot(ax33, track.t_s, ekf_err, 'g-s', 'LineWidth', 1.8, 'DisplayName', 'EKF filtered err');
plot(ax33, track.t_s, track.a95_m, 'r--', 'LineWidth', 1.3, 'DisplayName', 'EKF 95% semi-major');
grid(ax33, 'on');
xlabel(ax33, 'Burst Time (s)'); ylabel(ax33, 'Position Error / 95% Radius (m)');
title(ax33, sprintf('Fix Convergence (Mean SNR = %.1f dB)', mean(vertcat(meases.snr_dB), 'all')));
legend(ax33, 'Location', 'best', 'FontSize', 7.5);

sgtitle(tl3, 'T&C Window 3 — Operational Latency, Attitude Slew & Geolocation Performance', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  T&C WINDOW 4 — Cued Focused SAR Image (Cue Crosshair, Ship & Validation)
% =========================================================================
f4 = figure('Name', 'T&C Window 4 - Cued Focused SAR Image', ...
    'Color', 'w', 'Position', [90, 45, 1340, 500], 'Visible', fig_vis);
tl4 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

dyn_dB = sar_res.cfg.proc.dyn_range_dB;
bpa_dB = 20 * log10(abs(sar_res.I_bpa) / sar_res.bpa_info.peak + 1e-12);

% Panel 4a: Full Cued SAR Chip Centered on RF-Predicted Cue Crosshair (0,0)
ax41 = nexttile(tl4);
imagesc(ax41, sar_res.bpa_info.az_vec, sar_res.bpa_info.rg_vec, bpa_dB);
axis(ax41, 'xy'); axis(ax41, 'equal'); axis(ax41, 'tight');
colormap(ax41, gray); clim(ax41, [-dyn_dB, 0]);
hold(ax41, 'on');
% RF Cue Crosshair at (0, 0)
plot(ax41, 0, 0, 'c+', 'MarkerSize', 14, 'LineWidth', 2.0, 'DisplayName', 'RF Cue Center (0,0)');
% Project 95% ENU confidence ellipse into SAR (az, ground_rg) frame
e_enu = sar_res.error_ellipse.xy_pts;
e_az  = e_enu(:,1) * sar_res.orb.t_az_enu(1) + e_enu(:,2) * sar_res.orb.t_az_enu(2);
e_rg  = e_enu(:,1) * sar_res.orb.t_rg_enu(1) + e_enu(:,2) * sar_res.orb.t_rg_enu(2);
plot(ax41, e_az, e_rg, 'y--', 'LineWidth', 1.3, 'DisplayName', ...
    sprintf('95%% Cue Ellipse (a=%.0f m)', sar_res.error_ellipse.a_m));
% True physical hull position (dark ocean hole!)
plot(ax41, [sar_res.ship.hull_poly_sar(:,1); sar_res.ship.hull_poly_sar(1,1)], ...
           [sar_res.ship.hull_poly_sar(:,2); sar_res.ship.hull_poly_sar(1,2)], ...
           'c--', 'LineWidth', 1.2, 'DisplayName', 'True hull (dark scar)');
% Moving-target azimuth shift arrow (-R0 * vr / vg)
if isfield(sar_res, 'az_shift_theory_m') && abs(sar_res.az_shift_theory_m) > 1
    d_az0 = sar_res.cue_offset_sar_m(1);
    d_rg0 = sar_res.cue_offset_sar_m(2);
    quiver(ax41, d_az0, d_rg0, sar_res.az_shift_theory_m, 0, 0, ...
        'y', 'LineWidth', 2.0, 'MaxHeadSize', 0.25, ...
        'DisplayName', sprintf('Az shift %.0f m', sar_res.az_shift_theory_m));
end
scatter(ax41, sar_res.sar_peak_az_m, sar_res.sar_peak_rg_m, 65, 'ro', 'LineWidth', 1.8, ...
    'DisplayName', 'Displaced ship img');
xlim(ax41, [-sar_res.chip_half_m, sar_res.chip_half_m]);
ylim(ax41, [-sar_res.chip_half_m, sar_res.chip_half_m]);
xlabel(ax41, 'Azimuth from Cue (m)'); ylabel(ax41, 'Ground Range from Cue (m)');
if sar_res.capture_chip_hit
    hit_str = 'HIT (Chip & 10 km Swath)';
elseif sar_res.capture_swath_hit
    hit_str = 'HIT (10 km Swath)';
else
    hit_str = 'MISS';
end
title(ax41, sprintf('Cued Moving-Ship BPA — %s', hit_str));
legend(ax41, 'Location', 'best', 'FontSize', 6.5);

% Panel 4b: Zoomed Chip Around Displaced Moving-Ship Image
ax42 = nexttile(tl4);
imagesc(ax42, sar_res.bpa_info.az_vec, sar_res.bpa_info.rg_vec, bpa_dB);
axis(ax42, 'xy'); axis(ax42, 'equal');
colormap(ax42, gray); clim(ax42, [-dyn_dB, 0]);
hold(ax42, 'on');
if isfield(sar_res, 'az_shift_theory_m')
    plot(ax42, [sar_res.ship.hull_poly_sar(:,1); sar_res.ship.hull_poly_sar(1,1)] + sar_res.az_shift_theory_m, ...
               [sar_res.ship.hull_poly_sar(:,2); sar_res.ship.hull_poly_sar(1,2)], ...
               'r:', 'LineWidth', 1.3, 'DisplayName', 'Predicted shifted hull');
end
xlim(ax42, sar_res.sar_peak_az_m + [-110, 110]);
ylim(ax42, sar_res.sar_peak_rg_m + [-110, 110]);
xlabel(ax42, 'Azimuth from Cue (m)'); ylabel(ax42, 'Ground Range from Cue (m)');
if isfield(sar_res, 'sar_vs_theory_err_m')
    title(ax42, sprintf('Zoomed Moving Ship (vs Shift Theory = %.1f m)', sar_res.sar_vs_theory_err_m));
else
    title(ax42, sprintf('Zoomed Ship (Truth Err = %.1f m)', sar_res.sar_vs_truth_err_m));
end
legend(ax42, 'Location', 'southwest', 'FontSize', 7.2);

% Panel 4c: RDA Validation Centered on Displaced Ship
ax43 = nexttile(tl4);
rda_dB = 20 * log10(abs(sar_res.I_rda) / sar_res.rda_info.peak + 1e-12);
imagesc(ax43, sar_res.rda_info.az_axis_m, sar_res.rda_info.rg_ground_m, rda_dB);
axis(ax43, 'xy'); axis(ax43, 'equal');
colormap(ax43, gray); clim(ax43, [-dyn_dB, 0]);
cb = colorbar(ax43); cb.Label.String = 'Intensity (dB)';
xlim(ax43, sar_res.sar_peak_az_m + [-110, 110]);
ylim(ax43, sar_res.sar_peak_rg_m + [-110, 110]);
xlabel(ax43, 'Azimuth from Cue (m)'); ylabel(ax43, 'Ground Range from Cue (m)');
title(ax43, sprintf('RDA Validation (\\Deltaf_D=%.0f Hz, \\DeltaRCM=%.3f m)', ...
    sar_res.doppler_offset_hz, sar_res.rcm_residual_m));

sgtitle(tl4, sprintf('T&C Window 4 — Cued Moving-Ship SAR (%s | Az Shift = %.0f m | Total Offset = %.0f m)', ...
    task.sar_mode, sar_res.az_shift_theory_m, sar_res.sar_loc_err_m), ...
    'FontWeight', 'bold', 'FontSize', 12);

%% Save Figures
if tc.sim.save_figures
    exportgraphics(f1, fullfile(tc.sim.output_dir, 'tc_window1_constellation.png'), 'Resolution', 150);
    exportgraphics(f2, fullfile(tc.sim.output_dir, 'tc_window2_geolocation_ekf.png'), 'Resolution', 150);
    exportgraphics(f3, fullfile(tc.sim.output_dir, 'tc_window3_latency_geometry.png'), 'Resolution', 150);
    exportgraphics(f4, fullfile(tc.sim.output_dir, 'tc_window4_cued_sar_image.png'), 'Resolution', 150);
end

end

%% Helpers
function plot_interval(ax, t, mask, y_lvl, col)
    d = diff([0; mask(:); 0]);
    s_idx = find(d == 1);
    e_idx = find(d == -1) - 1;
    for i = 1:numel(s_idx)
        rectangle(ax, 'Position', [t(s_idx(i)), y_lvl - 0.25, max(t(e_idx(i))-t(s_idx(i)), 1), 0.50], ...
            'FaceColor', col, 'EdgeColor', 'k', 'LineWidth', 0.6, 'HandleVisibility', 'off');
    end
end

function en = lla_to_en_vec(lat_d, lon_d, lat0, lon0, cfg_wgs)
    Re = cfg_wgs.const.Re_eq;
    e2 = cfg_wgs.const.e2;
    sl = sind(lat0);
    M_rad = Re * (1 - e2) / (1 - e2 * sl^2)^1.5;
    N_rad = Re / sqrt(1 - e2 * sl^2);
    en = [ deg2rad(lon_d(:) - lon0) * N_rad * cosd(lat0), ...
           deg2rad(lat_d(:) - lat0) * M_rad ];
end
