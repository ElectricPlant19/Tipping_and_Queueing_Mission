function viewer_out = TC_Live_Viewer(tc, scen, fixes, meases, track, pred, task, sar_res, spoof_alert, opts)
%TC_LIVE_VIEWER Real-time dark-theme 3D Mission Control Viewer for the
%   4-satellite Tip-and-Cue (T&C) maritime surveillance simulation.
%
%   Animates the entire mission chronologically from t = 0 to post-collect:
%     1. 3D Curved-Earth Regional Viewer: RF-1/2/3 triangular formation,
%        trailing SAR-1, moving vessel, live RF intercept beams, animated
%        ISL cue pulse, and slewing 3D SAR radar beam cone.
%     2. Live Tactical Map: true vessel track, spoofed AIS track (w/ alert),
%        per-burst TDOA/FDOA fixes, shrinking EKF track, lead-ahead target,
%        and 95% confidence ellipse.
%     3. Live Progressive SAR Imaging Panel: genuine pulse-by-pulse coherent
%        Back-Projection aperture accumulation showing the ship focusing out
%        of raw sea-swell clutter in real time.
%
%   Exports:
%     - Animated GIF (results_tc/tip_and_cue_live.gif)
%     - Keyframe PNGs for visual inspection (live_phase_*.png)

if nargin < 10, opts = struct(); end
if ~isfield(opts, 'save_video'), opts.save_video = true; end
if ~isfield(opts, 'save_gif'),   opts.save_gif   = true; end
if ~isfield(opts, 'save_keys'),  opts.save_keys  = true; end
if ~isfield(opts, 'fps'),        opts.fps        = 12; end
if ~isfield(opts, 'dt_anim_s'),  opts.dt_anim_s  = 4.0; end

out_dir = tc.sim.output_dir;
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% 1. Pre-compute Genuine Progressive BPA Aperture Frames (Single Pass!)
fprintf('   Pre-computing progressive SAR aperture snapshots...\n');
t_sar0 = tic;
n_snap = 10;
[sar_snaps, snap_fracs] = compute_progressive_bpa(sar_res, n_snap);
fprintf('   Done: %d real coherent BPA aperture frames (%.2f s)\n', n_snap, toc(t_sar0));

%% 2. Convert 3D Geometry to Local Scene-Centered ENU Coordinates [km]
% Origin at RF-pass ship position so regional 3D Earth cap looks crisp!
[~, i_rf_ctr] = min(abs(scen.t_vec - tc.constell.rf_pass_time_s));
lat_org = scen.ship_lat(i_rf_ctr);
lon_org = scen.ship_lon(i_rf_ctr);
cfg_wgs = scen.cfg_wgs;

rf_enu_km  = zeros(scen.N_t, 3, 3);
for k = 1:3
    rf_enu_km(:, :, k) = Coordinate_Transform('ecef2enu', scen.rf_pos_ecef(:, :, k), ...
        lat_org, lon_org, 0.0, cfg_wgs) / 1e3;
end
sar_enu_km  = Coordinate_Transform('ecef2enu', scen.sar_pos_ecef, ...
    lat_org, lon_org, 0.0, cfg_wgs) / 1e3;
ship_enu_km = Coordinate_Transform('ecef2enu', scen.ship_pos_ecef, ...
    lat_org, lon_org, 0.0, cfg_wgs) / 1e3;
pred_enu_km = Coordinate_Transform('ecef2enu', pred.pos_ecef, ...
    lat_org, lon_org, 0.0, cfg_wgs) / 1e3;

% Build curved WGS-84 regional ocean surface patch [km] centered at (0,0)
Re_km = tc.const.Re / 1e3;
[Xg, Yg] = meshgrid(linspace(-950, 950, 50), linspace(-1300, 1300, 60));
Zg = sqrt(max(Re_km^2 - Xg.^2 - Yg.^2, 0)) - Re_km;

% Tactical 2D helper centered at EKF origin
lat0_e = track.lat0_ref; lon0_e = track.lon0_ref;
sh_tac  = lla_to_en_vec(scen.ship_lat, scen.ship_lon, lat0_e, lon0_e, cfg_wgs);
ais_tac = lla_to_en_vec(scen.ais_lat,  scen.ais_lon,  lat0_e, lon0_e, cfg_wgs);

%% 3. Build Dark-Theme Mission Control Figure
% NOTE: MATLAB R2026b uses a Java-free desktop, so check batch mode instead of usejava('jvm').
fig_vis = 'on';
if strcmpi(getenv('MATLAB_BATCH_MODE'), '1') || batchStartupOptionUsed
    fig_vis = 'off';
end

bg_dark  = [0.05 0.07 0.11];
ax_dark  = [0.07 0.10 0.16];
fg_light = [0.90 0.94 0.98];
grid_col = [0.22 0.28 0.38];

f = figure('Name', 'Tip-and-Cue Live 3D Mission Control', ...
    'Color', bg_dark, 'Position', [40, 40, 1440, 820], 'Visible', fig_vis);

% Top HUD Status Banner
h_banner = annotation(f, 'textbox', [0.015, 0.935, 0.97, 0.052], ...
    'String', 'INIT...', 'Color', [0.35 0.90 1.0], ...
    'BackgroundColor', [0.08 0.12 0.20], 'EdgeColor', [0.20 0.45 0.65], ...
    'LineWidth', 1.2, 'FontSize', 12, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
    'Interpreter', 'none');

% Bottom Telemetry Strip
h_telem = annotation(f, 'textbox', [0.015, 0.010, 0.97, 0.042], ...
    'String', '', 'Color', [0.82 0.88 0.95], ...
    'BackgroundColor', [0.08 0.11 0.17], 'EdgeColor', [0.20 0.28 0.40], ...
    'FontSize', 9.5, 'FontName', 'Consolas', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
    'Interpreter', 'none');

%% Panel A (Left Hero): 3D Curved-Earth Constellation Viewer
ax3 = axes('Parent', f, 'Position', [0.03, 0.095, 0.52, 0.81], ...
    'Color', bg_dark, 'XColor', fg_light, 'YColor', fg_light, 'ZColor', fg_light, ...
    'GridColor', grid_col, 'GridAlpha', 0.35);
hold(ax3, 'on'); grid(ax3, 'on');

% Curved ocean globe cap
surf(ax3, Xg, Yg, Zg, 'FaceColor', [0.06 0.18 0.36], ...
    'EdgeColor', [0.12 0.30 0.52], 'EdgeAlpha', 0.32, 'FaceAlpha', 0.96, ...
    'HandleVisibility', 'off');
% Subtle reference range ring around target
th_r = linspace(0, 2*pi, 80);
plot3(ax3, 180*cos(th_r), 180*sin(th_r), zeros(size(th_r)) + 0.5, ...
    'Color', [0.20 0.55 0.70], 'LineStyle', ':', 'LineWidth', 0.9, 'HandleVisibility', 'off');

% Full future tracks (faint background guides)
rf_cols = {[0.20 0.72 1.00], [0.15 0.92 0.78], [0.35 0.95 0.45]};
for k = 1:3
    plot3(ax3, rf_enu_km(:,1,k), rf_enu_km(:,2,k), rf_enu_km(:,3,k), ...
        'Color', rf_cols{k}*0.45, 'LineStyle', ':', 'LineWidth', 0.9, 'HandleVisibility', 'off');
end
plot3(ax3, sar_enu_km(:,1), sar_enu_km(:,2), sar_enu_km(:,3), ...
    'Color', [0.55 0.18 0.20], 'LineStyle', ':', 'LineWidth', 1.1, 'HandleVisibility', 'off');

% Animated trail handles & markers
h_rf_tr  = gobjects(1, 3);
h_rf_pt  = gobjects(1, 3);
h_rf_ray = gobjects(1, 3);
h_rf_lbl = gobjects(1, 3);
for k = 1:3
    h_rf_tr(k)  = plot3(ax3, NaN, NaN, NaN, 'Color', rf_cols{k}, 'LineWidth', 2.0, ...
        'DisplayName', sprintf('RF-%d', k));
    h_rf_pt(k)  = scatter3(ax3, NaN, NaN, NaN, 95, rf_cols{k}, 'filled', ...
        'MarkerEdgeColor', 'w', 'LineWidth', 0.8, 'HandleVisibility', 'off');
    h_rf_ray(k) = plot3(ax3, NaN, NaN, NaN, 'Color', [1.0 0.92 0.25], ...
        'LineWidth', 1.8, 'LineStyle', '--', 'HandleVisibility', 'off');
    h_rf_lbl(k) = text(ax3, NaN, NaN, NaN, sprintf(' RF-%d', k), ...
        'Color', rf_cols{k}, 'FontWeight', 'bold', 'FontSize', 8.5);
end

% Trailing SAR-1 satellite & label
h_sar_tr  = plot3(ax3, NaN, NaN, NaN, 'Color', [1.0 0.28 0.28], 'LineWidth', 2.4, ...
    'DisplayName', 'SAR-1 (Trailing)');
h_sar_pt  = scatter3(ax3, NaN, NaN, NaN, 120, [1.0 0.28 0.28], 's', 'filled', ...
    'MarkerEdgeColor', 'w', 'LineWidth', 1.0, 'HandleVisibility', 'off');
h_sar_lbl = text(ax3, NaN, NaN, NaN, ' SAR-1', 'Color', [1.0 0.45 0.45], ...
    'FontWeight', 'bold', 'FontSize', 9);

% Triangle formation wireframe connecting RF-1, RF-2, RF-3
h_tri = plot3(ax3, NaN, NaN, NaN, 'Color', [0.45 0.85 1.0], 'LineWidth', 1.0, ...
    'LineStyle', '-', 'HandleVisibility', 'off');

% ISL Cue Link + animated cue pulse dot
h_isl   = plot3(ax3, NaN, NaN, NaN, 'Color', [0.85 0.35 1.0], 'LineWidth', 1.8, ...
    'LineStyle', '-.', 'DisplayName', 'ISL Link');
h_pulse = scatter3(ax3, NaN, NaN, NaN, 110, [1.0 0.4 1.0], 'filled', ...
    'MarkerEdgeColor', 'w', 'HandleVisibility', 'off');

% Moving Vessel + predicted target marker
h_ship_tr = plot3(ax3, NaN, NaN, NaN, 'Color', [1.0 0.65 0.15], 'LineWidth', 2.2, ...
    'HandleVisibility', 'off');
h_ship_pt = scatter3(ax3, NaN, NaN, NaN, 95, [1.0 0.62 0.10], 'd', 'filled', ...
    'MarkerEdgeColor', 'w', 'DisplayName', 'Vessel (Truth)');
h_pred_pt = scatter3(ax3, pred_enu_km(1), pred_enu_km(2), 1.5, 90, 'c', 'x', ...
    'LineWidth', 2.2, 'Visible', 'off', 'DisplayName', 'RF Cue Target');

% 3D SAR Beam Cone (polygon + center boresight line)
h_cone = patch(ax3, 'Vertices', zeros(5,3), 'Faces', [1 2 3; 1 3 4; 1 4 5; 1 5 2], ...
    'FaceColor', [0.15 0.90 1.0], 'FaceAlpha', 0.22, ...
    'EdgeColor', [0.35 0.95 1.0], 'EdgeAlpha', 0.55, 'LineWidth', 1.0, ...
    'Visible', 'off', 'DisplayName', 'SAR Beam');
h_beam_line = plot3(ax3, NaN, NaN, NaN, 'Color', [0.2 0.95 1.0], 'LineWidth', 2.0, ...
    'HandleVisibility', 'off');
h_fp_ring = plot3(ax3, NaN, NaN, NaN, 'Color', [0.2 1.0 0.9], 'LineWidth', 1.8, ...
    'HandleVisibility', 'off');

axis(ax3, 'equal');
xlim(ax3, [-700, 350]); ylim(ax3, [-950, 850]); zlim(ax3, [-60, 620]);
view(ax3, -44, 24);
xlabel(ax3, 'East (km)'); ylabel(ax3, 'North (km)'); zlabel(ax3, 'Altitude (km)');
title(ax3, '3D LEO Tip-and-Cue Theater (Interactive)', 'Color', fg_light, 'FontSize', 11, 'FontWeight', 'bold');
lg3 = legend(ax3, 'Location', 'southoutside', 'NumColumns', 3, 'TextColor', fg_light, ...
    'Color', [0.08 0.11 0.17], 'EdgeColor', grid_col, 'FontSize', 7.5);
lg3.Box = 'on';

%% Panel B (Top Right): Live Tactical Geolocation Map & EKF
ax_map = axes('Parent', f, 'Position', [0.60, 0.52, 0.37, 0.365], ...
    'Color', ax_dark, 'XColor', fg_light, 'YColor', fg_light, ...
    'GridColor', grid_col, 'GridAlpha', 0.45);
hold(ax_map, 'on'); grid(ax_map, 'on');

plot(ax_map, sh_tac(:,1), sh_tac(:,2), 'Color', [0.55 0.62 0.72], 'LineStyle', ':', ...
    'LineWidth', 1.2, 'DisplayName', 'True path');
h_map_ship = scatter(ax_map, NaN, NaN, 75, [1.0 0.62 0.10], 'd', 'filled', ...
    'MarkerEdgeColor', 'w', 'DisplayName', 'Vessel');
h_map_ais  = scatter(ax_map, NaN, NaN, 65, [1.0 0.25 0.90], '^', 'filled', ...
    'MarkerEdgeColor', 'w', 'Visible', 'off', 'DisplayName', 'Spoofed AIS');
h_map_fix  = plot(ax_map, NaN, NaN, 'o', 'Color', [0.25 0.80 1.0], 'MarkerSize', 6, ...
    'LineWidth', 1.4, 'DisplayName', 'TDOA/FDOA fixes');
h_map_ekf  = plot(ax_map, NaN, NaN, '-', 'Color', [0.25 0.98 0.45], 'LineWidth', 2.0, ...
    'DisplayName', 'EKF track');
h_map_ell  = fill(ax_map, NaN, NaN, [1.0 0.30 0.35], 'FaceAlpha', 0.22, ...
    'EdgeColor', [1.0 0.40 0.40], 'LineWidth', 1.5, 'DisplayName', '95% ellipse');
h_map_pred = scatter(ax_map, NaN, NaN, 95, 'c', 'x', 'LineWidth', 2.2, ...
    'DisplayName', 'SAR cue');

% Keep clean zoomed view around vessel pass & EKF predicted target
all_mx = [track.fix_enu(:,1); pred.ellipse_95.xy_abs(:,1); sh_tac(1:min(end,300),1)];
all_my = [track.fix_enu(:,2); pred.ellipse_95.xy_abs(:,2); sh_tac(1:min(end,300),2)];
xlim(ax_map, [min(all_mx)-260, max(all_mx)+260]);
ylim(ax_map, [min(all_my)-260, max(all_my)+260]);
axis(ax_map, 'equal');
xlabel(ax_map, 'East (m)', 'FontSize', 9); ylabel(ax_map, 'North (m)', 'FontSize', 9);
h_map_title = title(ax_map, 'Live Tactical Map — RF Geolocation & EKF', ...
    'Color', fg_light, 'FontSize', 10.5, 'FontWeight', 'bold');
legend(ax_map, 'Location', 'northwest', 'TextColor', fg_light, ...
    'Color', [0.08 0.11 0.17], 'EdgeColor', grid_col, 'FontSize', 7.0, 'NumColumns', 2);

%% Panel C (Bottom Right): Live Progressive SAR Image Formation
ax_sar = axes('Parent', f, 'Position', [0.60, 0.095, 0.37, 0.355], ...
    'Color', [0.03 0.04 0.07], 'XColor', fg_light, 'YColor', fg_light);
dyn_dB = sar_res.cfg.proc.dyn_range_dB;
init_img = -dyn_dB * ones(size(sar_res.I_bpa));
h_sar_img = imagesc(ax_sar, sar_res.bpa_info.az_vec, sar_res.bpa_info.rg_vec, init_img);
axis(ax_sar, 'xy'); axis(ax_sar, 'equal'); axis(ax_sar, 'tight');
set(ax_sar, 'XColor', fg_light, 'YColor', fg_light, 'GridColor', grid_col);
colormap(ax_sar, gray); clim(ax_sar, [-dyn_dB, 0]);
cb_s = colorbar(ax_sar); cb_s.Color = fg_light; cb_s.Label.String = 'dB';
hold(ax_sar, 'on');

% Cue crosshair, red cue-error vector, and detected ship ring (shown on HIT)
h_cue_x = plot(ax_sar, 0, 0, 'c+', 'MarkerSize', 15, 'LineWidth', 2.0, 'Visible', 'off');
h_cue_v = plot(ax_sar, [0, sar_res.sar_peak_az_m], [0, sar_res.sar_peak_rg_m], 'r-', ...
    'LineWidth', 1.6, 'Visible', 'off');
h_cue_o = scatter(ax_sar, sar_res.sar_peak_az_m, sar_res.sar_peak_rg_m, 70, 'ro', ...
    'LineWidth', 1.8, 'Visible', 'off');
h_hull  = plot(ax_sar, [sar_res.ship.hull_poly_sar(:,1); sar_res.ship.hull_poly_sar(1,1)], ...
                       [sar_res.ship.hull_poly_sar(:,2); sar_res.ship.hull_poly_sar(1,2)], ...
                       'c--', 'LineWidth', 1.1, 'Visible', 'off');
h_sar_msg = text(ax_sar, 0, 0, 'STANDBY — AWAITING RF CUE', ...
    'Color', [0.45 0.70 0.85], 'FontSize', 11, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center');

xlabel(ax_sar, 'Azimuth from Cue (m)', 'FontSize', 9);
ylabel(ax_sar, 'Ground Range from Cue (m)', 'FontSize', 9);
h_sar_title = title(ax_sar, 'SAR-1 Live Processor — STANDBY', ...
    'Color', fg_light, 'FontSize', 10.5, 'FontWeight', 'bold');

%% 4. Timeline Key Events & Video/GIF Writers
t_burst_all = [fixes.t_s];
t_rf_start  = t_burst_all(1);
t_rf_end    = task.t_now_s;
t_isl_start = t_rf_end + task.t_rf_fix_s;
t_isl_end   = t_isl_start + task.t_isl_s + task.t_tasking_s;
t_slew_end  = task.t_ready_s;
t_col_ctr   = task.t_collect_s;
t_col_half  = max(8.0, 2.5);
t_col_start = t_col_ctr - 14.0;
t_col_end   = t_col_ctr + 4.0;
t_sim_end   = min(scen.t_vec(end), t_col_end + 26.0);

% Build compact smooth frame timeline (~75–90 frames total)
t_frames = unique([ ...
    0:12:(t_rf_start - 4), ...
    t_rf_start:6:(t_rf_end + 2), ...
    (t_rf_end + 3):2.5:(t_slew_end + 4), ...
    (t_slew_end + 6):4:(t_col_start - 2), ...
    linspace(t_col_start, t_col_end, n_snap), ...
    (t_col_end + 4):6:t_sim_end ]);

% Optional MP4 & GIF setup
gif_path = fullfile(out_dir, 'tip_and_cue_live.gif');
mp4_path = fullfile(out_dir, 'tip_and_cue_live.mp4');
vw = [];
if opts.save_video
    try
        vw = VideoWriter(mp4_path, 'MPEG-4');
        vw.FrameRate = opts.fps;
        vw.Quality   = 92;
        open(vw);
    catch
        vw = [];
    end
end

% Save 4 iconic phase snapshots for quick visual inspection
key_targets = struct( ...
    'name', {'live_phase1_rf_detect.png', 'live_phase2_isl_slew.png', ...
             'live_phase3_sar_imaging.png', 'live_phase4_hit_verified.png'}, ...
    'time', {t_rf_end, 0.5*(t_isl_start + t_slew_end), ...
             0.5*(t_col_start + t_col_end), t_col_end + 10}, ...
    'done', {false, false, false, false});

%% 5. Real-Time Animation Loop
gif_started = false;
fprintf('   Animating %d live mission frames...\n', numel(t_frames));

for fi = 1:numel(t_frames)
    t_now = t_frames(fi);
    [~, idx] = min(abs(scen.t_vec - t_now));

    % Update 3D satellite trails & current markers
    trail_i = max(1, idx - 110):idx;
    for k = 1:3
        set(h_rf_tr(k), 'XData', rf_enu_km(trail_i,1,k), 'YData', rf_enu_km(trail_i,2,k), 'ZData', rf_enu_km(trail_i,3,k));
        pk = rf_enu_km(idx, :, k);
        set(h_rf_pt(k), 'XData', pk(1), 'YData', pk(2), 'ZData', pk(3));
        set(h_rf_lbl(k), 'Position', pk + [18, 12, 18]);
    end
    set(h_tri, 'XData', [rf_enu_km(idx,1,1), rf_enu_km(idx,1,2), rf_enu_km(idx,1,3), rf_enu_km(idx,1,1)], ...
               'YData', [rf_enu_km(idx,2,1), rf_enu_km(idx,2,2), rf_enu_km(idx,2,3), rf_enu_km(idx,2,1)], ...
               'ZData', [rf_enu_km(idx,3,1), rf_enu_km(idx,3,2), rf_enu_km(idx,3,3), rf_enu_km(idx,3,1)]);

    p_sar = sar_enu_km(idx, :);
    set(h_sar_tr, 'XData', sar_enu_km(trail_i,1), 'YData', sar_enu_km(trail_i,2), 'ZData', sar_enu_km(trail_i,3));
    set(h_sar_pt, 'XData', p_sar(1), 'YData', p_sar(2), 'ZData', p_sar(3));
    set(h_sar_lbl, 'Position', p_sar + [18, -15, 22]);

    % Vessel motion
    p_sh = ship_enu_km(idx, :);
    set(h_ship_tr, 'XData', ship_enu_km(1:idx,1), 'YData', ship_enu_km(1:idx,2), 'ZData', ship_enu_km(1:idx,3) + 1.5);
    set(h_ship_pt, 'XData', p_sh(1), 'YData', p_sh(2), 'ZData', p_sh(3) + 2.0);
    set(h_map_ship, 'XData', sh_tac(idx,1), 'YData', sh_tac(idx,2));

    % Always draw faint ISL line when visible
    p_rf1 = rf_enu_km(idx, :, 1);
    if scen.isl_status(idx)
        set(h_isl, 'XData', [p_rf1(1), p_sar(1)], 'YData', [p_rf1(2), p_sar(2)], 'ZData', [p_rf1(3), p_sar(3)]);
    else
        set(h_isl, 'XData', NaN, 'YData', NaN, 'ZData', NaN);
    end

    % RF Intercept Rays (flash during burst collection window)
    n_cap = sum(t_burst_all <= t_now);
    rf_active = (t_now >= t_rf_start) && (t_now <= t_rf_end + 1.5);
    for k = 1:3
        if rf_active
            pk = rf_enu_km(idx, :, k);
            set(h_rf_ray(k), 'XData', [p_sh(1), pk(1)], 'YData', [p_sh(2), pk(2)], 'ZData', [p_sh(3), pk(3)]);
        else
            set(h_rf_ray(k), 'XData', NaN, 'YData', NaN, 'ZData', NaN);
        end
    end

    % Update Tactical Map (fixes, EKF track, spoof alert, lead-ahead ellipse)
    if n_cap >= 1
        set(h_map_fix, 'XData', track.fix_enu(1:n_cap,1), 'YData', track.fix_enu(1:n_cap,2));
        set(h_map_ekf, 'XData', track.est_enu(1:n_cap,1), 'YData', track.est_enu(1:n_cap,2));
        % Show latest single-burst ellipse before lead-ahead cue
        if t_now < t_rf_end
            ec = fixes(n_cap).ellipse_95.xy_pts + track.fix_enu(n_cap, :);
            set(h_map_ell, 'XData', ec(:,1), 'YData', ec(:,2), ...
                'FaceColor', [0.2 0.75 1.0], 'EdgeColor', [0.35 0.90 1.0]);
        else
            ep = pred.ellipse_95.xy_abs;
            set(h_map_ell, 'XData', ep(:,1), 'YData', ep(:,2), ...
                'FaceColor', [1.0 0.30 0.35], 'EdgeColor', [1.0 0.42 0.42]);
            set(h_map_pred, 'XData', pred.enu_m(1), 'YData', pred.enu_m(2));
            set(h_pred_pt, 'Visible', 'on');
        end
        if spoof_alert.detected && n_cap >= 2
            set(h_map_ais, 'Visible', 'on', 'XData', ais_tac(idx,1), 'YData', ais_tac(idx,2));
        end
    end

    % Determine Mission Phase, Animated ISL Pulse, 3D SAR Slew Cone & Live SAR Image
    slew_frac = 0.0;
    sar_gnd_target = [p_sar(1), p_sar(2), 0]; % Default = NADIR
    pulse_vis = false;
    cone_vis  = false;
    cone_col  = [0.15 0.90 1.0];

    if t_now < t_rf_start
        phase_str = 'PHASE 1/6 : SEARCH — RF CONSTELLATION SCANNING';
        phase_col = [0.35 0.80 1.0];
        set(h_sar_msg, 'String', 'STANDBY — AWAITING RF CUE', 'Visible', 'on');

    elseif t_now <= t_rf_end
        phase_str = sprintf('PHASE 2/6 : RF DETECTION — %d/%d AIS BURSTS INTERCEPTED', n_cap, numel(fixes));
        phase_col = [1.0 0.90 0.25];
        if spoof_alert.detected && n_cap >= 2
            phase_str = sprintf('PHASE 2/6 : [ALERT] AIS SPOOF DETECTED (%.1f km OFFSET!) — %d/%d BURSTS', ...
                spoof_alert.offset_km, n_cap, numel(fixes));
            phase_col = [1.0 0.35 0.85];
            set(h_map_title, 'String', sprintf('SPOOF ALERT (%.1f km!) — EKF Tracking True Emitter', ...
                spoof_alert.offset_km), 'Color', [1.0 0.45 0.90]);
        end
        set(h_sar_msg, 'String', sprintf('RF FIX IN PROGRESS (%d/%d)', n_cap, numel(fixes)), 'Visible', 'on');

    elseif t_now <= t_isl_end
        phase_str = 'PHASE 3/6 : ISL TIP-AND-CUE RELAY  (RF-1  -->  SAR-1)';
        phase_col = [0.85 0.45 1.0];
        pulse_vis = true;
        pf = min(max((t_now - t_rf_end) / max(t_isl_end - t_rf_end, 1), 0), 1);
        p_mid = (1 - pf) * p_rf1 + pf * p_sar;
        set(h_pulse, 'XData', p_mid(1), 'YData', p_mid(2), 'ZData', p_mid(3));
        set(h_sar_msg, 'String', 'RECEIVING ISL CUE PACKET...', 'Visible', 'on');
        set(h_sar_title, 'String', 'SAR-1 Live Processor — CUE RECEIVED', 'Color', [0.85 0.55 1.0]);

    elseif t_now <= t_slew_end
        slew_frac = min(max((t_now - t_isl_end) / max(t_slew_end - t_isl_end, 1), 0), 1);
        phase_str = sprintf('PHASE 4/6 : ATTITUDE SLEWING SAR-1 (%.1f° / %.1f°)', ...
            slew_frac * task.slew_angle_deg, task.slew_angle_deg);
        phase_col = [1.0 0.65 0.20];
        cone_vis  = true;
        cone_col  = [1.0 0.65 0.20];
        sar_gnd_target = (1 - slew_frac) * [p_sar(1), p_sar(2), 0] + slew_frac * [pred_enu_km(1), pred_enu_km(2), 0];
        set(h_sar_msg, 'String', sprintf('SLEWING: %.1f° -> %.1f°', ...
            slew_frac*task.slew_angle_deg, task.slew_angle_deg), 'Color', [1.0 0.72 0.28], 'Visible', 'on');
        set(h_sar_title, 'String', sprintf('SAR-1 Slewing (%.0f%% complete)', 100*slew_frac), 'Color', [1.0 0.72 0.28]);

    elseif t_now < t_col_start
        phase_str = sprintf('PHASE 4/6 : ON TARGET — HOLDING ATTITUDE (COLLECT IN %.0f s)', t_col_start - t_now);
        phase_col = [0.35 0.95 0.85];
        cone_vis  = true;
        sar_gnd_target = [pred_enu_km(1), pred_enu_km(2), 0];
        set(h_sar_msg, 'String', sprintf('LOCKED ON CUE — T-%.0f s', t_col_start - t_now), ...
            'Color', [0.35 0.95 0.85], 'Visible', 'on');

    elseif t_now <= t_col_end
        ap_frac = min(max((t_now - t_col_start) / max(t_col_end - t_col_start, 1), 0), 1);
        [~, s_idx] = min(abs(snap_fracs - ap_frac));
        set(h_sar_img, 'CData', sar_snaps{s_idx});
        set(h_sar_msg, 'Visible', 'off');
        set(h_cue_x, 'Visible', 'on');
        cone_vis = true;
        cone_col = [0.15 0.95 1.0];
        sar_gnd_target = [pred_enu_km(1), pred_enu_km(2), 0];
        phase_str = sprintf('PHASE 5/6 : SAR-1 IMAGING — SYNTHETIC APERTURE %.0f%% (BPA FOCUSING)', ...
            100 * snap_fracs(s_idx));
        phase_col = [0.20 0.95 1.0];
        set(h_sar_title, 'String', sprintf('LIVE SAR FOCUSING — Aperture %.0f%% (%d pulses)', ...
            100*snap_fracs(s_idx), round(snap_fracs(s_idx)*sar_res.orb.M)), 'Color', [0.25 0.95 1.0]);

    else
        set(h_sar_img, 'CData', sar_snaps{end});
        set(h_sar_msg, 'Visible', 'off');
        set(h_cue_x, 'Visible', 'on');
        set(h_cue_v, 'Visible', 'on');
        set(h_cue_o, 'Visible', 'on');
        set(h_hull,  'Visible', 'on');
        cone_vis = true;
        cone_col = [0.20 1.0 0.45];
        sar_gnd_target = [pred_enu_km(1), pred_enu_km(2), 0];
        phase_str = sprintf('PHASE 6/6 : MISSION SUCCESS — TARGET CAPTURED (HIT | Cue Err = %.1f m)', ...
            sar_res.sar_loc_err_m);
        phase_col = [0.25 1.0 0.48];
        set(h_sar_title, 'String', sprintf('CAPTURED — HIT! (Cue Err = %.1f m | Truth Err = %.1f m)', ...
            sar_res.sar_loc_err_m, sar_res.sar_vs_truth_err_m), 'Color', [0.30 1.0 0.50]);
    end

    if ~pulse_vis
        set(h_pulse, 'XData', NaN, 'YData', NaN, 'ZData', NaN);
    end

    % Update 3D SAR Beam Cone Geometry
    if cone_vis
        fp_r = 45.0;  % Visual beam footprint radius [km] (scaled for clarity)
        c_pts = [ sar_gnd_target + [ fp_r,  fp_r, 0]; ...
                  sar_gnd_target + [-fp_r,  fp_r, 0]; ...
                  sar_gnd_target + [-fp_r, -fp_r, 0]; ...
                  sar_gnd_target + [ fp_r, -fp_r, 0] ];
        set(h_cone, 'Vertices', [p_sar; c_pts], 'FaceColor', cone_col, 'EdgeColor', cone_col, 'Visible', 'on');
        set(h_beam_line, 'XData', [p_sar(1), sar_gnd_target(1)], ...
                         'YData', [p_sar(2), sar_gnd_target(2)], ...
                         'ZData', [p_sar(3), sar_gnd_target(3)], 'Color', cone_col);
        set(h_fp_ring, 'XData', sar_gnd_target(1) + fp_r*cos(th_r), ...
                       'YData', sar_gnd_target(2) + fp_r*sin(th_r), ...
                       'ZData', zeros(size(th_r)) + 1.5, 'Color', cone_col);
    else
        set(h_cone, 'Visible', 'off');
        set(h_beam_line, 'XData', NaN, 'YData', NaN, 'ZData', NaN);
        set(h_fp_ring, 'XData', NaN, 'YData', NaN, 'ZData', NaN);
    end

    % Update HUD Banner & Bottom Telemetry Strip
    set(h_banner, 'String', sprintf('  T+%05.1f s   |   %s', t_now, phase_str), ...
        'Color', phase_col, 'EdgeColor', phase_col * 0.75);
    set(h_telem, 'String', sprintf( ...
        '  RF-Sat Baselines: %.0f/%.0f/%.0f km  |  Bursts: %d/%d  |  EKF: %.1f kn @ %.0f°  |  95%% Ell: %.0fx%.0f m  |  SAR: %s (%.1f° inc)  |  Margin: +%.1f s', ...
        scen.baselines_km(1), scen.baselines_km(2), scen.baselines_km(3), ...
        n_cap, numel(fixes), pred.speed_kn, pred.course_deg, ...
        pred.ellipse_95.a_m, pred.ellipse_95.b_m, ...
        task.sar_mode, task.inc_req_deg, task.margin_s));

    if strcmpi(fig_vis, 'on')
        drawnow;
        pause(0.06);
    else
        drawnow limitrate;
    end

    % Capture frame only when exporting video / GIF
    if ~isempty(vw) || opts.save_gif
        if strcmpi(fig_vis, 'off')
            fr_rgb = print(f, '-RGBImage', '-r96');
        else
            fr = getframe(f);
            fr_rgb = frame2im(fr);
        end
        if ~isempty(vw)
            [hh_f, ww_f, ~] = size(fr_rgb);
            hh_e = hh_f - mod(hh_f, 2); ww_e = ww_f - mod(ww_f, 2);
            writeVideo(vw, fr_rgb(1:hh_e, 1:ww_e, :));
        end
        if opts.save_gif
            [im_ind, cm] = rgb2ind(fr_rgb, 256);
            delay_s = 1 / opts.fps;
            if fi == numel(t_frames), delay_s = 2.0; end
            if ~gif_started
                imwrite(im_ind, cm, gif_path, 'gif', 'LoopCount', Inf, 'DelayTime', delay_s);
                gif_started = true;
            else
                imwrite(im_ind, cm, gif_path, 'gif', 'WriteMode', 'append', 'DelayTime', delay_s);
            end
        end
    end

    % Export keyframe PNGs at iconic phases
    if opts.save_keys
        for ki = 1:numel(key_targets)
            if ~key_targets(ki).done && t_now >= key_targets(ki).time
                exportgraphics(f, fullfile(out_dir, key_targets(ki).name), 'Resolution', 130, ...
                    'BackgroundColor', bg_dark);
                key_targets(ki).done = true;
            end
        end
    end
end

if ~isempty(vw)
    close(vw);
    fprintf('   Saved MP4 video: %s\n', mp4_path);
end
if opts.save_gif
    fprintf('   Saved animated GIF: %s\n', gif_path);
end

viewer_out.figure   = f;
viewer_out.gif_path = gif_path;
viewer_out.mp4_path = mp4_path;
viewer_out.n_frames = numel(t_frames);

end

%% Helper: Single-Pass Progressive Coherent Back-Projection Aperture Snapshots
function [snaps, fracs] = compute_progressive_bpa(sar_res, n_snap)
    cfg   = sar_res.cfg;
    orb   = sar_res.orb;
    wf    = sar_res.wf;
    scene = sar_res.scene;
    s_rc  = sar_res.s_rc;

    lambda = cfg.radar.lambda;
    R0     = orb.R0;
    M      = orb.M;
    os     = cfg.proc.rc_interp_os;

    Nr    = wf.Nr;
    Nr_os = Nr * os;
    S_rc  = fft(ifftshift(s_rc, 1), Nr, 1);
    S_os  = complex(zeros(Nr_os, M));
    hh    = floor(Nr / 2);
    hl    = Nr - hh;
    S_os(1:hl, :) = S_rc(1:hl, :);
    S_os(Nr_os - hh + 1:Nr_os, :) = S_rc(Nr - hh + 1:Nr, :);
    s_rc_os = fftshift(ifft(S_os, Nr_os, 1), 1) * os;

    dr_os      = wf.range_bin_m / os;
    center_idx = Nr_os / 2 + 1;
    w_az       = hamming(M).';
    w_az       = w_az / sum(w_az);

    az_vec = sar_res.bpa_info.az_vec;
    rg_vec = sar_res.bpa_info.rg_vec;
    N_az   = numel(az_vec);
    N_rg   = numel(rg_vec);
    [AZg, RGg] = meshgrid(az_vec, rg_vec);
    N_pix  = N_rg * N_az;
    pts_enu  = [AZg(:), RGg(:), zeros(N_pix, 1)] * scene.B_sar2enu.';
    pts_ecef = Coordinate_Transform('enu2ecef', pts_enu, ...
        cfg.scene.lat_deg, cfg.scene.lon_deg, cfg.scene.alt_m, cfg);
    px = pts_ecef(:,1); py = pts_ecef(:,2); pz = pts_ecef(:,3);

    img_vec = complex(zeros(N_pix, 1));
    k_carr  = 1j * 4 * pi / lambda;
    pos_sat = orb.pos_ecef;

    % Snapshot pulse indices (denser early so you see rapid emergence!)
    fracs = linspace(0.05, 1.0, n_snap);
    snap_m = unique(max(1, round(fracs * M)));
    fracs = snap_m / M;
    snaps = cell(1, numel(snap_m));
    next_s = 1;
    dyn_dB = cfg.proc.dyn_range_dB;

    for m = 1:M
        dx_m = pos_sat(m, 1) - px;
        dy_m = pos_sat(m, 2) - py;
        dz_m = pos_sat(m, 3) - pz;
        dR_m = sqrt(dx_m.*dx_m + dy_m.*dy_m + dz_m.*dz_m) - R0;

        fidx = center_idx + dR_m / dr_os;
        idx0 = floor(fidx);
        frac = fidx - idx0;
        valid = (idx0 >= 1) & (idx0 < Nr_os);
        idx_c = idx0; idx_c(~valid) = 1;
        col_m = s_rc_os(:, m);
        val   = (1 - frac) .* col_m(idx_c) + frac .* col_m(idx_c + 1);
        val(~valid) = 0;

        img_vec = img_vec + (w_az(m) * val) .* exp(k_carr * dR_m);

        if next_s <= numel(snap_m) && m == snap_m(next_s)
            I_cur = reshape(img_vec, N_rg, N_az);
            pk = max(abs(I_cur(:)));
            snaps{next_s} = 20 * log10(abs(I_cur) / max(pk, 1e-12) + 1e-12);
            % Keep dynamic range anchored near -dyn_dB..0
            snaps{next_s} = max(snaps{next_s}, -dyn_dB);
            next_s = next_s + 1;
        end
    end
end

%% Helper: LLA -> Local ENU [East, North] [m]
function en = lla_to_en_vec(lat_d, lon_d, lat0, lon0, cfg_wgs)
    Re = cfg_wgs.const.Re_eq;
    e2 = cfg_wgs.const.e2;
    sl = sind(lat0);
    M_rad = Re * (1 - e2) / (1 - e2 * sl^2)^1.5;
    N_rad = Re / sqrt(1 - e2 * sl^2);
    en = [ deg2rad(lon_d(:) - lon0) * N_rad * cosd(lat0), ...
           deg2rad(lat_d(:) - lat0) * M_rad ];
end
