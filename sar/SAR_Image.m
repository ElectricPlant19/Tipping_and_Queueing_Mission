function SAR_Image(cfg, orb, ship, scene, wf, D_raw, s_rc, S_rcmc, I_bpa, bpa_info, I_rda, rda_info, metrics, ocean_info, moco_res, mov_res, ch)
%SAR_IMAGE Generates the six visualization windows covering the full
%   end-to-end SAR pipeline plus operational realism demonstrations:
%     Window 1: Ground truth (3D ship model + K-dist ocean swell field)
%     Window 2: Satellite orbit & 3D broadside imaging geometry
%     Window 3: Raw echoes, range-compressed RCM & RCMC before/after
%     Window 4: Final focused SAR imagery (BPA, overlay, RDA, IRF cuts)
%     Window 5: Satellite motion errors & PGA autofocus comparison
%     Window 6: Moving ship comparison & RCS / Antenna / ADC diagnostics

if cfg.sim.save_figures && ~exist(cfg.sim.output_dir, 'dir')
    mkdir(cfg.sim.output_dir);
end

fig_vis = 'on';
if strcmpi(getenv('MATLAB_BATCH_MODE'), '1') || batchStartupOptionUsed
    fig_vis = 'off';
end

dyn_dB = cfg.proc.dyn_range_dB;

%% ========================================================================
%  WINDOW 1 — Ground Truth: Ship Point Targets & Ocean Swell Reflectivity
% =========================================================================
f1 = figure('Name', 'Window 1 - Ground Truth Ship Scene', ...
    'Color', 'w', 'Position', [40, 80, 1280, 560], 'Visible', fig_vis);
tl1 = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax1 = nexttile(tl1);
hold(ax1, 'on');
comp_colors = containers.Map( ...
    {'Hull', 'Bow', 'Stern', 'Superstructure', 'Bridge', 'Mast', 'Deck'}, ...
    {[0.10 0.35 0.78], [0.00 0.70 0.82], [0.05 0.16 0.45], ...
     [0.10 0.65 0.35], [0.95 0.52 0.06], [0.85 0.10 0.12], [0.55 0.28 0.75]});

for c_idx = 1:numel(ship.labels_unique)
    lbl  = ship.labels_unique(c_idx);
    mask = (ship.component == lbl);
    if any(mask)
        col = comp_colors(char(lbl));
        scatter3(ax1, ship.pts_body(mask, 1), ship.pts_body(mask, 2), ...
            ship.pts_body(mask, 3), 24, col, 'filled', 'DisplayName', char(lbl));
    end
end

key_idx = [ship.idx_A, ship.idx_B, ship.idx_C];
key_lbl = {'Point A (Stern)', 'Point B (Mast)', 'Point C (Bow)'};
key_off = {[-14, 8, 5], [0, 8, 4.5], [-4, -10, 5]};
for k = 1:3
    p = ship.pts_body(key_idx(k), :);
    scatter3(ax1, p(1), p(2), p(3), 85, 'r', 'filled', ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1.0, 'HandleVisibility', 'off');
    text(ax1, p(1) + key_off{k}(1), p(2) + key_off{k}(2), p(3) + key_off{k}(3), ...
        key_lbl{k}, 'FontWeight', 'bold', 'FontSize', 9, 'Color', [0.7 0 0], ...
        'BackgroundColor', [1 1 1 0.8], 'Margin', 2);
end

grid(ax1, 'on'); axis(ax1, 'equal');
xlim(ax1, [-cfg.ship.length_m*0.62, cfg.ship.length_m*0.62]);
ylim(ax1, [-cfg.ship.beam_m*1.2, cfg.ship.beam_m*1.2]);
zlim(ax1, [0, cfg.ship.mast_height_m * 1.32]);
view(ax1, -34, 24);
xlabel(ax1, 'Length X_{body} (m)'); ylabel(ax1, 'Beam Y_{body} (m)'); zlabel(ax1, 'Height Z (m)');
title(ax1, sprintf('3D Ship Point-Target Model (N = %d, Pol = %s)', ship.N, upper(cfg.rcs.polarization)));
legend(ax1, 'Location', 'northwest', 'FontSize', 8);

ax2 = nexttile(tl1);
if numel(ocean_info.reflectivity_map) > 1
    oc_dB = 20 * log10(ocean_info.reflectivity_map + 1e-6);
    imagesc(ax2, ocean_info.az_vec, ocean_info.rg_vec, oc_dB);
    axis(ax2, 'xy'); colormap(ax2, parula);
    c_hi = max(oc_dB(:)) + 3;
    clim(ax2, [c_hi - 28, c_hi]);
end
hold(ax2, 'on');
sig_dBsm = 10 * log10(ship.sigma0_m2);
scatter(ax2, ship.pts_sar(:, 1), ship.pts_sar(:, 2), 16, 'w', 'filled', ...
    'MarkerEdgeColor', 'k', 'LineWidth', 0.3, 'DisplayName', ...
    sprintf('Ship (%.0f–%.0f dBsm)', min(sig_dBsm), max(sig_dBsm)));
pB_true = ship.pts_sar(ship.idx_B, :);
pB_lay  = scene.pts_sar_layover(ship.idx_B, :);
plot(ax2, [pB_true(1), pB_lay(1)], [pB_true(2), pB_lay(2)], 'r--', 'LineWidth', 1.6, ...
    'DisplayName', sprintf('Mast layover (%.1f m)', norm(pB_lay(1:2) - pB_true(1:2))));
scatter(ax2, pB_lay(1), pB_lay(2), 70, 'rx', 'LineWidth', 2.0, 'HandleVisibility', 'off');
cb1 = colorbar(ax2); cb1.Label.String = 'Ocean Reflectivity Field (dB)';
axis(ax2, 'equal');
xlim(ax2, [-cfg.proc.img_extent_az/2, cfg.proc.img_extent_az/2]);
ylim(ax2, [-cfg.proc.img_extent_rg/2, cfg.proc.img_extent_rg/2]);
xlabel(ax2, 'Azimuth / Along-Track (m)');
ylabel(ax2, 'Ground Range (m)  [Near \leftarrow | \rightarrow Far]');
title(ax2, sprintf('K-Distributed Swell Ocean (\\nu = %.1f, \\lambda_s = %.0f m)', ...
    cfg.ocean.k_shape_nu, cfg.ocean.swell_wavelength_m));
legend(ax2, 'Location', 'southwest', 'FontSize', 8);

sgtitle(tl1, 'Window 1 — Ground Truth: Ship RCS Model & Continuous Ocean Swell Field', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  WINDOW 2 — Satellite Orbit & Radar Imaging Geometry
% =========================================================================
f2 = figure('Name', 'Window 2 - Satellite Orbit and Imaging Geometry', ...
    'Color', 'w', 'Position', [60, 70, 1280, 560], 'Visible', fig_vis);
tl2 = tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax21 = nexttile(tl2);
hold(ax21, 'on');
[sx, sy, sz] = sphere(48);
Re_km = cfg.const.Re_mean / 1e3;
surf(ax21, Re_km*sx, Re_km*sy, Re_km*sz, 'FaceColor', [0.80 0.88 0.96], ...
    'EdgeColor', [0.65 0.75 0.86], 'EdgeAlpha', 0.25, 'FaceAlpha', 0.90, 'DisplayName', 'Earth (WGS84)');
orb_km = orb.full_orbit_ecef / 1e3;
plot3(ax21, orb_km(:, 1), orb_km(:, 2), orb_km(:, 3), 'b-', 'LineWidth', 1.3, ...
    'DisplayName', sprintf('LEO Orbit (h = %.0f km, i = %.1f\\circ)', cfg.orbit.altitude_m/1e3, orb.incl_actual_deg));
ap_km = orb.pos_ecef / 1e3; mid_m = round(orb.M / 2);
plot3(ax21, ap_km(:, 1), ap_km(:, 2), ap_km(:, 3), 'r-', 'LineWidth', 3.2, 'DisplayName', 'Synthetic aperture arc');
scatter3(ax21, ap_km(mid_m, 1), ap_km(mid_m, 2), ap_km(mid_m, 3), 85, 'r', 'filled', ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'Satellite (\eta = 0)');
r0_km = orb.r0_ecef / 1e3;
scatter3(ax21, r0_km(1), r0_km(2), r0_km(3), 75, [0.95 0.55 0.05], 'filled', ...
    'MarkerEdgeColor', 'k', 'DisplayName', 'Ship scene center');
plot3(ax21, [ap_km(mid_m, 1), r0_km(1)], [ap_km(mid_m, 2), r0_km(2)], ...
    [ap_km(mid_m, 3), r0_km(3)], 'k--', 'LineWidth', 1.3, 'DisplayName', 'Radar boresight R_0');
axis(ax21, 'equal'); grid(ax21, 'on');
view(ax21, r0_km / norm(r0_km) + [0.4, -0.6, 0.3]);
xlabel(ax21, 'ECEF X (km)'); ylabel(ax21, 'ECEF Y (km)'); zlabel(ax21, 'ECEF Z (km)');
title(ax21, sprintf('3D Curved LEO Trajectory (%s mode)', cfg.sim.orbit_mode));
legend(ax21, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 7.5);

ax22 = nexttile(tl2);
hold(ax22, 'on');
B_enu2sar = scene.B_sar2enu.';
pos_sar_km = (orb.pos_enu * B_enu2sar.') / 1e3;
mid_s = pos_sar_km(mid_m, :);
th_fp = linspace(0, 2*pi, 80);
fp_az = (orb.W_az_footprint / 2e3) * cos(th_fp);
fp_rg = (orb.W_az_footprint / 2e3) * 0.55 * sin(th_fp);
fill3(ax22, fp_az, fp_rg, zeros(size(th_fp)), [0.85 0.93 0.85], ...
    'FaceAlpha', 0.45, 'EdgeColor', [0.2 0.55 0.25], 'LineWidth', 1.2, 'DisplayName', '3-dB Illumination footprint');
plot3(ax22, pos_sar_km(:, 1), pos_sar_km(:, 2), pos_sar_km(:, 3), 'b-', 'LineWidth', 2.8, ...
    'DisplayName', sprintf('Aperture track (L_{syn} = %.2f km)', orb.L_syn/1e3));
scatter3(ax22, mid_s(1), mid_s(2), mid_s(3), 90, 'r', 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', 'Satellite (\eta = 0)');
scatter3(ax22, 0, 0, 0, 90, [0.95 0.45 0.05], 'd', 'filled', 'MarkerEdgeColor', 'k', 'DisplayName', 'Ship scene center');
plot3(ax22, [mid_s(1), 0], [mid_s(2), 0], [mid_s(3), 0], 'r-', 'LineWidth', 1.8, ...
    'DisplayName', sprintf('Slant range R_0 = %.1f km', orb.R0/1e3));
plot3(ax22, [mid_s(1), mid_s(1)], [mid_s(2), mid_s(2)], [mid_s(3), 0], 'k:', 'LineWidth', 1.4, 'DisplayName', 'Nadir');
plot3(ax22, [mid_s(1), 0], [mid_s(2), 0], [0, 0], 'g-', 'LineWidth', 1.6, ...
    'DisplayName', sprintf('Ground range (\\theta_i = %.1f\\circ)', orb.incidence_deg));
quiver3(ax22, mid_s(1), mid_s(2), mid_s(3), 12, 0, 0, 'k', 'LineWidth', 1.8, 'MaxHeadSize', 0.6, 'DisplayName', 'Velocity v_s');
grid(ax22, 'on'); view(ax22, -40, 22);
xlabel(ax22, 'Azimuth (km)'); ylabel(ax22, 'Ground Range (km)'); zlabel(ax22, 'Altitude (km)');
title(ax22, sprintf('Broadside Stripmap Geometry (\\theta_l = %.1f\\circ, \\theta_i = %.1f\\circ)', ...
    orb.look_angle_deg, orb.incidence_deg));
legend(ax22, 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 7.5);

sgtitle(tl2, 'Window 2 — Satellite Orbit & Side-Looking SAR Imaging Geometry', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  WINDOW 3 — Raw Echo Matrix, Range-Compressed RCM, & RCMC Diagnostics
% =========================================================================
f3 = figure('Name', 'Window 3 - Raw and Range-Compressed SAR Data', ...
    'Color', 'w', 'Position', [80, 50, 1280, 740], 'Visible', fig_vis);
tl3 = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax31 = nexttile(tl3);
D_plot = real(D_raw) / max(abs(D_raw(:)));
imagesc(ax31, orb.eta * 1e3, wf.r_rel, D_plot);
axis(ax31, 'xy'); colormap(ax31, parula); clim(ax31, [-0.5, 0.5]); colorbar(ax31);
xlabel(ax31, 'Slow Time \eta (ms)'); ylabel(ax31, 'Relative Slant Range (m)');
title(ax31, sprintf('Raw Echoes D(t,\\eta) — Real (%d-bit ADC, SQNR = %.1f dB)', ch.adc_bits, ch.sqnr_dB));

ax32 = nexttile(tl3);
rc_dB = 20 * log10(abs(s_rc) / max(abs(s_rc(:))) + 1e-12);
imagesc(ax32, orb.eta * 1e3, wf.r_rel, rc_dB);
axis(ax32, 'xy'); colormap(ax32, parula); clim(ax32, [-dyn_dB, 0]); colorbar(ax32);
ylim(ax32, [-100, 100]);
xlabel(ax32, 'Slow Time \eta (ms)'); ylabel(ax32, 'Relative Slant Range (m)');
title(ax32, sprintf('Range-Compressed |s_{rc}(t,\\eta)| [dB]  (RCM \\approx %.2f m)', orb.RCM_max_m));

ax33 = nexttile(tl3);
S_rd_before = fftshift(fft(ifftshift(s_rc, 2), orb.M, 2), 2);
rd_b_dB = 20 * log10(abs(S_rd_before) / max(abs(S_rd_before(:))) + 1e-12);
f_eta_axis = ((-orb.M/2):(orb.M/2 - 1)) * (cfg.radar.PRF / orb.M);
imagesc(ax33, f_eta_axis / 1e3, wf.r_rel, rd_b_dB);
axis(ax33, 'xy'); colormap(ax33, parula); clim(ax33, [-dyn_dB, 0]); colorbar(ax33);
ylim(ax33, [-80, 80]); xlim(ax33, [-cfg.radar.PRF/2e3, cfg.radar.PRF/2e3]);
xlabel(ax33, 'Doppler Frequency f_\eta (kHz)'); ylabel(ax33, 'Relative Slant Range (m)');
title(ax33, 'Range-Doppler Domain — BEFORE RCMC (Curved)');

ax34 = nexttile(tl3);
rd_a_dB = 20 * log10(abs(S_rcmc) / max(abs(S_rcmc(:))) + 1e-12);
imagesc(ax34, f_eta_axis / 1e3, wf.r_rel, rd_a_dB);
axis(ax34, 'xy'); colormap(ax34, parula); clim(ax34, [-dyn_dB, 0]); colorbar(ax34);
ylim(ax34, [-80, 80]); xlim(ax34, [-cfg.radar.PRF/2e3, cfg.radar.PRF/2e3]);
xlabel(ax34, 'Doppler Frequency f_\eta (kHz)'); ylabel(ax34, 'Relative Slant Range (m)');
title(ax34, 'Range-Doppler Domain — AFTER RCMC (Straightened)');

sgtitle(tl3, 'Window 3 — Raw Echoes (w/ Ocean Clutter & ADC), Range Compression & RCMC', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  WINDOW 4 — Final Focused SAR Image & Quality Analysis
% =========================================================================
f4 = figure('Name', 'Window 4 - Final Focused SAR Image', ...
    'Color', 'w', 'Position', [100, 45, 1300, 760], 'Visible', fig_vis);
tl4 = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax41 = nexttile(tl4);
bpa_dB = 20 * log10(abs(I_bpa) / bpa_info.peak + 1e-12);
imagesc(ax41, bpa_info.az_vec, bpa_info.rg_vec, bpa_dB);
axis(ax41, 'xy'); axis(ax41, 'equal'); axis(ax41, 'tight');
colormap(ax41, gray); clim(ax41, [-dyn_dB, 0]);
cb41 = colorbar(ax41); cb41.Label.String = 'Normalized Intensity (dB)';
xlabel(ax41, 'Azimuth (m)'); ylabel(ax41, 'Ground Range (m)');
title(ax41, sprintf('Focused SAR Image — BPA (SCR = %.1f dB, Pol = %s)', ...
    metrics.SCR_dB, upper(cfg.rcs.polarization)));

ax42 = nexttile(tl4);
imagesc(ax42, bpa_info.az_vec, bpa_info.rg_vec, bpa_dB);
axis(ax42, 'xy'); axis(ax42, 'equal'); axis(ax42, 'tight');
colormap(ax42, gray); clim(ax42, [-dyn_dB, 0]);
hold(ax42, 'on');
plot(ax42, [ship.hull_poly_sar(:, 1); ship.hull_poly_sar(1, 1)], ...
           [ship.hull_poly_sar(:, 2); ship.hull_poly_sar(1, 2)], ...
           'c--', 'LineWidth', 1.2, 'DisplayName', 'Hull waterline (z = 0)');
pB_l = scene.pts_sar_layover(ship.idx_B, :);
pA_l = scene.pts_sar_layover(ship.idx_A, :);
pC_l = scene.pts_sar_layover(ship.idx_C, :);
scatter(ax42, [pA_l(1), pB_l(1), pC_l(1)], [pA_l(2), pB_l(2), pC_l(2)], ...
    55, 'ro', 'LineWidth', 1.5, 'DisplayName', 'Expected Pt A/B/C (w/ layover)');
text(ax42, pB_l(1) + 5, pB_l(2) - 5, 'B (Mast)', 'Color', 'r', 'FontWeight', 'bold', 'FontSize', 8);
text(ax42, pC_l(1) + 5, pC_l(2) + 3, 'C (Bow)',  'Color', 'r', 'FontWeight', 'bold', 'FontSize', 8);
text(ax42, pA_l(1) - 36, pA_l(2) + 5, 'A (Stern)', 'Color', 'r', 'FontWeight', 'bold', 'FontSize', 8);
xlabel(ax42, 'Azimuth (m)'); ylabel(ax42, 'Ground Range (m)');
title(ax42, 'BPA + Waterline & Layover Keypoints');
legend(ax42, 'Location', 'southwest', 'FontSize', 7.5);

ax43 = nexttile(tl4);
if ~isempty(I_rda)
    rda_dB = 20 * log10(abs(I_rda) / rda_info.peak + 1e-12);
    imagesc(ax43, rda_info.az_axis_m, rda_info.rg_ground_m, rda_dB);
    axis(ax43, 'xy'); axis(ax43, 'equal');
    xlim(ax43, [-cfg.proc.img_extent_az/2, cfg.proc.img_extent_az/2]);
    ylim(ax43, [-cfg.proc.img_extent_rg/2, cfg.proc.img_extent_rg/2]);
    colormap(ax43, gray); clim(ax43, [-dyn_dB, 0]);
    cb43 = colorbar(ax43); cb43.Label.String = 'Normalized Intensity (dB)';
    xlabel(ax43, 'Azimuth (m)'); ylabel(ax43, 'Ground Range (m)');
    title(ax43, 'Focused SAR Image — RDA (Range-Doppler + RCMC)');
end

ax44 = nexttile(tl4);
hold(ax44, 'on');
plot(ax44, metrics.rg_cut_x, metrics.rg_cut_dB, 'b-', 'LineWidth', 1.6, ...
    'DisplayName', sprintf('Ground Range (IRW = %.2f m, PSLR = %.1f dB)', ...
    metrics.irw_rg_gnd_m, metrics.pslr_rg_dB));
plot(ax44, metrics.az_cut_x, metrics.az_cut_dB, 'r-', 'LineWidth', 1.6, ...
    'DisplayName', sprintf('Azimuth (IRW = %.2f m, PSLR = %.1f dB)', ...
    metrics.irw_az_m, metrics.pslr_az_dB));
yline(ax44, -3, 'k--', 'LineWidth', 0.9, 'DisplayName', '-3 dB threshold');
xlim(ax44, [-12, 12]); ylim(ax44, [-38, 2]); grid(ax44, 'on');
xlabel(ax44, 'Offset from Mast Peak (m)'); ylabel(ax44, 'Normalized Amplitude (dB)');
title(ax44, 'Point B (Radar Mast) Impulse Response Profile');
legend(ax44, 'Location', 'south', 'FontSize', 7.5);

sgtitle(tl4, sprintf('Window 4 — Focused Realistic X-Band SAR Image (\\DeltaR = %.2f m, \\DeltaR_g = %.2f m, Sea ENL = %.2f)', ...
    cfg.radar.delta_R_slant, cfg.radar.delta_R_gnd, metrics.sea_enl), ...
    'FontWeight', 'bold', 'FontSize', 12);

%% ========================================================================
%  WINDOW 5 — Satellite Motion Errors & PGA Autofocus Compensation (Item E)
% =========================================================================
f5 = [];
if ~isempty(moco_res)
    f5 = figure('Name', 'Window 5 - Motion Errors and PGA Autofocus', ...
        'Color', 'w', 'Position', [120, 60, 1340, 480], 'Visible', fig_vis);
    tl5 = tiledlayout(1, 3, 'Padding', 'compact', 'TileSpacing', 'compact');

    ax51 = nexttile(tl5);
    u_dB = 20 * log10(abs(moco_res.I_uncomp) / max(abs(moco_res.I_uncomp(:))) + 1e-12);
    imagesc(ax51, bpa_info.az_vec, bpa_info.rg_vec, u_dB);
    axis(ax51, 'xy'); axis(ax51, 'equal'); axis(ax51, 'tight');
    colormap(ax51, gray); clim(ax51, [-dyn_dB, 0]);
    xlabel(ax51, 'Azimuth (m)'); ylabel(ax51, 'Ground Range (m)');
    title(ax51, sprintf('Uncompensated (RMS err = %.1f\\circ)', moco_res.info.rms_before_deg));

    ax52 = nexttile(tl5);
    c_dB = 20 * log10(abs(moco_res.I_comp) / max(abs(moco_res.I_comp(:))) + 1e-12);
    imagesc(ax52, bpa_info.az_vec, bpa_info.rg_vec, c_dB);
    axis(ax52, 'xy'); axis(ax52, 'equal'); axis(ax52, 'tight');
    colormap(ax52, gray); clim(ax52, [-dyn_dB, 0]);
    xlabel(ax52, 'Azimuth (m)'); ylabel(ax52, 'Ground Range (m)');
    title(ax52, sprintf('PGA Motion-Compensated (RMS = %.1f\\circ)', moco_res.info.rms_after_deg));

    ax53 = nexttile(tl5);
    hold(ax53, 'on');
    plot(ax53, orb.eta * 1e3, rad2deg(moco_res.info.phi_true_rad), 'b-', 'LineWidth', 2.0, ...
        'DisplayName', 'True LOS phase error');
    plot(ax53, orb.eta * 1e3, rad2deg(moco_res.info.phi_est_rad), 'r--', 'LineWidth', 1.6, ...
        'DisplayName', 'PGA estimated phase');
    plot(ax53, orb.eta * 1e3, rad2deg(moco_res.info.res_err_rad), 'k:', 'LineWidth', 1.3, ...
        'DisplayName', sprintf('Residual (%.1f\\circ RMS)', moco_res.info.rms_after_deg));
    grid(ax53, 'on');
    xlabel(ax53, 'Slow Time \eta (ms)'); ylabel(ax53, 'Two-Way Phase Error (deg)');
    title(ax53, sprintf('Orbital Motion Phase Error (%.2f m peak)', ...
        max(abs(orb.motion_err_los_m))));
    legend(ax53, 'Location', 'best', 'FontSize', 8);

    sgtitle(tl5, 'Window 5 — Satellite Trajectory Errors & Phase-Gradient Autofocus (PGA)', ...
        'FontWeight', 'bold', 'FontSize', 12);
end

%% ========================================================================
%  WINDOW 6 — Moving Ship (Item F) & Operational Realism Diagnostics
% =========================================================================
f6 = figure('Name', 'Window 6 - Ship Motion and Realism Diagnostics', ...
    'Color', 'w', 'Position', [130, 40, 1300, 760], 'Visible', fig_vis);
tl6 = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

% Panel 6a: Stationary vs Moving Ship Comparison
ax61 = nexttile(tl6);
if ~isempty(mov_res)
    m_dB = 20 * log10(abs(mov_res.I_moving) / max(abs(mov_res.I_moving(:))) + 1e-12);
    imagesc(ax61, bpa_info.az_vec, bpa_info.rg_vec, m_dB);
    axis(ax61, 'xy'); axis(ax61, 'equal'); axis(ax61, 'tight');
    colormap(ax61, gray); clim(ax61, [-dyn_dB, 0]);
    hold(ax61, 'on');
    % Stationary true hull outline
    plot(ax61, [ship.hull_poly_sar(:, 1); ship.hull_poly_sar(1, 1)], ...
               [ship.hull_poly_sar(:, 2); ship.hull_poly_sar(1, 2)], ...
               'c--', 'LineWidth', 1.2, 'DisplayName', 'True stationary hull');
    % Shifted hull outline predicted by -R0 * v_r / v_g
    plot(ax61, [ship.hull_poly_sar(:, 1); ship.hull_poly_sar(1, 1)] + mov_res.az_shift_theory_m, ...
               [ship.hull_poly_sar(:, 2); ship.hull_poly_sar(1, 2)], ...
               'r:', 'LineWidth', 1.4, 'DisplayName', ...
               sprintf('Predicted shift (%.1f m)', mov_res.az_shift_theory_m));
    quiver(ax61, 0, 0, mov_res.az_shift_theory_m, 0, 0, 'y', 'LineWidth', 2.0, ...
        'MaxHeadSize', 0.4, 'DisplayName', 'Displacement vector');
    xlabel(ax61, 'Azimuth (m)'); ylabel(ax61, 'Ground Range (m)');
    title(ax61, sprintf('Moving Ship (%.1f kn, roll \\pm%.1f\\circ) — Az Shift = %.1f m', ...
        cfg.ship_motion.surge_mps*1.94384, cfg.ship_motion.roll_amp_deg, mov_res.az_shift_meas_m));
    legend(ax61, 'Location', 'southwest', 'FontSize', 7.5);
else
    text(ax61, 0.5, 0.5, 'Ship motion demo disabled', 'HorizontalAlignment', 'center');
    axis(ax61, 'off');
end

% Panel 6b: Aspect-Dependent Canonical RCS Curves (Item A)
ax62 = nexttile(tl6);
ang_deg = linspace(-60, 60, 241);
cos_a   = cosd(ang_deg);
g_tri   = 0.72 + 0.28 * abs(cos_a).^0.5;
g_dih   = 0.42 + 0.85 * exp(-((1 - abs(cos_a))/0.28).^2);
g_plt   = 0.45 * max(abs(cos_a), 0.15).^1.2 + 0.55 * exp(-((1 - abs(cos_a))/0.16).^2) + 0.18;
g_cyl   = 0.78 + 0.22 * (1 - abs(cos_a)).^0.5;
hold(ax62, 'on');
plot(ax62, ang_deg, 10*log10(g_tri), 'r-', 'LineWidth', 1.8, 'DisplayName', 'Trihedral (Mast/Corners)');
plot(ax62, ang_deg, 10*log10(g_dih), 'b-', 'LineWidth', 1.8, 'DisplayName', 'Dihedral (Waterline/Bridge)');
plot(ax62, ang_deg, 10*log10(g_plt), 'g-', 'LineWidth', 1.8, 'DisplayName', 'Flat Plate (Hull/Deck)');
plot(ax62, ang_deg, 10*log10(g_cyl), 'm--', 'LineWidth', 1.5, 'DisplayName', 'Cylinder (Funnel/Cranes)');
grid(ax62, 'on'); xlim(ax62, [-60, 60]); ylim(ax62, [-8, 3]);
xlabel(ax62, 'Local Incidence Angle from Normal (deg)');
ylabel(ax62, 'Relative RCS Gain (dB)');
title(ax62, sprintf('Aspect-Dependent Canonical RCS Model (Pol = %s)', upper(cfg.rcs.polarization)));
legend(ax62, 'Location', 'south', 'FontSize', 7.5, 'NumColumns', 2);

% Panel 6c: Two-Way Antenna Azimuth Radiation Pattern (Item C)
ax63 = nexttile(tl6);
th_deg = linspace(-1.5, 1.5, 401);
u_arg  = (cfg.radar.La / cfg.radar.lambda) * sind(th_deg);
g_uni  = (sinc(u_arg)).^2;
g_cos  = (0.35 * sinc(u_arg) + 0.65 * 0.5 * (sinc(u_arg - 0.5) + sinc(u_arg + 0.5))) / (0.35 + 0.65 * sinc(0.5));
g_cos  = g_cos.^2;
hold(ax63, 'on');
plot(ax63, th_deg, 20*log10(abs(g_uni) + 1e-6), 'b--', 'LineWidth', 1.4, 'DisplayName', 'Uniform sinc^2 (2-way)');
plot(ax63, th_deg, 20*log10(abs(g_cos) + 1e-6), 'r-',  'LineWidth', 1.8, 'DisplayName', 'Cosine-pedestal taper (2-way)');
xline(ax63, -rad2deg(cfg.radar.theta_az_3dB)/2, 'k:', 'HandleVisibility', 'off');
xline(ax63,  rad2deg(cfg.radar.theta_az_3dB)/2, 'k:', 'DisplayName', '3-dB beamwidth');
grid(ax63, 'on'); xlim(ax63, [-1.5, 1.5]); ylim(ax63, [-45, 2]);
xlabel(ax63, 'Off-Boresight Azimuth Angle (deg)');
ylabel(ax63, 'Two-Way Relative Gain (dB)');
title(ax63, sprintf('Antenna Radiation Pattern (L_a = %.1f m, taper = %s)', ...
    cfg.radar.La, cfg.radar.antenna_taper));
legend(ax63, 'Location', 'south', 'FontSize', 7.5);

% Panel 6d: Ocean Clutter Intensity Histogram vs Rayleigh/K-dist + ADC Note (Items B & D)
ax64 = nexttile(tl6);
if numel(ocean_info.reflectivity_map) > 1
    % Exclude zeroed ship hull interior & cosine border taper for clean sea PDF
    oc_map = ocean_info.reflectivity_map;
    [nr_o, nc_o] = size(oc_map);
    r_trim = round(0.16*nr_o):round(0.84*nr_o);
    c_trim = round(0.16*nc_o):round(0.84*nc_o);
    oc_sub = oc_map(r_trim, c_trim);
    amp_vals = oc_sub(oc_sub > 1e-4);
    amp_n = amp_vals / mean(amp_vals);
    histogram(ax64, amp_n, 45, 'Normalization', 'pdf', ...
        'FaceColor', [0.22 0.52 0.78], 'EdgeColor', 'none', 'FaceAlpha', 0.75, ...
        'DisplayName', sprintf('Ocean clutter (ENL = %.2f)', metrics.sea_enl));
    hold(ax64, 'on');
    xx = linspace(0, 3.8, 200);
    % Rayleigh PDF with unit mean: p(x) = (pi/2) x exp(-pi x^2 / 4)
    pdf_ray = (pi / 2) * xx .* exp(-pi * xx.^2 / 4);
    plot(ax64, xx, pdf_ray, 'r-', 'LineWidth', 1.8, 'DisplayName', 'Pure Rayleigh ref.');
    grid(ax64, 'on'); xlim(ax64, [0, 3.8]);
    xlabel(ax64, 'Normalized Ocean Amplitude');
    ylabel(ax64, 'Probability Density');
    title(ax64, sprintf('Sea Clutter PDF (\\nu = %.1f K-dist)  |  %d-bit ADC SQNR = %.1f dB', ...
        cfg.ocean.k_shape_nu, ch.adc_bits, ch.sqnr_dB));
    legend(ax64, 'Location', 'northeast', 'FontSize', 7.5);
end

sgtitle(tl6, 'Window 6 — Moving Ship Kinematics & Operational Realism Diagnostics (A–F)', ...
    'FontWeight', 'bold', 'FontSize', 12);

%% Save Figures
if cfg.sim.save_figures
    exportgraphics(f1, fullfile(cfg.sim.output_dir, 'window1_ground_truth.png'), 'Resolution', 150);
    exportgraphics(f2, fullfile(cfg.sim.output_dir, 'window2_orbit_geometry.png'), 'Resolution', 150);
    exportgraphics(f3, fullfile(cfg.sim.output_dir, 'window3_raw_and_rcmc.png'), 'Resolution', 150);
    exportgraphics(f4, fullfile(cfg.sim.output_dir, 'window4_focused_sar_image.png'), 'Resolution', 150);
    if ~isempty(f5)
        exportgraphics(f5, fullfile(cfg.sim.output_dir, 'window5_motion_comp_pga.png'), 'Resolution', 150);
    end
    exportgraphics(f6, fullfile(cfg.sim.output_dir, 'window6_ship_motion_diagnostics.png'), 'Resolution', 150);
end

end
