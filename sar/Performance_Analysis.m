function metrics = Performance_Analysis(cfg, orb, ship, scene, I_bpa, bpa_info, I_rda, rda_info, ch, ocean_info, moco_info, mov_info)
%PERFORMANCE_ANALYSIS Comprehensive SAR image quality & operational realism report.

I_abs  = abs(I_bpa);
az_vec = bpa_info.az_vec;
rg_vec = bpa_info.rg_vec;
dx     = bpa_info.dx;

%% 1. Locate Point B (Radar Mast Tip) Peak in Focused BPA Image
pB_exp = scene.pts_sar_layover(ship.idx_B, 1:2);
search_r = 3.5;
az_mask = abs(az_vec - pB_exp(1)) <= search_r;
rg_mask = abs(rg_vec - pB_exp(2)) <= search_r;
sub_img = I_abs(rg_mask, az_mask);
sub_az  = az_vec(az_mask);
sub_rg  = rg_vec(rg_mask);

[peak_val, lin_idx] = max(sub_img(:));
[ir_s, ia_s] = ind2sub(size(sub_img), lin_idx);
peak_az = sub_az(ia_s);
peak_rg = sub_rg(ir_s);

[~, ir_peak] = min(abs(rg_vec - peak_rg));
[~, ia_peak] = min(abs(az_vec - peak_az));

metrics.peak_B_val   = peak_val;
metrics.peak_B_az    = peak_az;
metrics.peak_B_rg    = peak_rg;
metrics.exp_B_az     = pB_exp(1);
metrics.exp_B_rg     = pB_exp(2);
metrics.geoloc_err_m = hypot(peak_az - pB_exp(1), peak_rg - pB_exp(2));

%% 2. 1D IRF Cuts Through Mast Peak
win_m = 16.0;
rg_cut_mask = abs(rg_vec - peak_rg) <= win_m;
az_cut_mask = abs(az_vec - peak_az) <= win_m;

rg_x_raw = rg_vec(rg_cut_mask) - peak_rg;
rg_y_raw = I_abs(rg_cut_mask, ia_peak).';
az_x_raw = az_vec(az_cut_mask) - peak_az;
az_y_raw = I_abs(ir_peak, az_cut_mask);

os_cut = 16;
rg_x = linspace(rg_x_raw(1), rg_x_raw(end), numel(rg_x_raw)*os_cut);
rg_y = abs(interp1(rg_x_raw, rg_y_raw, rg_x, 'spline'));
az_x = linspace(az_x_raw(1), az_x_raw(end), numel(az_x_raw)*os_cut);
az_y = abs(interp1(az_x_raw, az_y_raw, az_x, 'spline'));

[irw_rg, pslr_rg, islr_rg, rg_dB] = measure_1d_irf(rg_x, rg_y);
[irw_az, pslr_az, islr_az, az_dB] = measure_1d_irf(az_x, az_y);

metrics.rg_cut_x     = rg_x;
metrics.rg_cut_dB    = rg_dB;
metrics.az_cut_x     = az_x;
metrics.az_cut_dB    = az_dB;
metrics.irw_rg_gnd_m = irw_rg;
metrics.irw_rg_slt_m = irw_rg * sind(orb.incidence_deg);
metrics.irw_az_m     = irw_az;
metrics.pslr_rg_dB   = pslr_rg;
metrics.pslr_az_dB   = pslr_az;
metrics.islr_rg_dB   = islr_rg;
metrics.islr_az_dB   = islr_az;

%% 3. Ship-to-Clutter Ratio (SCR) & Ocean ENL
[AZg, RGg] = meshgrid(az_vec, rg_vec);
lay_shift = -0.5 * cfg.ship.hull_height_m / tand(orb.incidence_deg);
in_ship_box = inpolygon(AZg, RGg, ...
    ship.hull_poly_sar(:, 1), ship.hull_poly_sar(:, 2) + lay_shift);
% Exclude an enlarged guard region around ship + mast layover for pure ocean ENL
in_bg = (abs(RGg) > 52) | (abs(AZg) > 78);
in_bg = in_bg & (abs(AZg) < 0.85*cfg.proc.img_extent_az/2) & ...
                (abs(RGg) < 0.85*cfg.proc.img_extent_rg/2);

P_ship_peak = max(I_abs(in_ship_box).^2);
P_ship_mean = mean(I_abs(in_ship_box).^2);
bg_pow      = I_abs(in_bg).^2;
P_bg_mean   = mean(bg_pow);

metrics.SCR_dB      = 10 * log10(P_ship_peak / max(P_bg_mean, 1e-18));
metrics.mean_SCR_dB = 10 * log10(P_ship_mean / max(P_bg_mean, 1e-18));
metrics.bg_floor_dB = 10 * log10(P_bg_mean / max(bpa_info.peak^2, 1e-18));
metrics.sea_enl     = (mean(bg_pow)^2) / max(var(bg_pow), 1e-18);

%% 4. RDA Peak Localization Error
if ~isempty(I_rda)
    I_rda_abs = abs(I_rda);
    az_m = abs(rda_info.az_axis_m - pB_exp(1)) <= search_r;
    rg_m = abs(rda_info.rg_ground_m - pB_exp(2)) <= search_r;
    sub_r = I_rda_abs(rg_m, az_m);
    if ~isempty(sub_r)
        [~, lidx] = max(sub_r(:));
        [rr, aa]  = ind2sub(size(sub_r), lidx);
        r_vec_sub = rda_info.rg_ground_m(rg_m);
        a_vec_sub = rda_info.az_axis_m(az_m);
        metrics.rda_err_m = hypot(a_vec_sub(aa) - pB_exp(1), r_vec_sub(rr) - pB_exp(2));
    else
        metrics.rda_err_m = NaN;
    end
else
    metrics.rda_err_m = NaN;
end

%% 5. Print Comprehensive Report
fprintf('\n=====================================================================\n');
fprintf('  OPERATIONALLY REALISTIC SATELLITE SAR — PERFORMANCE SUMMARY\n');
fprintf('=====================================================================\n');
fprintf('  Orbit mode                : %s LEO (h = %.1f km, i = %.2f deg)\n', ...
    cfg.sim.orbit_mode, cfg.orbit.altitude_m/1e3, orb.incl_actual_deg);
fprintf('  Slant range R0 / inc      : %.3f km / %.2f deg (look %.2f deg)\n', ...
    orb.R0/1e3, orb.incidence_deg, orb.look_angle_deg);
fprintf('  Doppler centroid / BW     : %.1f Hz / %.1f Hz (PRF = %.0f Hz)\n', ...
    orb.doppler_centroid_Hz, orb.B_doppler, cfg.radar.PRF);
fprintf('  Synthetic aperture / RCM  : %.3f s (%.2f km) | max RCM = %.2f m\n', ...
    orb.T_syn, orb.L_syn/1e3, orb.RCM_max_m);
fprintf('---------------------------------------------------------------------\n');
fprintf('  [A] RCS Model             : enabled=%d | pol=%s | aspect=%.1f\n', ...
    cfg.rcs.enabled, upper(cfg.rcs.polarization), cfg.rcs.aspect_strength);
fprintf('      Mean nominal RCS      : Hull %.1f | Bridge %.1f | Mast %.1f dBsm\n', ...
    10*log10(cfg.rcs.sigma0.hull), 10*log10(cfg.rcs.sigma0.bridge), ...
    10*log10(2.1*cfg.rcs.sigma0.mast));
fprintf('  [B] Ocean Clutter         : K-dist (nu=%.1f) | swell=%.0f m | sea ENL=%.2f\n', ...
    cfg.ocean.k_shape_nu, cfg.ocean.swell_wavelength_m, metrics.sea_enl);
fprintf('  [C] Antenna Pattern       : %s taper | pointing jitter=%.3f deg\n', ...
    cfg.radar.antenna_taper, cfg.radar.pointing_jitter_deg);
fprintf('  [D] Channel & Receiver    : atmos %.1f dB | IF BW %.0f MHz | %d-bit ADC\n', ...
    ch.atmos_loss_dB, cfg.rx.if_bw_hz/1e6, ch.adc_bits);
fprintf('      Timing jit / LO noise : %.2f ns / %.2f deg | SQNR = %.1f dB (clip %.3f%%)\n', ...
    ch.timing_rms_ns, ch.phase_noise_deg, ch.sqnr_dB, ch.clip_pct);
fprintf('      Link budget (1 m^2)   : raw %.1f dB + proc %.1f dB = %.1f dB\n', ...
    ch.SNR_raw_1m2_dB, ch.G_rg_dB + ch.G_az_dB, ch.SNR_img_1m2_dB);
if ~isempty(moco_info)
    fprintf('  [E] Motion Err & PGA MoCo : RMS %.1f deg (%.2f rad) -> %.1f deg (%.2f rad)\n', ...
        moco_info.rms_before_deg, moco_info.rms_before_rad, ...
        moco_info.rms_after_deg, moco_info.rms_after_rad);
end
if ~isempty(mov_info)
    fprintf('  [F] Ship Motion Demo      : %.1f m/s (%.1f kn) | roll +/-%.1f deg\n', ...
        cfg.ship_motion.surge_mps, cfg.ship_motion.surge_mps*1.94384, cfg.ship_motion.roll_amp_deg);
    fprintf('      Azimuth displacement  : theory %.1f m | measured %.1f m\n', ...
        mov_info.az_shift_theory_m, mov_info.az_shift_meas_m);
end
fprintf('---------------------------------------------------------------------\n');
fprintf('  Slant-range resolution    : theory %.2f m | measured %.2f m (%s)\n', ...
    cfg.radar.delta_R_slant, metrics.irw_rg_slt_m, cfg.proc.range_window);
fprintf('  Ground-range resolution   : theory %.2f m | measured %.2f m\n', ...
    cfg.radar.delta_R_gnd, metrics.irw_rg_gnd_m);
fprintf('  Azimuth resolution        : theory %.2f m | measured %.2f m (%s)\n', ...
    orb.delta_x_az_theory, metrics.irw_az_m, cfg.proc.azimuth_window);
fprintf('  Range  PSLR / ISLR        : %.2f dB / %.2f dB\n', metrics.pslr_rg_dB, metrics.islr_rg_dB);
fprintf('  Azimuth PSLR / ISLR       : %.2f dB / %.2f dB\n', metrics.pslr_az_dB, metrics.islr_az_dB);
fprintf('  Mast (Pt B) geoloc err    : %.2f m (BPA) | %.2f m (RDA)\n', ...
    metrics.geoloc_err_m, metrics.rda_err_m);
fprintf('  Ship-to-Clutter Ratio     : %.2f dB (peak) | %.2f dB (mean)\n', ...
    metrics.SCR_dB, metrics.mean_SCR_dB);
fprintf('  Background floor          : %.2f dB rel. peak  |  grid %.2f m\n', ...
    metrics.bg_floor_dB, dx);
fprintf('=====================================================================\n\n');

end

%% Local Helper: 1D IRF Metrics (IRW, PSLR, ISLR)
function [irw_m, pslr_dB, islr_dB, y_dB] = measure_1d_irf(x, y)
    ctr_mask = abs(x) <= 2.5;
    if any(ctr_mask)
        ctr_idx = find(ctr_mask);
        [pk, rel_i] = max(y(ctr_idx));
        ipk = ctr_idx(rel_i);
    else
        [pk, ipk] = max(y);
    end
    y_norm = y / max(pk, 1e-12);
    y_dB   = 20 * log10(y_norm + 1e-12);

    lvl = -3.0;
    left_idx  = find(y_dB(1:ipk) <= lvl, 1, 'last');
    right_off = find(y_dB(ipk:end) <= lvl, 1, 'first');
    if ~isempty(left_idx) && ~isempty(right_off) && right_off > 1
        right_idx = ipk + right_off - 1;
        x_l = x(left_idx) + (lvl - y_dB(left_idx)) * (x(left_idx+1) - x(left_idx)) / ...
            (y_dB(left_idx+1) - y_dB(left_idx) + 1e-12);
        x_r = x(right_idx-1) + (lvl - y_dB(right_idx-1)) * (x(right_idx) - x(right_idx-1)) / ...
            (y_dB(right_idx) - y_dB(right_idx-1) + 1e-12);
        irw_m = abs(x_r - x_l);
    else
        irw_m = NaN;
    end

    dy = diff(y_norm);
    l_min = find(dy(1:max(ipk-1,1)) < 0, 1, 'last');
    r_min = find(dy(ipk:end) > 0, 1, 'first');
    if isempty(l_min), l_min = max(1, ipk - round(numel(x)*0.12)); end
    if isempty(r_min), r_min = min(numel(x), ipk + round(numel(x)*0.12)); else, r_min = ipk + r_min - 1; end

    sl_mask = (abs(x - x(ipk)) <= 7.0);
    sl_mask(l_min:r_min) = false;
    if any(sl_mask)
        pslr_dB = max(y_dB(sl_mask));
        E_main  = sum(y_norm(l_min:r_min).^2);
        E_side  = sum(y_norm(sl_mask).^2);
        islr_dB = 10 * log10(max(E_side, 1e-12) / max(E_main, 1e-12));
    else
        pslr_dB = NaN;
        islr_dB = NaN;
    end
end
