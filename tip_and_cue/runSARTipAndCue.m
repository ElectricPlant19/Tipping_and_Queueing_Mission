function res = runSARTipAndCue(sarSatState, predictedTarget, errorEllipse, groundTruthShip, task, tc)
%RUNSARTIPANDCUE Wrapper integrating the Tip-and-Cue RF cue into the existing
%   SAR simulation pipeline WITH realistic per-pulse moving-ship kinematics.
%
%   Reproduces the physical maritime SAR moving-target azimuth shift:
%       delta_x_az = -R0 * (v_r / v_g)
%   and sea-state rotational smearing on every pulse during the aperture.

%% 1. Configure Existing SAR Pipeline Around Predicted Cue Coordinates
cfg = SAR_Config();
cfg.sim.rng_seed             = tc.sim.rng_seed;
cfg.sim.save_figures         = false;
cfg.sim.run_moco_demo        = false;
cfg.sim.run_ship_motion_demo = false;
cfg.moco.enable_motion_err   = false;

cfg.scene.lat_deg = predictedTarget.lat_deg;
cfg.scene.lon_deg = predictedTarget.lon_deg;
cfg.scene.alt_m   = 0.0;

cfg.orbit.altitude_m      = sarSatState.altitude_m;
cfg.orbit.inclination_deg = sarSatState.inclination_deg;
cfg.orbit.incidence_deg   = sarSatState.inc_deg;
cfg.orbit.look_side       = sarSatState.look_side;
cfg.orbit.pass_direction  = sarSatState.pass_direction;

%% 2. Propagate Local SAR Orbit Frame at Cue Center
orb = Orbit_Propagator(cfg);

%% 3. Inject Ground-Truth Ship Position & Velocity (Per-Pulse Moving Ship!)
d_enu = Coordinate_Transform('ecef2enu', groundTruthShip.pos_ecef, ...
    predictedTarget.lat_deg, predictedTarget.lon_deg, 0.0, cfg);
d_az  = dot(d_enu, orb.t_az_enu);
d_rg  = dot(d_enu, orb.t_rg_enu);

t_az_hdg = mod(atan2d(orb.t_az_enu(1), orb.t_az_enu(2)), 360.0);
% Ship heading CCW from +az axis in local SAR ground frame (az, ground_rg)
hdg_rel_az_deg = mod(t_az_hdg - groundTruthShip.course_deg, 360.0);
cfg.ship.heading_deg = hdg_rel_az_deg;
cfg.ship.center_az_m = d_az;
cfg.ship.center_rg_m = d_rg;

% ENABLE REAL PER-PULSE MOVING SHIP KINEMATICS (fixes frozen-ship assumption!)
cfg.ship_motion.enabled        = true;
cfg.ship_motion.surge_mps      = groundTruthShip.speed_mps;
cfg.ship_motion.sway_mps       = 0.0;
cfg.ship_motion.roll_amp_deg   = 0.8;       % Realistic calm-to-moderate North/Arabian sea
cfg.ship_motion.roll_period_s  = 7.5;
cfg.ship_motion.pitch_amp_deg  = 0.4;
cfg.ship_motion.pitch_period_s = 5.5;
cfg.ship_motion.yaw_amp_deg    = 0.2;
cfg.ship_motion.yaw_period_s   = 11.0;

% Compute exact theoretical moving-target azimuth shift: dx = -R0 * (v_r / v_g)
v_rg_mps     = groundTruthShip.speed_mps * sind(hdg_rel_az_deg);
v_az_mps     = groundTruthShip.speed_mps * cosd(hdg_rel_az_deg);
v_radial_mps = v_rg_mps * sind(orb.incidence_deg);
az_shift_theory_m = -orb.R0 * (v_radial_mps / orb.vg);
exp_img_az = d_az + az_shift_theory_m;
exp_img_rg = d_rg - 0.5 * cfg.ship.hull_height_m / tand(orb.incidence_deg);

%% 4. Dynamically Size Receive Swath, Ocean Field & High-Res Chip
% Include BOTH the RF cue crosshair (0,0), true hull (d_az, d_rg), AND the
% azimuth-displaced moving-ship image (exp_img_az, exp_img_rg)!
max_abs_az = max([abs(d_az), abs(exp_img_az)]) + cfg.ship.length_m * 0.8 + 80;
max_abs_rg = max([abs(d_rg), abs(exp_img_rg)]) + cfg.ship.length_m * 0.8 + 80;
chip_half_az = min(max(tc.sar_task.chip_min_m / 2, max_abs_az), 1200.0);
chip_half_rg = min(max(tc.sar_task.chip_min_m / 2, max_abs_rg), 1200.0);
chip_half    = max(chip_half_az, chip_half_rg);

cfg.proc.img_extent_az = 2 * chip_half;
cfg.proc.img_extent_rg = 2 * chip_half;
if cfg.proc.img_extent_az > 900
    cfg.proc.pixel_size_m = 2.5;
elseif cfg.proc.img_extent_az > 500
    cfg.proc.pixel_size_m = 1.8;
else
    cfg.proc.pixel_size_m = 1.0;
end

cfg.rx.swath_slant_m        = max(380.0, 2.2 * chip_half * sind(orb.incidence_deg) + 140.0);
cfg.ocean.field_extent_az_m = cfg.proc.img_extent_az + 60.0;
cfg.ocean.field_extent_rg_m = cfg.proc.img_extent_rg + 60.0;

%% 5. Execute Existing End-to-End SAR Simulation Pipeline (Per-Pulse Motion!)
ship  = Ship_Generator(cfg);
scene = Scene_Reflectivity(cfg, orb, ship);
wf    = LFM_Generator(cfg, orb);

[D_clutter, ocean_info] = Ocean_Clutter_Model(cfg, orb, wf, ship);
[D_ship, echo_info]     = Echo_Generator(cfg, orb, wf, ship, false);
[D_raw, ch]             = Channel_Model(cfg, orb, wf, D_ship + D_clutter);

[s_rc, ~]           = Range_Compression(D_raw, wf);
[I_bpa, bpa_info]   = Back_Projection(s_rc, cfg, orb, wf, scene);
[S_rcmc, rcmc_info] = RCMC(s_rc, cfg, orb, wf);
[I_rda, rda_info]   = Azimuth_Compression(S_rcmc, cfg, orb, wf, rcmc_info);

%% 6. Evaluate Tip-and-Cue Mission Success Metrics (Accounting for Ship Motion!)
cue_err_true_m  = hypot(d_az, d_rg);        % RF prediction vs TRUE ship
app_err_total_m = hypot(exp_img_az, exp_img_rg); % Displaced image vs RF cue

% Operational swath hit MUST check the DISPLACED (apparent) ship image!
capture_swath_hit = (app_err_total_m <= task.swath_width_m / 2) && (cue_err_true_m <= task.swath_width_m / 2);
% Local high-res chip hit
capture_chip_hit  = (abs(exp_img_az) <= chip_half - 20) && (abs(exp_img_rg) <= chip_half - 20);

% Detect ship peak centroid in the focused BPA image (search around expected
% displaced region so ocean speckle far away cannot hijack the centroid)
I_pow = abs(I_bpa).^2;
[AZg, RGg] = meshgrid(bpa_info.az_vec, bpa_info.rg_vec);
roi   = (abs(AZg - exp_img_az) <= 130) & (abs(RGg - exp_img_rg) <= 110);
I_roi = I_pow .* double(roi);
thr   = 0.18 * max(I_roi(:));
mask  = I_roi >= thr;
w_sum = sum(I_roi(mask));
peak_az = sum(AZg(mask) .* I_roi(mask)) / max(w_sum, 1e-12);
peak_rg = sum(RGg(mask) .* I_roi(mask)) / max(w_sum, 1e-12);

sar_loc_err_m       = hypot(peak_az, peak_rg);              % Imaged ship vs RF cue (0,0)
sar_vs_truth_err_m  = hypot(peak_az - d_az, peak_rg - d_rg);% Imaged ship vs physical hull
sar_vs_theory_err_m = hypot(peak_az - exp_img_az, peak_rg - exp_img_rg); % Residual vs theory shift!
az_shift_meas_m     = peak_az - d_az;

%% 7. SAR Processing Validation (Pointing + Radial Velocity Doppler Offset)
doppler_offset_hz = -2 * orb.veff^2 * (d_az / orb.vg) / (cfg.radar.lambda * orb.R0) ...
                    - 2 * v_radial_mps / cfg.radar.lambda;
d_r_slant = d_rg * sind(orb.incidence_deg);
rcm_at_cue = (cfg.radar.lambda^2 * orb.R0 * (orb.B_doppler/2)^2) / (8 * orb.veff^2);
rcm_at_tgt = (cfg.radar.lambda^2 * (orb.R0 + d_r_slant) * (orb.B_doppler/2)^2) / (8 * orb.veff^2);
rcm_residual_m = abs(rcm_at_tgt - rcm_at_cue);

%% 8. Pack Results
res.cfg                 = cfg;
res.orb                 = orb;
res.ship                = ship;
res.scene               = scene;
res.wf                  = wf;
res.ch                  = ch;
res.ocean_info          = ocean_info;
res.echo_info           = echo_info;
res.I_bpa               = I_bpa;
res.bpa_info            = bpa_info;
res.I_rda               = I_rda;
res.rda_info            = rda_info;
res.s_rc                = s_rc;
res.cue_offset_enu_m    = d_enu(1:2);
res.cue_offset_sar_m    = [d_az, d_rg];
res.cue_err_true_m      = cue_err_true_m;
res.app_err_total_m     = app_err_total_m;
res.v_radial_mps        = v_radial_mps;
res.v_az_mps            = v_az_mps;
res.az_shift_theory_m   = az_shift_theory_m;
res.az_shift_meas_m     = az_shift_meas_m;
res.exp_img_pos_m       = [exp_img_az, exp_img_rg];
res.error_ellipse       = errorEllipse;
res.capture_swath_hit   = capture_swath_hit;
res.capture_chip_hit    = capture_chip_hit;
res.sar_peak_az_m       = peak_az;
res.sar_peak_rg_m       = peak_rg;
res.sar_loc_err_m       = sar_loc_err_m;
res.sar_vs_truth_err_m  = sar_vs_truth_err_m;
res.sar_vs_theory_err_m = sar_vs_theory_err_m;
res.doppler_offset_hz   = doppler_offset_hz;
res.rcm_residual_m      = rcm_residual_m;
res.chip_half_m         = chip_half;
res.d_r_slant_m         = d_r_slant;

end
