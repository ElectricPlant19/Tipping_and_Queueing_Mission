function [pts_ecef, normals_ecef, motion_info] = Ship_Motion_Model(cfg, orb, ship, pulse_idx)
%SHIP_MOTION_MODEL Computes instantaneous 3D positions & normals of a moving,
%   translating, and rotating ship in WGS84 ECEF at slow time eta(pulse_idx).
%
%   Includes:
%     - Surge (along heading) & sway (cross heading) linear translation
%     - Sea-state roll, pitch, and yaw sinusoidal rigid-body rotations
%     - Theoretical maritime SAR azimuth displacement due to radial velocity:
%           delta_x_az = -R0 * (v_r / v_g)
%
%   Outputs:
%     pts_ecef     : [N x 3] scatterer positions in ECEF at pulse pulse_idx
%     normals_ecef : [N x 3] rotated unit surface normals in ECEF
%     motion_info  : struct with instantaneous kinematics & theoretical shift

eta_m = orb.eta(pulse_idx);
hdg   = deg2rad(cfg.ship.heading_deg);

% Basis matrix: local SAR ground frame (az, ground_rg, up) -> ENU -> ECEF
B_sar2enu  = [orb.t_az_enu(:), orb.t_rg_enu(:), [0; 0; 1]];
R_sar2ecef = orb.R_enu2ecef * B_sar2enu;

if ~cfg.ship_motion.enabled
    pts_sar = ship.pts_sar;
    pts_ecef = (pts_sar * R_sar2ecef.') + orb.r0_ecef;

    % Rotate body-frame normals by ship heading only
    Rz0 = [cos(hdg), -sin(hdg), 0; sin(hdg), cos(hdg), 0; 0, 0, 1];
    n_sar = ship.normals_body * Rz0.';
    normals_ecef = n_sar * R_sar2ecef.';
    normals_ecef = normals_ecef ./ max(vecnorm(normals_ecef, 2, 2), 1e-9);

    motion_info.v_az_mps      = 0;
    motion_info.v_rg_mps      = 0;
    motion_info.v_radial_mps  = 0;
    motion_info.az_shift_m    = 0;
    motion_info.roll_deg      = 0;
    motion_info.pitch_deg     = 0;
    motion_info.yaw_deg       = 0;
    return;
end

%% 1. Translation (Surge & Sway in Body Frame -> SAR Ground Frame)
v_surge = cfg.ship_motion.surge_mps;        % Forward speed along heading [m/s]
v_sway  = cfg.ship_motion.sway_mps;         % Drift/sway speed [m/s]

dx_body = v_surge * eta_m;
dy_body = v_sway  * eta_m;

% Rotate displacement into SAR ground frame (az, ground_rg)
d_az = dx_body * cos(hdg) - dy_body * sin(hdg);
d_rg = dx_body * sin(hdg) + dy_body * cos(hdg);

v_az = v_surge * cos(hdg) - v_sway * sin(hdg);
v_rg = v_surge * sin(hdg) + v_sway * cos(hdg);

%% 2. Rigid-Body Sea-State Rotation (Roll, Pitch, Yaw)
t_ref = eta_m;
roll  = deg2rad(cfg.ship_motion.roll_amp_deg)  * sin(2*pi*t_ref / cfg.ship_motion.roll_period_s);
pitch = deg2rad(cfg.ship_motion.pitch_amp_deg) * sin(2*pi*t_ref / cfg.ship_motion.pitch_period_s + 0.7);
yaw   = deg2rad(cfg.ship_motion.yaw_amp_deg)   * sin(2*pi*t_ref / cfg.ship_motion.yaw_period_s + 1.3);

cr = cos(roll);  sr = sin(roll);
cp = cos(pitch); sp = sin(pitch);
cy = cos(hdg + yaw); sy = sin(hdg + yaw);

Rx = [1, 0, 0; 0, cr, -sr; 0, sr, cr];
Ry = [cp, 0, sp; 0, 1, 0; -sp, 0, cp];
Rz = [cy, -sy, 0; sy, cy, 0; 0, 0, 1];
R_body2sar = Rz * Ry * Rx;

% Rotate ship body points & surface normals, then translate
center_sar = [cfg.ship.center_az_m + d_az, cfg.ship.center_rg_m + d_rg, 0.0];
pts_sar    = (ship.pts_body * R_body2sar.') + center_sar;
n_sar      = ship.normals_body * R_body2sar.';

% Transform to WGS84 ECEF
pts_ecef     = (pts_sar * R_sar2ecef.') + orb.r0_ecef;
normals_ecef = n_sar * R_sar2ecef.';
normals_ecef = normals_ecef ./ max(vecnorm(normals_ecef, 2, 2), 1e-9);

%% 3. Theoretical Maritime SAR Azimuth Shift from Radial Velocity
% Radial velocity toward far range (+ ground range) produces azimuth shift:
%   delta_x_az = -R0 * v_r / vg   where v_r = v_rg * sin(incidence_deg)
% Sign check: target moving away from radar (+v_rg) has negative Doppler,
% shifting its apparent zero-Doppler azimuth behind its true position (-az).
v_radial = v_rg * sind(orb.incidence_deg);
az_shift_m = -orb.R0 * (v_radial / orb.vg);

motion_info.v_az_mps     = v_az;
motion_info.v_rg_mps     = v_rg;
motion_info.v_radial_mps = v_radial;
motion_info.az_shift_m   = az_shift_m;
motion_info.roll_deg     = rad2deg(roll);
motion_info.pitch_deg    = rad2deg(pitch);
motion_info.yaw_deg      = rad2deg(yaw);

end
