function orb = Orbit_Propagator(cfg)
%ORBIT_PROPAGATOR Circular LEO orbit propagation, exact zero-Doppler
%   Earth-rotation alignment, and true-vs-navigation motion error modeling.
%
%   Key fields:
%     orb.pos_ecef      : nominal navigation trajectory known to processor [M x 3]
%     orb.pos_ecef_true : true perturbed satellite trajectory [M x 3]
%     orb.motion_err_los_m     : true LOS range error [1 x M]
%     orb.motion_err_phase_rad : true residual two-way phase error [1 x M]

%% 1. Scene Center in ECEF and Local Frame
r0_ecef = Coordinate_Transform('lla2ecef', ...
    cfg.scene.lat_deg, cfg.scene.lon_deg, cfg.scene.alt_m, cfg);
R_enu2ecef = Coordinate_Transform('enu2ecef_rot', ...
    cfg.scene.lat_deg, cfg.scene.lon_deg);

Re_local = norm(r0_ecef);
u0_ecef  = r0_ecef / Re_local;

% Sun-synchronous-like heading at scene latitude
sin_hdg = cosd(cfg.orbit.inclination_deg) / cosd(cfg.scene.lat_deg);
sin_hdg = max(min(sin_hdg, 1.0), -1.0);
if strcmpi(cfg.orbit.pass_direction, 'ascending')
    cos_hdg = sqrt(1 - sin_hdg^2);
else
    cos_hdg = -sqrt(1 - sin_hdg^2);
end
t_az_enu  = [sin_hdg, cos_hdg, 0.0];
t_az_enu  = t_az_enu / norm(t_az_enu);
t_az_ecef = (R_enu2ecef * t_az_enu.').';
t_az_ecef = t_az_ecef - dot(t_az_ecef, u0_ecef) * u0_ecef;
t_az_ecef = t_az_ecef / norm(t_az_ecef);

if strcmpi(cfg.orbit.look_side, 'right')
    t_rg_ecef = cross(t_az_ecef, u0_ecef);
else
    t_rg_ecef = cross(u0_ecef, t_az_ecef);
end
t_rg_ecef = t_rg_ecef / norm(t_rg_ecef);
t_rg_enu  = (R_enu2ecef.' * t_rg_ecef.').';

%% 2. Exact Spherical-Earth Broadside Geometry at eta = 0
Rs      = Re_local + cfg.orbit.altitude_m;
theta_i = deg2rad(cfg.orbit.incidence_deg);
theta_l = asin((Re_local / Rs) * sin(theta_i));
gamma   = theta_i - theta_l;

rs0_ecef = Rs * (cos(gamma) * u0_ecef - sin(gamma) * t_rg_ecef);
R0       = norm(rs0_ecef - r0_ecef);

vs      = sqrt(cfg.const.mu / Rs);
omega_s = vs / Rs;
vg      = vs * (Re_local / Rs);

u_target_to_sat = (rs0_ecef - r0_ecef) / R0;
inc_actual_deg  = acosd(dot(u_target_to_sat, u0_ecef));

%% 3. Slow-Time Grid & Synthetic Aperture Duration
theta_az = cfg.radar.theta_az_3dB;
W_az     = R0 * theta_az;
T_syn    = cfg.collect.aperture_factor * (W_az / vs);

M = round(T_syn * cfg.radar.PRF);
if cfg.collect.force_even_pulses && mod(M, 2) ~= 0
    M = M + 1;
end
T_syn = (M - 1) / cfg.radar.PRF;
eta   = ((0:M-1) - (M-1)/2) / cfg.radar.PRF;

%% 4. Circular Orbit Propagation with Exact Zero-Doppler Alignment
omega_E_vec = [0, 0, cfg.const.omega_E];
v_rot_ecef  = cross(omega_E_vec, rs0_ecef);
d0_ecef     = rs0_ecef - r0_ecef;
n_sat_horiz = sin(gamma) * u0_ecef + cos(gamma) * t_rg_ecef;
alpha_ct    = dot(v_rot_ecef, d0_ecef) / dot(n_sat_horiz, d0_ecef);
v_az_comp   = sqrt(max(vs^2 - alpha_ct^2, 0));
vs0_ecef_in_eci_basis = v_az_comp * t_az_ecef + alpha_ct * n_sat_horiz;

gmst0    = cfg.orbit.gmst0_rad;
rs0_eci  = Coordinate_Transform('ecef2eci', rs0_ecef, gmst0);
vs0_eci  = Coordinate_Transform('ecef2eci', vs0_ecef_in_eci_basis, gmst0);

h_vec = cross(rs0_eci, vs0_eci);
incl_actual_deg = acosd(h_vec(3) / norm(h_vec));

pos_eci  = zeros(M, 3);
vel_eci  = zeros(M, 3);
pos_ecef = zeros(M, 3);
vel_ecef = zeros(M, 3);

if strcmpi(cfg.sim.orbit_mode, 'curved')
    ang = omega_s * eta(:);
    ca  = cos(ang);
    sa  = sin(ang);
    pos_eci = ca .* rs0_eci + sa .* (Rs * (vs0_eci / vs));
    vel_eci = -sa .* (omega_s * rs0_eci) + ca .* vs0_eci;

    for m = 1:M
        gmst_m = gmst0 + cfg.const.omega_E * eta(m);
        r_e = Coordinate_Transform('eci2ecef', pos_eci(m, :), gmst_m);
        v_e = Coordinate_Transform('eci2ecef', vel_eci(m, :), gmst_m) - cross(omega_E_vec, r_e);
        pos_ecef(m, :) = r_e;
        vel_ecef(m, :) = v_e;
    end
else
    pos_ecef = rs0_ecef + eta(:) .* (vs * t_az_ecef);
    vel_ecef = repmat(vs * t_az_ecef, M, 1);
    for m = 1:M
        gmst_m = gmst0 + cfg.const.omega_E * eta(m);
        pos_eci(m, :) = Coordinate_Transform('ecef2eci', pos_ecef(m, :), gmst_m);
        vel_eci(m, :) = Coordinate_Transform('ecef2eci', vel_ecef(m, :), gmst_m);
    end
end

%% 5. True Perturbed Trajectory vs Nominal Navigation Ephemeris (Item E)
rng(cfg.sim.rng_seed + 505);
tau_n = eta / max(T_syn / 2, 1e-6);         % Normalized slow time in [-1, +1]
f_cyc = cfg.moco.err_freq_cycles;

% Smooth orbital ephemeris drift + micro-vibration in radial & cross-track
err_rad = cfg.moco.err_radial_amp_m * (0.72 * sin(pi * f_cyc * tau_n + 0.4) ...
          + 0.28 * cos(pi * 1.8 * f_cyc * tau_n - 0.6)) ...
          + cfg.moco.err_highfreq_m * sin(pi * 7.5 * tau_n + 1.1);
err_ct  = cfg.moco.err_cross_amp_m  * (0.68 * cos(pi * 0.9 * f_cyc * tau_n + 0.2) ...
          + 0.32 * sin(pi * 2.1 * f_cyc * tau_n + 0.9)) ...
          + cfg.moco.err_highfreq_m * cos(pi * 6.2 * tau_n);

% Build perturbation vector in ECEF along radial (u0) and cross-track (t_rg)
delta_pos_ecef = (err_rad(:) * u0_ecef) + (err_ct(:) * t_rg_ecef);
pos_ecef_true  = pos_ecef + delta_pos_ecef;

% Compute exact LOS range and residual two-way phase error relative to nav
dR_los_err = zeros(1, M);
for m = 1:M
    u_los_m = (pos_ecef(m, :) - r0_ecef) / norm(pos_ecef(m, :) - r0_ecef);
    dR_los_err(m) = dot(delta_pos_ecef(m, :), u_los_m);
end
motion_err_phase_rad = -4 * pi * dR_los_err / cfg.radar.lambda;

pos_enu = Coordinate_Transform('ecef2enu', pos_ecef, ...
    cfg.scene.lat_deg, cfg.scene.lon_deg, cfg.scene.alt_m, cfg);
vel_enu = (R_enu2ecef.' * vel_ecef.').';

%% 6. Attitude, Nadir & Antenna Boresight Vectors (with Optional Jitter)
nadir_ecef = -pos_ecef ./ vecnorm(pos_ecef, 2, 2);
b0_ecef = (r0_ecef - rs0_ecef) / R0;
boresight_ecef = zeros(M, 3);
jit_rad = deg2rad(cfg.radar.pointing_jitter_deg);

for m = 1:M
    if cfg.orbit.yaw_steering
        v_hat = vel_ecef(m, :) / norm(vel_ecef(m, :));
        r_vec = r0_ecef - pos_ecef(m, :);
        r_perp = r_vec - dot(r_vec, v_hat) * v_hat;
        b_nom = r_perp / norm(r_perp);
    else
        n_hat = nadir_ecef(m, :);
        v_hat = vel_ecef(m, :) / norm(vel_ecef(m, :));
        c_hat = cross(n_hat, v_hat); c_hat = c_hat / norm(c_hat);
        v_hat = cross(c_hat, n_hat);
        n0 = -rs0_ecef / Rs;
        v0 = vel_ecef(round(M/2), :); v0 = v0 / norm(v0);
        c0 = cross(n0, v0); c0 = c0 / norm(c0);
        v0 = cross(c0, n0);
        b_nom = dot(b0_ecef, n0)*n_hat + dot(b0_ecef, v0)*v_hat + dot(b0_ecef, c0)*c_hat;
        b_nom = b_nom / norm(b_nom);
    end

    if jit_rad > 0
        % Small smooth attitude pointing jitter (micro-vibrations)
        v_hat = vel_ecef(m, :) / norm(vel_ecef(m, :));
        u_az = v_hat - dot(v_hat, b_nom) * b_nom; u_az = u_az / norm(u_az);
        u_el = cross(b_nom, u_az); u_el = u_el / norm(u_el);
        j_az = jit_rad * (0.6*sin(2*pi*2.2*tau_n(m)) + 0.4*randn);
        j_el = jit_rad * (0.6*cos(2*pi*1.7*tau_n(m)) + 0.4*randn);
        b_nom = b_nom + j_az * u_az + j_el * u_el;
        b_nom = b_nom / norm(b_nom);
    end
    boresight_ecef(m, :) = b_nom;
end

%% 7. Derived SAR Kinematics & Metrics
diff_c   = pos_ecef - r0_ecef;
R_center = vecnorm(diff_c, 2, 2).';
RCM_max  = max(R_center) - min(R_center);

p_fit = polyfit(eta, R_center, 2);
v_r0  = p_fit(2);
veff  = sqrt(max(2 * R0 * p_fit(1), 1.0));
f_dc  = -2 * v_r0 / cfg.radar.lambda;

B_doppler = 2 * veff^2 * T_syn / (cfg.radar.lambda * R0);
B_beam    = 0.886 * 2 * veff / cfg.radar.La;

%% 8. Full Orbital Revolution (for Window 2 Visualization)
K = 360;
theta_orb = linspace(0, 2*pi, K).';
full_orbit_eci  = cos(theta_orb) .* rs0_eci + sin(theta_orb) .* (Rs * (vs0_eci / vs));
T_orb = 2 * pi / omega_s;
full_orbit_ecef = zeros(K, 3);
for k = 1:K
    tk = (theta_orb(k) / (2*pi)) * T_orb;
    full_orbit_ecef(k, :) = Coordinate_Transform('eci2ecef', full_orbit_eci(k, :), gmst0 + cfg.const.omega_E * tk);
end

%% 9. Pack Output Struct
orb.eta                  = eta;
orb.M                    = M;
orb.pos_eci              = pos_eci;
orb.vel_eci              = vel_eci;
orb.pos_ecef             = pos_ecef;        % Navigation / nominal orbit
orb.pos_ecef_true        = pos_ecef_true;   % True perturbed orbit
orb.delta_pos_ecef       = delta_pos_ecef;
orb.motion_err_rad_m     = err_rad;
orb.motion_err_ct_m      = err_ct;
orb.motion_err_los_m     = dR_los_err;
orb.motion_err_phase_rad = motion_err_phase_rad;
orb.vel_ecef             = vel_ecef;
orb.pos_enu              = pos_enu;
orb.vel_enu              = vel_enu;
orb.boresight_ecef       = boresight_ecef;
orb.nadir_ecef           = nadir_ecef;
orb.r0_ecef              = r0_ecef;
orb.R_enu2ecef           = R_enu2ecef;
orb.t_az_ecef            = t_az_ecef;
orb.t_rg_ecef            = t_rg_ecef;
orb.u0_ecef              = u0_ecef;
orb.t_az_enu             = t_az_enu;
orb.t_rg_enu             = t_rg_enu;
orb.R0                   = R0;
orb.R_center             = R_center;
orb.Rs                   = Rs;
orb.Re_local             = Re_local;
orb.vs                   = vs;
orb.vg                   = vg;
orb.veff                 = veff;
orb.v_r0                 = v_r0;
orb.omega_s              = omega_s;
orb.T_orb                = T_orb;
orb.incl_actual_deg      = incl_actual_deg;
orb.look_angle_deg       = rad2deg(theta_l);
orb.gamma_deg            = rad2deg(gamma);
orb.incidence_deg        = inc_actual_deg;
orb.doppler_centroid_Hz  = f_dc;
orb.T_syn                = T_syn;
orb.L_syn                = vs * T_syn;
orb.W_az_footprint       = W_az;
orb.B_doppler            = B_doppler;
orb.B_beam_3dB           = B_beam;
orb.RCM_max_m            = RCM_max;
orb.full_orbit_eci       = full_orbit_eci;
orb.full_orbit_ecef      = full_orbit_ecef;
orb.delta_x_az_theory    = (cfg.radar.La / 2) * (vg / vs);

end
