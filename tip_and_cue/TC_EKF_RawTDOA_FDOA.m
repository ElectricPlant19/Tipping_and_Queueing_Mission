function [pred, track] = TC_EKF_RawTDOA_FDOA(tc, scen, meases, init_fix, t_sar_collect_s)
%TC_EKF_RAWTDOA_FDOA Tightly coupled Extended Kalman Filter ingesting RAW
%   TDOA/FDOA measurements z = [dt_12, dt_13, df_12, df_13]^T directly and
%   modeling target velocity v_ship inside the FDOA measurement equation!
%
%   Eliminates the v_ship = 0 bias present in decoupled single-burst fixes,
%   producing statistically calibrated state estimates and 95% ellipses.
%
%   State vector in local ENU (origin at init_fix):
%       x = [East_m, North_m, vEast_mps, vNorth_mps]^T

c       = tc.const.c;
fc      = tc.ais.fc_hz;
lat0    = init_fix.lat_deg;
lon0    = init_fix.lon_deg;
cfg_wgs = scen.cfg_wgs;
R_enu2ecef = Coordinate_Transform('enu2ecef_rot', lat0, lon0);

N_m = numel(meases);
track.t_s       = zeros(1, N_m);
track.est_enu   = zeros(N_m, 4);
track.est_lla   = zeros(N_m, 2);
track.true_enu  = zeros(N_m, 2);
track.a95_m     = zeros(1, N_m);
track.nees_pos  = zeros(1, N_m);
track.innov_hz  = zeros(N_m, 2);

% Initialize state from first-burst position (warm start) with generous
% uncertainty & zero-mean unknown ship velocity (init_vel_std_mps = 12 m/s).
x_hat = [0; 0; 0; 0];
P     = blkdiag(init_fix.P_enu * 4.0, (tc.ekf.init_vel_std_mps^2) * eye(2));
q_v   = tc.ekf.process_vel_std^2;

t_prev = meases(1).t_s;
for k = 1:N_m
    meas  = meases(k);
    idx_t = meas.idx_t;
    t_k   = meas.t_s;
    dt    = t_k - t_prev;

    % 1. Constant-Velocity Time Update (Predict)
    if dt > 0
        F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
        Q = q_v * [dt^3/3, 0,      dt^2/2, 0; ...
                   0,      dt^3/3, 0,      dt^2/2; ...
                   dt^2/2, 0,      dt,     0; ...
                   0,      dt^2/2, 0,      dt ];
        x_hat = F * x_hat;
        P     = F * P * F.' + Q;
    end

    % 2. Nonlinear Measurement Model h(x) INCLUDING Ship Velocity v_tx!
    sat_pos = squeeze(scen.rf_pos_ecef(idx_t, :, :)).';  % [3 x 3]
    sat_vel = squeeze(scen.rf_vel_ecef(idx_t, :, :)).';  % [3 x 3]
    R_k     = meas.R_cov;

    h_pred = eval_tdoa_fdoa_moving(x_hat, lat0, lon0, R_enu2ecef, sat_pos, sat_vel, c, fc, cfg_wgs);
    H_k    = compute_jacobian_4x4(x_hat, lat0, lon0, R_enu2ecef, sat_pos, sat_vel, c, fc, cfg_wgs);

    % 3. Joseph-Form EKF Measurement Update
    y_res = meas.z - h_pred;
    S     = H_k * P * H_k.' + R_k;
    K     = (P * H_k.') / S;
    x_hat = x_hat + K * y_res;
    I_KH  = eye(4) - K * H_k;
    P     = I_KH * P * I_KH.' + K * R_k * K.';
    P     = 0.5 * (P + P.');

    % Log diagnostics
    track.t_s(k)        = t_k;
    track.est_enu(k, :) = x_hat.';
    [la_k, lo_k]        = en_to_lla(x_hat(1), x_hat(2), lat0, lon0, cfg_wgs);
    track.est_lla(k, :) = [la_k, lo_k];
    tr_en = lla_to_en(scen.ship_lat(idx_t), scen.ship_lon(idx_t), lat0, lon0, cfg_wgs);
    track.true_enu(k,:) = tr_en.';
    err_pos = x_hat(1:2) - tr_en;
    track.nees_pos(k)   = err_pos.' * (P(1:2,1:2) \ err_pos);
    track.innov_hz(k,:) = y_res(3:4).';
    ev = eig(P(1:2, 1:2));
    track.a95_m(k)      = sqrt(tc.solver.chi2_95 * max(ev));
    t_prev = t_k;
end

%% 4. Lead-Ahead Propagation to t_sar_collect_s
dt_lead = max(t_sar_collect_s - t_prev, 0.0);
F_l = [1 0 dt_lead 0; 0 1 0 dt_lead; 0 0 1 0; 0 0 0 1];
Q_l = q_v * [dt_lead^3/3, 0,           dt_lead^2/2, 0; ...
             0,           dt_lead^3/3, 0,           dt_lead^2/2; ...
             dt_lead^2/2, 0,           dt_lead,     0; ...
             0,           dt_lead^2/2, 0,           dt_lead ];

x_pred = F_l * x_hat;
P_pred = F_l * P * F_l.' + Q_l;
P_pos  = 0.5 * (P_pred(1:2, 1:2) + P_pred(1:2, 1:2).');

[pred_lat, pred_lon] = en_to_lla(x_pred(1), x_pred(2), lat0, lon0, cfg_wgs);
pred_ecef = Coordinate_Transform('lla2ecef', pred_lat, pred_lon, 0.0, cfg_wgs);

% 95% confidence ellipse
[V, D] = eig(P_pos);
[s_vals, ord] = sort(max(diag(D), 0), 'descend');
V = V(:, ord);
a_m = sqrt(tc.solver.chi2_95 * s_vals(1));
b_m = sqrt(tc.solver.chi2_95 * s_vals(2));
theta_deg = atan2d(V(2, 1), V(1, 1));
th = linspace(0, 2*pi, 100);
xy_ell = (V * [a_m * cos(th); b_m * sin(th)]).';

v_est_mps   = hypot(x_pred(3), x_pred(4));
crs_est_deg = mod(atan2d(x_pred(3), x_pred(4)), 360.0);

%% 5. Pack Output Structs
pred.t_rf_fix_s  = t_prev;
pred.t_collect_s = t_sar_collect_s;
pred.dt_lead_s   = dt_lead;
pred.lat0_ref    = lat0;
pred.lon0_ref    = lon0;
pred.lat_deg     = pred_lat;
pred.lon_deg     = pred_lon;
pred.pos_ecef    = pred_ecef;
pred.enu_m       = x_pred(1:2).';
pred.vel_enu_mps = x_pred(3:4).';
pred.speed_kn    = v_est_mps / 0.514444;
pred.course_deg  = crs_est_deg;
pred.P_pos_enu   = P_pos;
pred.P_full      = P_pred;
pred.ellipse_95.a_m       = a_m;
pred.ellipse_95.b_m       = b_m;
pred.ellipse_95.theta_deg = theta_deg;
pred.ellipse_95.xy_pts    = xy_ell;
pred.ellipse_95.xy_abs    = xy_ell + x_pred(1:2).';

track.lat0_ref = lat0;
track.lon0_ref = lon0;
track.x_final  = x_hat;
track.P_final  = P;

end

%% Nonlinear Moving-Target TDOA/FDOA Measurement Function h(x)
function h = eval_tdoa_fdoa_moving(x, lat0, lon0, R_enu2ecef, sat_pos, sat_vel, c, fc, cfg_wgs)
    [lat_d, lon_d] = en_to_lla(x(1), x(2), lat0, lon0, cfg_wgs);
    p_t = Coordinate_Transform('lla2ecef', lat_d, lon_d, 0.0, cfg_wgs);
    % Transform horizontal ENU velocity [vE, vN, 0] -> ECEF velocity!
    v_t = (R_enu2ecef * [x(3); x(4); 0.0]).';

    d    = sat_pos - p_t;
    rng  = vecnorm(d, 2, 2);
    u    = d ./ rng;
    rdot = sum((sat_vel - v_t) .* u, 2);    % Exact relative radial velocity!

    t = rng / c;
    f = fc * (1 - rdot / c);
    h = [ t(2) - t(1); ...
          t(3) - t(1); ...
          f(2) - f(1); ...
          f(3) - f(1) ];
end

%% Central-Difference Jacobian H [4 x 4] wrt [E, N, vE, vN]
function H = compute_jacobian_4x4(x, lat0, lon0, R_enu2ecef, sat_pos, sat_vel, c, fc, cfg_wgs)
    eps_vec = [5.0, 5.0, 0.1, 0.1];         % [m, m, m/s, m/s]
    H = zeros(4, 4);
    for j = 1:4
        dx = zeros(4, 1); dx(j) = eps_vec(j);
        hp = eval_tdoa_fdoa_moving(x + dx, lat0, lon0, R_enu2ecef, sat_pos, sat_vel, c, fc, cfg_wgs);
        hm = eval_tdoa_fdoa_moving(x - dx, lat0, lon0, R_enu2ecef, sat_pos, sat_vel, c, fc, cfg_wgs);
        H(:, j) = (hp - hm) / (2 * eps_vec(j));
    end
end

function en = lla_to_en(lat_d, lon_d, lat0, lon0, cfg_wgs)
    Re = cfg_wgs.const.Re_eq;
    e2 = cfg_wgs.const.e2;
    sl = sind(lat0);
    M_rad = Re * (1 - e2) / (1 - e2 * sl^2)^1.5;
    N_rad = Re / sqrt(1 - e2 * sl^2);
    en = [ deg2rad(lon_d - lon0) * N_rad * cosd(lat0); ...
           deg2rad(lat_d - lat0) * M_rad ];
end

function [lat_d, lon_d] = en_to_lla(e_m, n_m, lat0, lon0, cfg_wgs)
    Re = cfg_wgs.const.Re_eq;
    e2 = cfg_wgs.const.e2;
    sl = sind(lat0);
    M_rad = Re * (1 - e2) / (1 - e2 * sl^2)^1.5;
    N_rad = Re / sqrt(1 - e2 * sl^2);
    lat_d = lat0 + rad2deg(n_m / M_rad);
    lon_d = lon0 + rad2deg(e_m / (N_rad * cosd(lat0)));
end
