function [pred, track] = TC_EKF_Tracker(tc, scen, fixes, t_sar_collect_s)
%TC_EKF_TRACKER Tracks the vessel across multiple TDOA/FDOA geolocation
%   fixes using a constant-velocity Extended Kalman Filter (EKF) in a local
%   ENU tangent frame and predicts the target position + expanded 95%
%   confidence ellipse forward to t_sar_collect_s (lead-ahead prediction).
%
%   State vector: x = [East_m, North_m, vEast_mps, vNorth_mps]^T

%% 1. Local ENU Reference Origin at First Fix
lat0    = fixes(1).lat_deg;
lon0    = fixes(1).lon_deg;
cfg_wgs = scen.cfg_wgs;

N_f = numel(fixes);
track.t_s      = zeros(1, N_f);
track.est_enu  = zeros(N_f, 4);
track.est_lla  = zeros(N_f, 2);
track.fix_enu  = zeros(N_f, 2);
track.true_enu = zeros(N_f, 2);
track.a95_m    = zeros(1, N_f);

%% 2. Initialize EKF State & Covariance
x_hat = [0; 0; 0; 0];
P     = blkdiag(fixes(1).P_enu, (tc.ekf.init_vel_std_mps^2) * eye(2));
H_m   = [1 0 0 0; 0 1 0 0];
q_v   = tc.ekf.process_vel_std^2;

t_prev = fixes(1).t_s;
for k = 1:N_f
    t_k = fixes(k).t_s;
    dt  = t_k - t_prev;

    % Time-update (Predict)
    if dt > 0
        F = [1 0 dt 0; 0 1 0 dt; 0 0 1 0; 0 0 0 1];
        Q = q_v * [dt^3/3, 0,      dt^2/2, 0; ...
                   0,      dt^3/3, 0,      dt^2/2; ...
                   dt^2/2, 0,      dt,     0; ...
                   0,      dt^2/2, 0,      dt ];
        x_hat = F * x_hat;
        P     = F * P * F.' + Q;
    end

    % Convert fix k into local ENU relative to (lat0, lon0)
    z_enu = lla_to_en(fixes(k).lat_deg, fixes(k).lon_deg, lat0, lon0, cfg_wgs);
    R_k   = fixes(k).P_enu;

    % Measurement Update (Joseph form for numerical symmetry/PD)
    if k > 1
        y_res = z_enu - H_m * x_hat;
        S     = H_m * P * H_m.' + R_k;
        K     = (P * H_m.') / S;
        x_hat = x_hat + K * y_res;
        I_KH  = eye(4) - K * H_m;
        P     = I_KH * P * I_KH.' + K * R_k * K.';
        P     = 0.5 * (P + P.');
    end

    track.t_s(k)        = t_k;
    track.est_enu(k, :) = x_hat.';
    track.fix_enu(k, :) = z_enu.';
    [la_k, lo_k]        = en_to_lla(x_hat(1), x_hat(2), lat0, lon0, cfg_wgs);
    track.est_lla(k, :) = [la_k, lo_k];
    track.true_enu(k,:) = lla_to_en(scen.ship_lat(fixes(k).idx_t), ...
                                    scen.ship_lon(fixes(k).idx_t), lat0, lon0, cfg_wgs).';
    ev = eig(P(1:2, 1:2));
    track.a95_m(k)      = sqrt(tc.solver.chi2_95 * max(ev));
    t_prev = t_k;
end

%% 3. Lead-Ahead Propagation to t_sar_collect_s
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

% Extract 95% confidence ellipse for predicted SAR cue uncertainty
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

%% 4. Pack Output Structs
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
