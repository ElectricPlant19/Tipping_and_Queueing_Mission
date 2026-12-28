function fix = TDOA_FDOA_Solver(tc, scen, meas, init_lla)
%TDOA_FDOA_SOLVER Weighted nonlinear least-squares TDOA/FDOA geolocation
%   solver constrained to the WGS-84 ellipsoid (h = 0 m sea surface).
%
%   Solves using Levenberg-Marquardt (lsqnonlin) with Cholesky-whitened
%   TDOA + FDOA residuals:
%       min_{lat, lon} || L^(-1) * (z_meas - h(lat, lon)) ||^2
%
%   Outputs (struct fix):
%     .lat_deg, .lon_deg : converged WGS-84 geodetic fix (h = 0 m)
%     .pos_ecef          : [1 x 3] ECEF position [m]
%     .P_enu             : [2 x 2] position covariance [East, North] [m^2]
%     .H                 : [4 x 2] Jacobian d(TDOA,FDOA)/d(East,North)
%     .ellipse_95        : struct (.a_m, .b_m, .theta_deg, .xy_pts)
%     .residual          : [4 x 1] final measurement residual (z - h)
%     .pos_err_m         : true error vs ground-truth ship [m]

c  = tc.const.c;
fc = tc.ais.fc_hz;
idx_t = meas.idx_t;

sat_pos = squeeze(scen.rf_pos_ecef(idx_t, :, :)).';  % [3 x 3] rows = sat 1..3
sat_vel = squeeze(scen.rf_vel_ecef(idx_t, :, :)).';  % [3 x 3] rows = sat 1..3

lat_ref = init_lla(1);
lon_ref = init_lla(2);
cfg_wgs = scen.cfg_wgs;

% Whitening factor L * L' = R_cov
L_chol = chol(meas.R_cov, 'lower');

% Optimize in local ENU [dEast_m, dNorth_m] mapped onto WGS-84 surface (h = 0)
res_fn = @(en) L_chol \ (meas.z - eval_meas(en, lat_ref, lon_ref, sat_pos, sat_vel, c, fc, cfg_wgs));

opts = optimoptions('lsqnonlin', ...
    'Algorithm', 'levenberg-marquardt', ...
    'Display', 'off', ...
    'FunctionTolerance', 1e-10, ...
    'StepTolerance', 1e-6, ...
    'MaxIterations', 60);

en0 = [0.0; 0.0];
[en_hat, ~, ~, exitflag] = lsqnonlin(res_fn, en0, [], [], opts);

% Convert converged ENU offset -> exact WGS-84 (lat, lon, h = 0)
[lat_hat, lon_hat, p_hat_ecef] = en_to_wgs_surface(en_hat, lat_ref, lon_ref, cfg_wgs);

%% Compute Exact Central-Difference Jacobian H [4 x 2] wrt [East, North] [m]
eps_m = 5.0;
H = zeros(4, 2);
for j = 1:2
    de = zeros(2, 1); de(j) = eps_m;
    hp = eval_meas(en_hat + de, lat_ref, lon_ref, sat_pos, sat_vel, c, fc, cfg_wgs);
    hm = eval_meas(en_hat - de, lat_ref, lon_ref, sat_pos, sat_vel, c, fc, cfg_wgs);
    H(:, j) = (hp - hm) / (2 * eps_m);
end

% Position error covariance P_geo = (H' * R^(-1) * H)^(-1)
FIM = H.' * (meas.R_cov \ H);
if rcond(FIM) > 1e-14
    P_enu = inv(FIM);
else
    P_enu = pinv(FIM);
end
P_enu = 0.5 * (P_enu + P_enu.');

% 95% confidence ellipse parameters
ellipse_95 = cov_to_ellipse(P_enu, tc.solver.chi2_95);

% Ground-truth error (meters on WGS-84)
p_true_ecef = scen.ship_pos_ecef(idx_t, :);
pos_err_m   = norm(p_hat_ecef - p_true_ecef);

fix.lat_deg    = lat_hat;
fix.lon_deg    = lon_hat;
fix.pos_ecef   = p_hat_ecef;
fix.P_enu      = P_enu;
fix.H          = H;
fix.ellipse_95 = ellipse_95;
fix.residual   = meas.z - eval_meas(en_hat, lat_ref, lon_ref, sat_pos, sat_vel, c, fc, cfg_wgs);
fix.pos_err_m  = pos_err_m;
fix.exitflag   = exitflag;
fix.t_s        = meas.t_s;
fix.idx_t      = idx_t;

end

%% Helper: Map Local Tangent [dE, dN] -> WGS-84 Ellipsoid Surface (h = 0 m)
function [lat_d, lon_d, p_ecef] = en_to_wgs_surface(en, lat_ref, lon_ref, cfg_wgs)
    Re = cfg_wgs.const.Re_eq;
    e2 = cfg_wgs.const.e2;
    sl = sind(lat_ref);
    M_rad = Re * (1 - e2) / (1 - e2 * sl^2)^1.5;
    N_rad = Re / sqrt(1 - e2 * sl^2);
    lat_d = lat_ref + rad2deg(en(2) / M_rad);
    lon_d = lon_ref + rad2deg(en(1) / (N_rad * cosd(lat_ref)));
    p_ecef = Coordinate_Transform('lla2ecef', lat_d, lon_d, 0.0, cfg_wgs);
end

%% Helper: Predicted [dt_12, dt_13, df_12, df_13]^T at Candidate [dE, dN]
function h = eval_meas(en, lat_ref, lon_ref, sat_pos, sat_vel, c, fc, cfg_wgs)
    [~, ~, p_t] = en_to_wgs_surface(en, lat_ref, lon_ref, cfg_wgs);
    d    = sat_pos - p_t;
    rng  = vecnorm(d, 2, 2);
    u    = d ./ rng;
    rdot = sum(sat_vel .* u, 2);

    t = rng / c;
    f = fc * (1 - rdot / c);
    h = [ t(2) - t(1); ...
          t(3) - t(1); ...
          f(2) - f(1); ...
          f(3) - f(1) ];
end

%% Helper: 2x2 Covariance Matrix -> 95% Confidence Ellipse
function el = cov_to_ellipse(P, chi2_val)
    [V, D] = eig(P);
    eigvals = max(diag(D), 0);
    [s_vals, ord] = sort(eigvals, 'descend');
    V = V(:, ord);
    a_m = sqrt(chi2_val * s_vals(1));
    b_m = sqrt(chi2_val * s_vals(2));
    theta_deg = atan2d(V(2, 1), V(1, 1));
    th = linspace(0, 2*pi, 100);
    xy_local = [a_m * cos(th); b_m * sin(th)];
    R = [V(1,1), V(1,2); V(2,1), V(2,2)];
    el.a_m       = a_m;
    el.b_m       = b_m;
    el.theta_deg = theta_deg;
    el.xy_pts    = (R * xy_local).';
end
