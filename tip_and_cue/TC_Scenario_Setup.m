function scen = TC_Scenario_Setup(tc)
%TC_SCENARIO_SETUP Builds the synchronized 4-satellite + maritime target
%   simulation using MATLAB's satelliteScenario (Satellite Communications Toolbox).
%
%   Constellation:
%     - RF-1, RF-2, RF-3 : 3 leading RF satellites in a ~100 km triangular LEO formation
%     - SAR-1            : 1 trailing SAR satellite lagging by tc.constell.sar_trail_s
%     - Vessel           : Moving maritime target on a great-circle path (12–20 kn)
%
%   Computes exact access() visibility windows for:
%     - 3-satellite simultaneous RF visibility to the vessel
%     - Inter-satellite link (ISL) access between RF-1 and SAR-1
%     - SAR-1 access window to the vessel

%% 1. Create Synchronized satelliteScenario
t_start = tc.sim.start_time;
t_stop  = t_start + seconds(tc.sim.duration_s);
sc = satelliteScenario(t_start, t_stop, tc.sim.sample_time_s);

%% 2. Compute Analytical Great-Circle Ship Trajectory (ECEF & LLA)
N_t   = round(tc.sim.duration_s / tc.sim.sample_time_s) + 1;
t_vec = (0:N_t-1) * tc.sim.sample_time_s;
times = t_start + seconds(t_vec);

lat0 = deg2rad(tc.ship.lat0_deg);
lon0 = deg2rad(tc.ship.lon0_deg);
crs  = deg2rad(tc.ship.course_deg);
Re   = tc.const.Re;

dist_m = tc.ship.speed_mps * t_vec;
ang_d  = dist_m / Re;

% Exact spherical great-circle propagation
ship_lat_rad = asin(sin(lat0).*cos(ang_d) + cos(lat0).*sin(ang_d).*cos(crs));
ship_lon_rad = lon0 + atan2(sin(crs).*sin(ang_d).*cos(lat0), ...
                            cos(ang_d) - sin(lat0).*sin(ship_lat_rad));
ship_lat = rad2deg(ship_lat_rad);
ship_lon = rad2deg(ship_lon_rad);
ship_alt = zeros(1, N_t);

% Spoofed AIS reported position (shifted by fixed East/North km offset)
if strcmpi(tc.ship.mode, 'spoof')
    dE = tc.ship.spoof_offset_km(1) * 1e3;
    dN = tc.ship.spoof_offset_km(2) * 1e3;
    ais_lat = ship_lat + rad2deg(dN / Re);
    ais_lon = ship_lon + rad2deg(dE ./ (Re * cosd(ship_lat)));
elseif strcmpi(tc.ship.mode, 'dark')
    ais_lat = nan(1, N_t);
    ais_lon = nan(1, N_t);
else
    ais_lat = ship_lat;
    ais_lon = ship_lon;
end

% Add groundStation / moving target proxy using a geoTrajectory in platform
% Note: groundStation requires static coords; platform accepts timetable of LLA!
wp_idx = 1:15:N_t;
if wp_idx(end) ~= N_t, wp_idx(end+1) = N_t; end
ship_geo_tt = timetable(times(wp_idx).', ...
    [ship_lat(wp_idx).', ship_lon(wp_idx).', ship_alt(wp_idx).'], ...
    'VariableNames', {'Position'});
vessel = platform(sc, ship_geo_tt, 'Name', 'Vessel-Target');

% Also create a reference groundStation at the ship's RF-pass position for
% fast built-in access() geometry queries
[~, i_rf_nom] = min(abs(t_vec - tc.constell.rf_pass_time_s));
gs_target = groundStation(sc, ship_lat(i_rf_nom), ship_lon(i_rf_nom), ...
    'Name', 'Scene-Ref', 'MinElevationAngle', tc.constell.rf_min_elev_deg);
gs_sar_ref = groundStation(sc, ship_lat(min(i_rf_nom + round(tc.constell.sar_trail_s/tc.sim.sample_time_s), N_t)), ...
    ship_lon(min(i_rf_nom + round(tc.constell.sar_trail_s/tc.sim.sample_time_s), N_t)), ...
    'Name', 'SAR-Ref', 'MinElevationAngle', tc.constell.sar_min_elev_deg);

%% 3. Analytically Align Sun-Synchronous Orbital Plane for Right-Looking Pass
a    = tc.const.Re + tc.constell.altitude_m;
ecc  = 0.0;
incl = tc.constell.inclination_deg;
argP = 0.0;

% Mean motion [deg/s]
n_deg_s = rad2deg(sqrt(tc.const.mu / a^3));

% Target sub-satellite position at t = rf_pass_time_s (west of ship -> right-looking!)
lat_sub = ship_lat(i_rf_nom);
lon_sub = ship_lon(i_rf_nom) - tc.constell.west_offset_deg;

% Argument of latitude u (ascending node pass)
u_pass_rad = asin(sind(lat_sub) / sind(incl));
u_pass_deg = rad2deg(u_pass_rad);
lon_rel_deg = rad2deg(atan2(cosd(incl) * sin(u_pass_rad), cos(u_pass_rad)));

% Compute Earth's Greenwich Sidereal Time at start_time + rf_pass_time_s
t_rf_dt = t_start + seconds(tc.constell.rf_pass_time_s);
gmst_deg = compute_gmst_deg(t_rf_dt);

% RAAN so that sub-satellite point passes right over (lat_sub, lon_sub) at t_rf_dt
RAAN_0 = mod(gmst_deg + lon_sub - lon_rel_deg, 360.0);

% Initial true anomaly at t = 0 so satellite reaches u_pass_deg at rf_pass_time_s
nu_0 = mod(u_pass_deg - n_deg_s * tc.constell.rf_pass_time_s, 360.0);

%% 4. Instantiate 3 Leading RF Satellites + 1 Trailing SAR Satellite
rf_sats = cell(1, 3);
rf_names = {'RF-1 (Lead)', 'RF-2 (East)', 'RF-3 (West)'};
for k = 1:3
    raan_k = mod(RAAN_0 + tc.constell.rf_offsets_deg(k, 1), 360.0);
    nu_k   = mod(nu_0   + tc.constell.rf_offsets_deg(k, 2), 360.0);
    rf_sats{k} = satellite(sc, a, ecc, incl, raan_k, argP, nu_k, ...
        'OrbitPropagator', tc.constell.propagator, 'Name', rf_names{k});
end

% Trailing SAR satellite in same orbital plane lagging by sar_trail_s
dnu_trail = -n_deg_s * tc.constell.sar_trail_s;
nu_sar    = mod(nu_0 + dnu_trail, 360.0);
sar_sat   = satellite(sc, a, ecc, incl, RAAN_0, argP, nu_sar, ...
    'OrbitPropagator', tc.constell.propagator, 'Name', 'SAR-1 (Trailing)');

%% 5. Extract Synchronized ECEF & Geographic States via states()
rf_pos_ecef = zeros(N_t, 3, 3);
rf_vel_ecef = zeros(N_t, 3, 3);
rf_lla      = zeros(N_t, 3, 3);

for k = 1:3
    [p_e, v_e] = states(rf_sats{k}, 'CoordinateFrame', 'ecef');
    rf_pos_ecef(:, :, k) = p_e.';
    rf_vel_ecef(:, :, k) = v_e.';
    rf_lla(:, :, k)      = states(rf_sats{k}, 'CoordinateFrame', 'geographic').';
end

[sar_p_e, sar_v_e] = states(sar_sat, 'CoordinateFrame', 'ecef');
sar_pos_ecef = sar_p_e.';
sar_vel_ecef = sar_v_e.';
sar_lla      = states(sar_sat, 'CoordinateFrame', 'geographic').';

% Ship exact ECEF position & velocity (WGS84)
cfg_wgs.const.Re_eq = tc.const.Re;
cfg_wgs.const.e2    = tc.const.f_flat * (2 - tc.const.f_flat);
ship_pos_ecef = Coordinate_Transform('lla2ecef', ship_lat, ship_lon, ship_alt, cfg_wgs);
ship_vel_ecef = zeros(N_t, 3);
ship_vel_ecef(2:N_t-1, :) = (ship_pos_ecef(3:N_t, :) - ship_pos_ecef(1:N_t-2, :)) / (2 * tc.sim.sample_time_s);
ship_vel_ecef(1, :)   = (ship_pos_ecef(2, :) - ship_pos_ecef(1, :)) / tc.sim.sample_time_s;
ship_vel_ecef(N_t, :) = (ship_pos_ecef(N_t, :) - ship_pos_ecef(N_t-1, :)) / tc.sim.sample_time_s;

%% 6. Exact Access Visibility Checks via satelliteScenario access()
% Note: compute geometric elevation angles directly against moving ship for
% exact per-timestep masks, AND cross-verify ISL & ground windows with access().
rf_elev_deg = zeros(N_t, 3);
for k = 1:3
    for i = 1:N_t
        r_sh = ship_pos_ecef(i, :);
        u_up = r_sh / norm(r_sh);
        los  = rf_pos_ecef(i, :, k) - r_sh;
        rf_elev_deg(i, k) = asind(dot(los / norm(los), u_up));
    end
end
rf_all_vis = all(rf_elev_deg >= tc.constell.rf_min_elev_deg, 2);

% Built-in satelliteScenario access() for ISL (RF-1 -> SAR-1) and SAR window
ac_isl = access(rf_sats{1}, sar_sat);
isl_intv = accessIntervals(ac_isl);
isl_status = intervals_to_mask(isl_intv, times);

ac_rf1_gs = access(rf_sats{1}, gs_target);
ac_sar_gs = access(sar_sat, gs_sar_ref);
sar_intv = accessIntervals(ac_sar_gs);
sar_access_status = intervals_to_mask(sar_intv, times);

% Compute exact SAR-1 incidence angle at the moving true ship vs time
sar_inc_deg = zeros(N_t, 1);
sar_squint_deg = zeros(N_t, 1);
for i = 1:N_t
    r_sh = ship_pos_ecef(i, :);
    u_up = r_sh / norm(r_sh);
    d_v  = sar_pos_ecef(i, :) - r_sh;
    R_i  = norm(d_v);
    sar_inc_deg(i) = acosd(dot(d_v / R_i, u_up));

    v_hat = sar_vel_ecef(i, :) / norm(sar_vel_ecef(i, :));
    sar_squint_deg(i) = asind(dot(-d_v / R_i, v_hat));
end
sar_valid_win = (sar_inc_deg >= tc.sar_task.inc_min_deg) & ...
                (sar_inc_deg <= tc.sar_task.inc_max_deg);

%% 7. Baseline Verification Between 3 RF Satellites (at RF broadside)
b12_km = norm(rf_pos_ecef(i_rf_nom, :, 1) - rf_pos_ecef(i_rf_nom, :, 2)) / 1e3;
b13_km = norm(rf_pos_ecef(i_rf_nom, :, 1) - rf_pos_ecef(i_rf_nom, :, 3)) / 1e3;
b23_km = norm(rf_pos_ecef(i_rf_nom, :, 2) - rf_pos_ecef(i_rf_nom, :, 3)) / 1e3;

%% 8. Pack Scenario Struct
scen.sc               = sc;
scen.rf_sats          = rf_sats;
scen.sar_sat          = sar_sat;
scen.vessel           = vessel;
scen.ac_isl           = ac_isl;
scen.ac_rf1_gs        = ac_rf1_gs;
scen.ac_sar_gs        = ac_sar_gs;
scen.times            = times;
scen.t_vec            = t_vec;
scen.N_t              = N_t;
scen.rf_pos_ecef      = rf_pos_ecef;
scen.rf_vel_ecef      = rf_vel_ecef;
scen.rf_lla           = rf_lla;
scen.sar_pos_ecef     = sar_pos_ecef;
scen.sar_vel_ecef     = sar_vel_ecef;
scen.sar_lla          = sar_lla;
scen.ship_lat         = ship_lat;
scen.ship_lon         = ship_lon;
scen.ship_alt         = ship_alt;
scen.ais_lat          = ais_lat;
scen.ais_lon          = ais_lon;
scen.ship_pos_ecef    = ship_pos_ecef;
scen.ship_vel_ecef    = ship_vel_ecef;
scen.rf_elev_deg      = rf_elev_deg;
scen.rf_all_vis       = rf_all_vis;
scen.isl_status       = isl_status(:);
scen.sar_access_status= sar_access_status(:);
scen.sar_inc_deg      = sar_inc_deg;
scen.sar_squint_deg   = sar_squint_deg;
scen.sar_valid_win    = sar_valid_win;
scen.baselines_km     = [b12_km, b13_km, b23_km];
scen.mean_motion_dps  = n_deg_s;
scen.raan0_deg        = RAAN_0;
scen.cfg_wgs          = cfg_wgs;

end

%% Helper: Convert accessIntervals table -> logical vector over times
function mask = intervals_to_mask(intv_tbl, times)
    mask = false(numel(times), 1);
    if isempty(intv_tbl)
        return;
    end
    for r = 1:height(intv_tbl)
        mask = mask | ((times(:) >= intv_tbl.StartTime(r)) & (times(:) <= intv_tbl.EndTime(r)));
    end
end

%% Helper: Approximate GMST [deg] (Meeus Formula, <0.01 deg accuracy)
function gmst_deg = compute_gmst_deg(dt_utc)
    jd = juliandate(dt_utc);
    D  = jd - 2451545.0;
    T  = D / 36525.0;
    gmst_deg = 280.46061837 + 360.98564736629 * D + ...
               0.000387933 * T^2 - (T^3) / 38710000;
    gmst_deg = mod(gmst_deg, 360.0);
end
