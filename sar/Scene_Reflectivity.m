function scene = Scene_Reflectivity(cfg, orb, ship)
%SCENE_REFLECTIVITY Prepares ship ground/ENU/ECEF geometry & basis transforms.
%   Continuous K-distributed ocean swell clutter is synthesized directly in
%   Ocean_Clutter_Model.m and injected into the raw SAR echo domain.

pts_sar = ship.pts_sar;
N_ship  = ship.N;

% Basis vectors in ENU: [Azimuth, Ground Range, Up]
B_sar2enu = [orb.t_az_enu(:), orb.t_rg_enu(:), [0; 0; 1]];
pts_enu   = pts_sar * B_sar2enu.';
pts_ecef  = Coordinate_Transform('enu2ecef', pts_enu, ...
    cfg.scene.lat_deg, cfg.scene.lon_deg, cfg.scene.alt_m, cfg);

% Expected zero-Doppler ground-plane layover projection for elevated scatterers
layover_shift_rg = -pts_sar(:, 3) / tand(orb.incidence_deg);
pts_sar_layover  = [pts_sar(:, 1), pts_sar(:, 2) + layover_shift_rg, zeros(N_ship, 1)];

scene.pts_sar         = pts_sar;
scene.pts_sar_layover = pts_sar_layover;
scene.pts_enu         = pts_enu;
scene.pts_ecef        = pts_ecef;
scene.amp             = ship.amp;
scene.phase           = ship.phase;
scene.coeff           = ship.coeff;
scene.is_ship         = true(N_ship, 1);
scene.N_total         = N_ship;
scene.N_ship          = N_ship;
scene.N_ocean         = 0;
scene.ocean_pts_sar   = zeros(0, 3);
scene.B_sar2enu       = B_sar2enu;

end
