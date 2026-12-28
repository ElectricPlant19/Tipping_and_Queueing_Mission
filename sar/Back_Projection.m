function [I_bpa, bpa_info] = Back_Projection(s_rc, cfg, orb, wf, scene)
%BACK_PROJECTION Time-Domain Back Projection Algorithm (BPA) shared across
%   both the synthetic SAR simulator AND real Capella-15 CPHD validation.
%
%   Standard monostatic simulator mode (uses s_rc, R0, lambda, ground grid):
%       I(x) = sum_{m=1}^{M} w_az(m) * s_rc(2*(R_m(x) - R0)/c, m)
%                                    * exp(+1j * 4*pi*(R_m(x) - R0)/lambda)
%
%   Optional real-CPHD / bistatic mode (activated automatically if present):
%     - orb.rx_pos_ecef, orb.srp_ecef, orb.sc0_hz -> exact bistatic dR_m to SRP
%       and per-pulse SC0_m phase compensation
%     - wf.s_rc_os, wf.dr_os                      -> pre-oversampled FX->delay array
%     - scene.override_grid_ecef, .override_shape -> arbitrary WGS-84/UTM grid

c      = cfg.const.c;
lambda = cfg.radar.lambda;
R0     = orb.R0;
M      = orb.M;
os     = cfg.proc.rc_interp_os;

%% 1. Range-Compressed Oversampled Data
if isfield(wf, 's_rc_os') && ~isempty(wf.s_rc_os)
    % Direct pre-oversampled profile (used by FX-domain real CPHD adapter)
    s_rc_os = wf.s_rc_os;
    Nr_os   = size(s_rc_os, 1);
    dr_os   = wf.dr_os;
else
    Nr    = wf.Nr;
    Nr_os = Nr * os;
    S_rc  = fft(ifftshift(s_rc, 1), Nr, 1);
    S_os  = complex(zeros(Nr_os, M));
    half_hi = floor(Nr / 2);
    half_lo = Nr - half_hi;
    S_os(1:half_lo, :) = S_rc(1:half_lo, :);
    S_os(Nr_os - half_hi + 1:Nr_os, :) = S_rc(Nr - half_hi + 1:Nr, :);
    s_rc_os = fftshift(ifft(S_os, Nr_os, 1), 1) * os;
    dr_os   = wf.range_bin_m / os;
end
center_idx = Nr_os / 2 + 1;

%% 2. Azimuth Window
switch lower(cfg.proc.azimuth_window)
    case 'rect'
        w_az = ones(1, M);
    case 'hamming'
        w_az = hamming(M).';
    case 'hann'
        w_az = hann(M).';
    otherwise
        error('Back_Projection:UnknownWin', 'Unknown azimuth_window: %s', cfg.proc.azimuth_window);
end
w_az = w_az / sum(w_az);

%% 3. Reconstruction Pixel Grid (Local SAR Ground Plane or Override ECEF)
if isfield(scene, 'override_grid_ecef') && ~isempty(scene.override_grid_ecef)
    pts_ecef_grid = scene.override_grid_ecef;
    N_rg   = scene.override_shape(1);
    N_az   = scene.override_shape(2);
    N_pix  = N_rg * N_az;
    az_vec = scene.override_az_vec;
    rg_vec = scene.override_rg_vec;
    dx     = abs(az_vec(2) - az_vec(1));
else
    dx     = cfg.proc.pixel_size_m;
    az_vec = (-cfg.proc.img_extent_az/2 : dx : cfg.proc.img_extent_az/2);
    rg_vec = (-cfg.proc.img_extent_rg/2 : dx : cfg.proc.img_extent_rg/2);
    N_az   = numel(az_vec);
    N_rg   = numel(rg_vec);
    [AZ_grid, RG_grid] = meshgrid(az_vec, rg_vec);
    N_pix = N_rg * N_az;
    pts_sar_grid  = [AZ_grid(:), RG_grid(:), zeros(N_pix, 1)];
    pts_enu_grid  = pts_sar_grid * scene.B_sar2enu.';
    pts_ecef_grid = Coordinate_Transform('enu2ecef', pts_enu_grid, ...
        cfg.scene.lat_deg, cfg.scene.lon_deg, cfg.scene.alt_m, cfg);
end

px = pts_ecef_grid(:, 1);
py = pts_ecef_grid(:, 2);
pz = pts_ecef_grid(:, 3);

%% 4. Coherent Back Projection Sum Across All Slow-Time Pulses
use_bistatic_srp = isfield(orb, 'rx_pos_ecef') && isfield(orb, 'srp_ecef') && isfield(orb, 'sc0_hz');
img_vec = complex(zeros(N_pix, 1));
pos_tx  = orb.pos_ecef;

if use_bistatic_srp
    pos_rx  = orb.rx_pos_ecef;
    pos_srp = orb.srp_ecef;
    sc0_vec = orb.sc0_hz;
    for m = 1:M
        tx_m  = pos_tx(m, :);
        rx_m  = pos_rx(m, :);
        srp_m = pos_srp(m, :);
        R_tx_srp = norm(tx_m - srp_m);
        R_rx_srp = norm(rx_m - srp_m);

        dtx_x = tx_m(1) - px; dtx_y = tx_m(2) - py; dtx_z = tx_m(3) - pz;
        drx_x = rx_m(1) - px; drx_y = rx_m(2) - py; drx_z = rx_m(3) - pz;
        dR_m  = 0.5 * (sqrt(dtx_x.*dtx_x + dtx_y.*dtx_y + dtx_z.*dtx_z) + ...
                       sqrt(drx_x.*drx_x + drx_y.*drx_y + drx_z.*drx_z) - ...
                       R_tx_srp - R_rx_srp);

        fidx  = center_idx + dR_m / dr_os;
        idx0  = floor(fidx);
        frac  = fidx - idx0;
        valid = (idx0 >= 1) & (idx0 < Nr_os);
        idx_c = idx0; idx_c(~valid) = 1;

        col_m = double(s_rc_os(:, m));
        val   = (1 - frac) .* col_m(idx_c) + frac .* col_m(idx_c + 1);
        val(~valid) = 0;

        img_vec = img_vec + (w_az(m) * val) .* exp((1j * 4 * pi * sc0_vec(m) / c) * dR_m);
    end
else
    k_carr = 1j * 4 * pi / lambda;
    for m = 1:M
        dx_m = pos_tx(m, 1) - px;
        dy_m = pos_tx(m, 2) - py;
        dz_m = pos_tx(m, 3) - pz;
        dR_m = sqrt(dx_m.*dx_m + dy_m.*dy_m + dz_m.*dz_m) - R0;

        fidx  = center_idx + dR_m / dr_os;
        idx0  = floor(fidx);
        frac  = fidx - idx0;
        valid = (idx0 >= 1) & (idx0 < Nr_os);
        idx_c = idx0; idx_c(~valid) = 1;

        col_m = s_rc_os(:, m);
        val   = (1 - frac) .* col_m(idx_c) + frac .* col_m(idx_c + 1);
        val(~valid) = 0;

        img_vec = img_vec + (w_az(m) * val) .* exp(k_carr * dR_m);
    end
end

I_bpa = reshape(img_vec, N_rg, N_az);

%% 5. Pack Metadata
bpa_info.az_vec   = az_vec;
bpa_info.rg_vec   = rg_vec;
bpa_info.dx       = dx;
bpa_info.N_az     = N_az;
bpa_info.N_rg     = N_rg;
bpa_info.peak     = max(abs(I_bpa(:)));
bpa_info.dr_os    = dr_os;
bpa_info.Nr_os    = Nr_os;
bpa_info.c_const  = c;

end
