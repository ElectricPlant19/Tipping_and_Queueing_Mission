%% TEST_REALSAR_CAPELLA  Test our Back-Projection SAR processor on REAL
%  unprocessed X-band satellite phase-history data (Capella-15, North Sea)
%  and quantitatively verify against Capella's official processed GEO TIFF.
%
%  Dataset: CAPELLA_C15_SM_CPHD_VV_20250313220946_20250313220950
%    - Satellite : Capella-15 (monostatic X-band, 9.65 GHz, 200 MHz BW, VV)
%    - Mode      : Stripmap, right-looking, 26.15 deg incidence
%    - Location  : North Sea (53.782 N, 0.281 E) — moving ship + Kelvin wake
%    - Format    : NGA CPHD 1.1.0, DomainType = FX, CI4 (big-endian int16 I/Q)

clear; clc; close all;
addpath(genpath(fileparts(mfilename('fullpath'))));
t_start = tic;

c_light = 299792458.0;
hae_m   = 39.0905;          % Exact WGS-84 sea surface height from c15.xml [m]
Nr      = 6400;             % Samples per pulse from c15.xml
N_pvp   = 45575;            % Total pulses in full collect
m1      = 32331;            % First downloaded pulse (1-based)
M_dl    = 8000;             % Number of downloaded pulses
m2      = m1 + M_dl - 1;

fprintf('=== Real Unprocessed Satellite SAR Verification (Capella-15) ===\n');

%% 1. Load Target WGS-84 Location & Official Reference GEO Chip
load('real_data/target_loc.mat', 'lat', 'lon', 'E', 'N', 'e0', 'n0', 'dx', 'chip', 'r_px', 'c_px');
fprintf('[1/5] Official ship chip loaded: %d x %d (dx = %.3f m) at (%.5f N, %.5f E)\n', ...
    size(chip,1), size(chip,2), dx, lat, lon);

%% 2. Parse Real CPHD PVP Block (Exact Satellite Ephemeris & Freq Grid)
fid = fopen('real_data/c15.pvp', 'rb', 'ieee-be');
pvp_all = fread(fid, [33, N_pvp], 'double');
fclose(fid);

% Subset downloaded pulses (keep every 2nd pulse for fast crisp focusing)
% Wait: verify Doppler bandwidth so stride=2 has zero aliasing!
stride = 2;
idx_m  = m1:stride:m2;
M      = numel(idx_m);

txT   = pvp_all(1,     idx_m);
txPos = pvp_all(2:4,   idx_m).';            % [M x 3] ECEF [m]
rxPos = pvp_all(9:11,  idx_m).';            % [M x 3] ECEF [m]
srp   = pvp_all(15:17, idx_m).';            % [M x 3] ECEF [m]
ampSF = pvp_all(18,    idx_m);              % [1 x M]
sc0   = pvp_all(30,    idx_m);              % [1 x M] start freq [Hz]
scss  = pvp_all(31,    idx_m);              % [1 x M] freq step [Hz]
tdTropo = pvp_all(28,  idx_m);              % [1 x M] two-way tropo delay to SRP [s]

fprintf('[2/5] Parsed PVP: %d pulses (stride=%d), T_ap=%.3f s, PRF_eff=%.1f Hz\n', ...
    M, stride, txT(end)-txT(1), (M-1)/(txT(end)-txT(1)));

%% 3. Read Real Unprocessed FX Phase-History Signal Block (CI4 = big-endian int16 I/Q)
fid = fopen('real_data/c15_ship_8000.sig', 'rb', 'ieee-be');
raw_i16 = fread(fid, [2 * Nr, M_dl], 'int16=>single');
fclose(fid);

col_sel = 1:stride:M_dl;
I_ch = raw_i16(1:2:end, col_sel);
Q_ch = raw_i16(2:2:end, col_sel);
S_fx = complex(I_ch, Q_ch) .* single(ampSF); % [Nr x M] scaled complex FX data
clear raw_i16 I_ch Q_ch;

fprintf('[3/5] Loaded real FX signal: [%d x %d], peak=%.3e, rms=%.3e\n', ...
    size(S_fx,1), size(S_fx,2), max(abs(S_fx(:))), rms(abs(S_fx(:))));

%% 4. Range Compression (Windowed FX -> Oversampled Delay Profile)
% Zero-pad 4x for sub-decimeter range-bin lookup in Back Projection
os_fac = 4;
Nr_os  = 2^nextpow2(os_fac * Nr);           % 32768
w_rg   = single(hamming(Nr));
w_rg   = w_rg * (Nr / sum(w_rg));
w_az   = hamming(M).';
w_az   = w_az / sum(w_az);

df_med = median(scss);
dR_bin = c_light / (2 * Nr_os * df_med);    % Slant-range bin spacing [m]
fprintf('      FFT size Nr_os=%d, dR_bin=%.4f m, BW=%.2f MHz\n', ...
    Nr_os, dR_bin, Nr * df_med / 1e6);

% Precompute range-compressed profiles (shifted so dR=0 sits at Nr_os/2 + 1)
% Note: In MATLAB, ifft computes sum S(k)*exp(+j*2*pi*k*n/Nr_os)/Nr_os.
% CPHD SGN=+1 has signal exp(-j*4*pi*(sc0 + k*df)*dR/c), so IFFT focuses +dR at +n!
S_win = S_fx .* w_rg;
clear S_fx;
% Store raw FX magnitude preview for plotting before clearing
% Actually compute quick FX summary from S_win
fx_preview = abs(S_win(1:16:end, 1:8:end));

s_rc_os = fftshift(ifft(S_win, Nr_os, 1), 1) * single(Nr_os / Nr);
clear S_win;
ctr_idx = Nr_os / 2 + 1;

%% 5. Build Exact WGS-84 UTM-31N Pixel Grid Matching Capella GEO TIFF
% Sample a 600m x 600m patch centered on the ship with 1.5m spacing (401x401)
grid_half_m = 290.0;
grid_step_m = 1.5;
e_vec = E + (-grid_half_m:grid_step_m:grid_half_m);
n_vec = N + (grid_half_m:-grid_step_m:-grid_half_m); % Top = North (image rows!)
[Eg, Ng] = meshgrid(e_vec, n_vec);
[Ny, Nx] = size(Eg);
N_pix    = Ny * Nx;

% Exact WGS-84 UTM Zone 31N -> Lat/Lon -> ECEF (at HAE = 39.09 m)
[Lat_g, Lon_g] = utm31n_to_lla(Eg(:), Ng(:));
cfg_wgs.const.Re_eq = 6378137.0;
f_fl = 1 / 298.257223563;
cfg_wgs.const.e2 = f_fl * (2 - f_fl);
pix_ecef = Coordinate_Transform('lla2ecef', Lat_g, Lon_g, hae_m * ones(N_pix, 1), cfg_wgs);

px = single(pix_ecef(:, 1));
py = single(pix_ecef(:, 2));
pz = single(pix_ecef(:, 3));

% Reuse the EXACT SAME Back_Projection.m function as the simulator!
cfg_bp = SAR_Config();
cfg_bp.proc.azimuth_window = 'hamming';
cfg_bp.proc.rc_interp_os   = os_fac;

orb_bp.M           = M;
orb_bp.R0          = norm(txPos(round(M/2), :) - srp(round(M/2), :));
orb_bp.pos_ecef    = txPos;
orb_bp.rx_pos_ecef = rxPos;
orb_bp.srp_ecef    = srp;
orb_bp.sc0_hz      = sc0;

wf_bp.s_rc_os = s_rc_os;
wf_bp.dr_os   = dR_bin;

scene_bp.override_grid_ecef = pix_ecef;
scene_bp.override_shape     = [Ny, Nx];
scene_bp.override_az_vec    = e_vec - E;
scene_bp.override_rg_vec    = n_vec - N;

fprintf('[4/5] Calling shared Back_Projection.m on [%d x %d] UTM grid x %d real pulses...\n', ...
    Ny, Nx, M);
t_bp = tic;
[I_bpa, ~] = Back_Projection([], cfg_bp, orb_bp, wf_bp, scene_bp);
fprintf('      Shared Back_Projection.m complete in %.2f s!\n', toc(t_bp));

%% 6. Co-Register & Quantitatively Verify Against Capella Official GEO TIFF
% Extract exact matching UTM chip from c15_official_geo.tif using interp2
e_off = e0 + ((1:size(chip,2)) - 0.5 + (min(round(c_px-300),1) - 1)) * dx;
% Recompute exact UTM coords of chip pixels from saved target_loc.mat
c_cols = max(1, c_px-300):c_px+300;
r_rows = max(1, r_px-300):r_px+300;
r_rows = r_rows(1:size(chip,1));
c_cols = c_cols(1:size(chip,2));
e_chip = e0 + (c_cols - 0.5) * dx;
n_chip = n0 - (r_rows - 0.5) * dx;
[Ec, Nc] = meshgrid(e_chip, n_chip);
I_ref = interp2(Ec, Nc, double(chip), Eg, Ng, 'linear', 0);

% Convert both to normalized dB intensity
bpa_mag = abs(I_bpa);
ref_mag = abs(I_ref);
bpa_dB  = 20 * log10(bpa_mag / max(bpa_mag(:)) + 1e-6);
ref_dB  = 20 * log10(ref_mag / max(ref_mag(:)) + 1e-6);

% 2D Normalized Cross-Correlation (NCC) on dynamic-range-clipped dB images
A = max(bpa_dB, -35); A = A - mean(A(:));
B = max(ref_dB, -35); B = B - mean(B(:));
ncc_dB = sum(A(:) .* B(:)) / sqrt(sum(A(:).^2) * sum(B(:).^2));

% Also compute correlation on smoothed envelopes (robust to single-look speckle phase)
k_s = ones(5,5)/25;
As = conv2(max(bpa_dB, -35), k_s, 'same'); As = As - mean(As(:));
Bs = conv2(max(ref_dB, -35), k_s, 'same'); Bs = Bs - mean(Bs(:));
ncc_smooth = sum(As(:) .* Bs(:)) / sqrt(sum(As(:).^2) * sum(Bs(:).^2));

% Measure exact global translation offset via 2D FFT cross-correlation on
% smoothed dB images (separates pure registration bias from focusing quality)
FA = fft2(As); FB = fft2(Bs);
xc2 = real(ifft2(FA .* conj(FB)));
[xc_max, li_xc] = max(xc2(:));
[ry, cx] = ind2sub(size(xc2), li_xc);
if ry > Ny/2, ry = ry - Ny - 1; else, ry = ry - 1; end
if cx > Nx/2, cx = cx - Nx - 1; else, cx = cx - 1; end
reg_shift_e_m = cx * grid_step_m;
reg_shift_n_m = -ry * grid_step_m;
ncc_coreg = xc_max / sqrt(sum(As(:).^2) * sum(Bs(:).^2));

% Also compute correlation after aligning by (ry, cx)
A_al = circshift(max(bpa_dB, -35), [-ry, -cx]);
A_al_sm = conv2(A_al, k_s, 'same');

% Compute raw-grid & co-registered peak ship location comparison
bpa_sm = conv2(bpa_mag.^2, ones(7,7)/49, 'same');
ref_sm = conv2(ref_mag.^2, ones(7,7)/49, 'same');
[~, ib] = max(bpa_sm(:)); [rb, cb] = ind2sub(size(bpa_sm), ib);
[~, ir] = max(ref_sm(:)); [rr, cr] = ind2sub(size(ref_sm), ir);
peak_err_m = hypot((cb - cr) * grid_step_m, (rb - rr) * grid_step_m);

% Sea clutter ENL in homogeneous corner patch
sea_bpa = bpa_mag(1:80, 1:80).^2;
sea_ref = ref_mag(1:80, 1:80).^2;
enl_bpa = (mean(sea_bpa(:))^2) / max(var(sea_bpa(:)), 1e-18);
enl_ref = (mean(sea_ref(:))^2) / max(var(sea_ref(:)), 1e-18);

% Peak SCR
scr_bpa_dB = 10 * log10(max(bpa_mag(:).^2) / mean(sea_bpa(:)));
scr_ref_dB = 10 * log10(max(ref_mag(:).^2) / mean(sea_ref(:)));

fprintf('\n=====================================================================\n');
fprintf('  REAL UNPROCESSED SATELLITE SAR VERIFICATION — CAPELLA-15 (NORTH SEA)\n');
fprintf('=====================================================================\n');
fprintf('  Collect ID          : CAPELLA_C15_SM_CPHD_VV_20250313220946_20250313220950\n');
fprintf('  Real data processed : %d pulses x %d freq samples (FX, 200 MHz, 9.65 GHz)\n', M, Nr);
fprintf('  Target location     : %.5f deg N, %.5f deg E (HAE = %.2f m)\n', lat, lon, hae_m);
fprintf('  Grid                : %d x %d UTM-31N pixels (%.2f m spacing)\n', Ny, Nx, grid_step_m);
fprintf('  TDTropoSRP (1-way)  : %.2f m\n', median(tdTropo)*c_light/2);
fprintf('---------------------------------------------------------------------\n');
fprintf('  2D NCC (raw UTM)    : %.3f (smooth)\n', ncc_smooth);
fprintf('  2D NCC (co-reg)     : %.3f (smooth, after shift [%.1f E, %.1f N] m)\n', ...
    ncc_coreg, reg_shift_e_m, reg_shift_n_m);
fprintf('  Ship peak offset    : %.2f m (raw UTM, ours vs official Capella GEO)\n', peak_err_m);
fprintf('  Sea ENL             : %.2f (ours) vs %.2f (official)\n', enl_bpa, enl_ref);
fprintf('  Peak SCR            : %.2f dB (ours) vs %.2f dB (official)\n', scr_bpa_dB, scr_ref_dB);
fprintf('=====================================================================\n\n');

%% 7. Export Side-by-Side Verification Figure
fig_vis = 'on';
if strcmpi(getenv('MATLAB_BATCH_MODE'), '1'), fig_vis = 'off'; end

f = figure('Name', 'Real Capella-15 CPHD Verification', ...
    'Color', 'w', 'Position', [40, 60, 1420, 520], 'Visible', fig_vis);
tl = tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');

ax1 = nexttile(tl);
imagesc(ax1, 20*log10(fx_preview / max(fx_preview(:)) + 1e-6));
colormap(ax1, parula); clim(ax1, [-20, 0]); colorbar(ax1);
title(ax1, '1. Raw Unprocessed FX Data');
xlabel(ax1, 'Slow-Time Pulse (decim.)'); ylabel(ax1, 'Freq Bin (decim.)');

x_rel = e_vec - E;
y_rel = n_vec - N;

ax2 = nexttile(tl);
imagesc(ax2, x_rel, y_rel, bpa_dB);
axis(ax2, 'xy'); axis(ax2, 'equal'); axis(ax2, 'tight');
set(ax2, 'YDir', 'normal');
colormap(ax2, gray); clim(ax2, [-35, 0]); colorbar(ax2);
xlabel(ax2, 'East Offset (m)'); ylabel(ax2, 'North Offset (m)');
title(ax2, sprintf('2. OUR BPA Output (SCR = %.1f dB)', scr_bpa_dB));

ax3 = nexttile(tl);
imagesc(ax3, x_rel, y_rel, ref_dB);
axis(ax3, 'xy'); axis(ax3, 'equal'); axis(ax3, 'tight');
set(ax3, 'YDir', 'normal');
colormap(ax3, gray); clim(ax3, [-35, 0]); colorbar(ax3);
xlabel(ax3, 'East Offset (m)'); ylabel(ax3, 'North Offset (m)');
title(ax3, sprintf('3. Capella OFFICIAL GEO (SCR = %.1f dB)', scr_ref_dB));

% Panel 4: Co-Registered RGB Overlay (Red = Ours aligned, Cyan = Official)
ax4 = nexttile(tl);
An = min(max((A_al + 32) / 32, 0), 1);
Bn = min(max((ref_dB + 32) / 32, 0), 1);
rgb_ov = cat(3, An, Bn, Bn);
image(ax4, x_rel, y_rel, rgb_ov);
axis(ax4, 'xy'); axis(ax4, 'equal'); axis(ax4, 'tight');
set(ax4, 'YDir', 'normal');
xlabel(ax4, 'East Offset (m)'); ylabel(ax4, 'North Offset (m)');
title(ax4, sprintf('4. Co-Reg Overlay (NCC = %.2f)', ncc_coreg));

sgtitle(tl, 'Real Unprocessed Spaceborne SAR Validation — Capella-15 X-Band North Sea Ship + Kelvin Wake', ...
    'FontWeight', 'bold', 'FontSize', 12);

out_png = fullfile(pwd, 'real_data', 'real_vs_official_capella.png');
exportgraphics(f, out_png, 'Resolution', 150);
fprintf('Saved verification plot: %s\n', out_png);
fprintf('=== Total Runtime: %.2f s ===\n', toc(t_start));

%% Helper: Exact WGS-84 UTM Zone 31N -> Lat/Lon [deg]
function [lat_d, lon_d] = utm31n_to_lla(E, N)
    a = 6378137.0; f = 1/298.257223563; e2 = f*(2-f); ep2 = e2/(1-e2);
    k0 = 0.9996; lon0 = 3.0;
    x = E - 500000.0; y = N;
    M_arc = y / k0;
    mu = M_arc / (a*(1 - e2/4 - 3*e2^2/64 - 5*e2^3/256));
    e1 = (1 - sqrt(1-e2))/(1 + sqrt(1-e2));
    phi1 = mu + (3*e1/2 - 27*e1^3/32)*sin(2*mu) + ...
           (21*e1^2/16 - 55*e1^4/32)*sin(4*mu) + (151*e1^3/96)*sin(6*mu);
    N1 = a ./ sqrt(1 - e2*sin(phi1).^2);
    T1 = tan(phi1).^2;
    C1 = ep2*cos(phi1).^2;
    R1 = a*(1-e2) ./ (1 - e2*sin(phi1).^2).^1.5;
    D  = x ./ (N1*k0);
    lat_d = rad2deg(phi1 - (N1.*tan(phi1)./R1).*(D.^2/2 - ...
            (5 + 3*T1 + 10*C1 - 4*C1.^2 - 9*ep2).*D.^4/24));
    lon_d = lon0 + rad2deg((D - (1 + 2*T1 + C1).*D.^3/6 + ...
            (5 - 2*C1 + 28*T1 - 3*C1.^2 + 8*ep2 + 24*T1.^2).*D.^5/120) ./ cos(phi1));
end
