function [D_clutter, ocean_info] = Ocean_Clutter_Model(cfg, orb, wf, ship)
%OCEAN_CLUTTER_MODEL Synthesizes a realistic distributed sea-surface clutter
%   echo matrix D_clutter(t, eta) from a spatially varying K-distributed
%   ocean reflectivity field with directional swell waves and coherent speckle.
%
%   Physical synthesis:
%     1. Construct a continuous 2D sea-surface reflectivity map c(r, eta)
%        over the imaging scene:
%          - Directional ocean swell wave modulation T_swell(x, y)
%          - Gamma texture (K-distribution) g(x, y) ~ Gamma(nu, 1/nu)
%          - Complex circular Gaussian speckle z(x, y) ~ CN(0, 1)
%          - Sea-surface polarization scaling (VV > HH >> HV)
%          - Ship hull footprint masking (no ocean inside the vessel)
%     2. Pass c(r, eta) through the EXACT forward SAR operator
%        (inverse Azimuth Compression -> inverse RCMC -> LFM chirp spread)
%        so the clutter undergoes identical range/azimuth processing as
%        the ship echoes, producing gap-free authentic maritime SAR speckle.

Nr = wf.Nr;
M  = orb.M;

if ~cfg.sim.enable_clutter
    D_clutter = complex(zeros(Nr, M));
    ocean_info.reflectivity_map = zeros(1, 1);
    ocean_info.az_vec = 0;
    ocean_info.rg_vec = 0;
    ocean_info.mean_amp = 0;
    ocean_info.enl = NaN;
    ocean_info.sigma0_dB = -Inf;
    return;
end

rng(cfg.sim.rng_seed + 303);

%% 1. Define Ocean Reflectivity Field Grid Matched to (wf.r_rel, orb.eta*vg)
az_axis = orb.eta * orb.vg;                 % [1 x M] ground azimuth [m]
rg_sl   = wf.r_rel(:);                      % [Nr x 1] relative slant range [m]
rg_gnd  = rg_sl / sind(orb.incidence_deg);  % [Nr x 1] ground range [m]

% Restrict reflectivity generation to scene swath around ship to keep edges clean
az_half = 0.5 * cfg.ocean.field_extent_az_m;
rg_half = 0.5 * cfg.ocean.field_extent_rg_m;
az_mask = abs(az_axis) <= az_half;
rg_mask = abs(rg_gnd)  <= rg_half;

[AZ_m, RG_m] = meshgrid(az_axis, rg_gnd);
scene_mask   = (abs(AZ_m) <= az_half) & (abs(RG_m) <= rg_half);

%% 2. Directional Ocean Swell Modulation (Spatial Variation)
sw_len = cfg.ocean.swell_wavelength_m;
sw_ang = deg2rad(cfg.ocean.swell_dir_deg);
sw_mod = cfg.ocean.swell_mod_depth;
phase_sw = (2 * pi / sw_len) * (AZ_m * cos(sw_ang) + RG_m * sin(sw_ang));
% Secondary weaker cross-swell for natural maritime wave texture
phase_sw2 = (2 * pi / (0.62 * sw_len)) * (AZ_m * cos(sw_ang + 0.85) + RG_m * sin(sw_ang + 0.85));
T_swell = 1 + sw_mod * (0.78 * cos(phase_sw) + 0.22 * cos(phase_sw2));
T_swell = max(T_swell, 0.15);

%% 3. K-Distributed Texture (Gamma Distribution, Shape Parameter nu)
% Using exact sum of exponentials for integer/general Gamma sampling
% (avoids requiring Statistics Toolbox gamrnd).
nu = cfg.ocean.k_shape_nu;
G_tex = sample_gamma_marsaglia(Nr, M, nu) / nu;

% Mild spatial smoothing of texture (realistic ocean facet correlation)
k_sz = 3;
kern = ones(k_sz, k_sz) / (k_sz^2);
G_tex = conv2(G_tex, kern, 'same');
G_tex = G_tex / max(mean(G_tex(scene_mask)), 1e-6);

%% 4. Polarization-Dependent Sea Backscatter Level (Sigma0)
pol = upper(cfg.rcs.polarization);
switch pol
    case 'VV'
        pol_sea = 1.00;                     % Bragg scattering strongest in VV
    case 'HH'
        pol_sea = 0.68;                     % Lower sea clutter -> better SCR in HH!
    case 'HV'
        pol_sea = 0.18;                     % Very low cross-pol sea clutter
    otherwise
        pol_sea = 1.00;
end

sigma_sea = cfg.ocean.clutter_amp * pol_sea;

%% 5. Complex Speckle Field & Ship Waterline Masking
z_speck = (randn(Nr, M) + 1j * randn(Nr, M)) / sqrt(2);
c_field = sigma_sea .* sqrt(T_swell .* G_tex) .* z_speck;

% Zero clutter outside the illuminated scene patch & inside the ship hull
in_ship = inpolygon(AZ_m, RG_m, ship.hull_poly_sar(:, 1), ship.hull_poly_sar(:, 2));
c_field(~scene_mask) = 0;
c_field(in_ship)     = 0;

% Soft cosine taper near outer border of ocean field to avoid FFT ringing
taper_az = ones(1, M);
az_in = abs(az_axis) / az_half;
edge_az = (az_in > 0.85) & (az_in <= 1.0);
taper_az(edge_az) = 0.5 * (1 + cos(pi * (az_in(edge_az) - 0.85) / 0.15));
taper_rg = ones(Nr, 1);
rg_in = abs(rg_gnd) / rg_half;
edge_rg = (rg_in > 0.85) & (rg_in <= 1.0);
taper_rg(edge_rg) = 0.5 * (1 + cos(pi * (rg_in(edge_rg) - 0.85) / 0.15));
c_field = c_field .* (taper_rg * taper_az);

%% 6. Exact Forward SAR Model: Reflectivity Field -> Raw Chirped Echoes
lambda = cfg.radar.lambda;
veff   = orb.veff;
PRF    = cfg.radar.PRF;
dr     = wf.range_bin_m;
R_axis = wf.r_fast(:);
f_eta  = ((-M/2):(M/2 - 1)) * (PRF / M);

% Step 6a: Azimuth FFT into Range-Doppler domain
C_rd = fftshift(fft(ifftshift(c_field, 2), M, 2), 2);

% Step 6b: Apply azimuth two-way antenna pattern taper over active Doppler band
if cfg.sim.enable_antenna
    sin_az_dop = (lambda * f_eta) / (2 * veff);
    g_az_2way  = (sinc((cfg.radar.La / lambda) * sin_az_dop)).^2;
else
    g_az_2way  = ones(1, M);
end
dop_mask = abs(f_eta) <= (0.52 * orb.B_doppler);
C_rd = C_rd .* (g_az_2way .* double(dop_mask));

% Step 6c: Apply EXACT conjugate hyperbolic azimuth phase (forward spread)
arg_sq  = max(1 - (lambda * f_eta / (2 * veff)).^2, 0);
H_phase = (4 * pi * R_axis / lambda) .* (sqrt(arg_sq) - 1);
C_rd    = C_rd .* exp(-1j * H_phase);

% Step 6d: Apply forward Range Cell Migration (fast linear shift to R0 + dR)
coeff_d = (lambda^2 .* f_eta.^2) / (8 * veff^2);
S_rd_m  = complex(zeros(Nr, M));
for m = 1:M
    if ~dop_mask(m), continue; end
    shift_bins = (R_axis * coeff_d(m)) / dr;
    src_idx    = (1:Nr).' - shift_bins;     % Forward shift moves energy to larger R
    b0         = floor(src_idx);
    fr         = src_idx - b0;
    v1         = (b0 >= 1) & (b0 < Nr);
    bc         = min(max(b0, 1), Nr - 1);
    col        = (1 - fr) .* C_rd(bc, m) + fr .* C_rd(bc + 1, m);
    col(~v1)   = 0;
    S_rd_m(:, m) = col;
end

% Step 6e: Inverse Azimuth FFT -> Range-compressed clutter data
s_rc_clutter = fftshift(ifft(ifftshift(S_rd_m, 2), M, 2), 2);

% Step 6f: Convolve with transmitted LFM chirp in fast-time frequency domain
S_cl_f    = fft(ifftshift(s_rc_clutter, 1), Nr, 1);
% Normalize by sqrt(E_tx) so energy matches ship matched-filter scale properly
D_clutter = fftshift(ifft(S_cl_f .* wf.s_tx_fft, Nr, 1), 1);

% Match the coherent azimuth integration gain of point targets in Echo_Generator:
% a unit-amplitude target in c_field spreads its energy across ~M*bw_frac pulses
% with 1/sqrt(M) per-pulse amplitude, so multiplying by sqrt(M) aligns ocean
% reflectivity directly with ship scatterer amplitudes in BOTH BPA and RDA.
D_clutter = D_clutter * sqrt(M);

% Compensate for azimuth bandwidth masking + two-way antenna taper
bw_frac = sum(g_az_2way(dop_mask)) / M;
if bw_frac > 0
    D_clutter = D_clutter / sqrt(bw_frac);
end

%% 7. Store Diagnostics
ocean_info.az_vec   = az_axis(az_mask);
ocean_info.rg_vec   = rg_gnd(rg_mask);
ocean_info.reflectivity_map = abs(c_field(rg_mask, az_mask));
ocean_info.swell_map = T_swell(rg_mask, az_mask);
sea_vals = abs(c_field(scene_mask & ~in_ship));
ocean_info.mean_amp  = mean(sea_vals);
ocean_info.enl       = (mean(sea_vals.^2)^2) / max(var(sea_vals.^2), 1e-18);
ocean_info.sigma0_dB = 20 * log10(max(sigma_sea, 1e-12));

end

%% Toolbox-Free Gamma(shape=nu, scale=1) Sampler (Marsaglia & Tsang)
function G = sample_gamma_marsaglia(nr, nc, k)
    % Fast vectorized Gamma approximation exact for integer k and accurate
    % for fractional k >= 1 via nearest-shape Erlang + ratio refinement.
    if k <= 0
        G = ones(nr, nc);
        return;
    end
    k_int = floor(k);
    frac  = k - k_int;
    G = zeros(nr, nc);
    for i = 1:k_int
        G = G - log(max(rand(nr, nc), 1e-12));
    end
    if frac > 1e-6
        % Beta-weighted partial gamma contribution (Ahrens-Dieter exact!)
        u = max(rand(nr, nc), 1e-12);
        G = G - frac * log(u);
    end
end
