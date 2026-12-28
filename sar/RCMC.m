function [S_rcmc, rcmc_info] = RCMC(s_rc, cfg, orb, wf)
%RCMC Range Cell Migration Correction in the Range-Doppler domain.
%   Transforms range-compressed data into (range, Doppler frequency),
%   computes the exact quadratic Range Cell Migration trajectory for each
%   range bin and Doppler frequency:
%       delta_R(f_eta, R_ref) = (lambda^2 * R_ref * f_eta^2) / (8 * veff^2)
%   and shifts energy back to constant range using 8-tap windowed sinc
%   interpolation.

[Nr, M] = size(s_rc);
lambda  = cfg.radar.lambda;
veff    = orb.veff;
PRF     = cfg.radar.PRF;
dr      = wf.range_bin_m;

% Azimuth FFT: slow-time -> Doppler frequency (0 Hz centered at M/2 + 1)
S_rd  = fftshift(fft(ifftshift(s_rc, 2), M, 2), 2);
f_eta = ((-M/2):(M/2 - 1)) * (PRF / M);

% Range axis (absolute slant range for each bin)
R_axis = wf.r_fast(:);                      % [Nr x 1]

% Precompute 8-tap Hamming-windowed sinc interpolation kernel
half_K = 4;                                 % 8-tap kernel (-3..+4 around floor)
S_rcmc = complex(zeros(Nr, M));

% RCM shift in meters (and range bins) for each (range, Doppler) cell
% Positive dR means target migrated to larger slant range at f_eta != 0,
% so we sample S_rd at index (r_idx + shift_bins).
coeff_d = (lambda^2 .* f_eta.^2) / (8 * veff^2);   % [1 x M]

for m = 1:M
    dR_vec     = R_axis * coeff_d(m);       % [Nr x 1] shift [m]
    shift_bins = dR_vec / dr;               % [Nr x 1] shift [bins]
    src_idx    = (1:Nr).' + shift_bins;     % [Nr x 1] fractional source index
    base_idx   = floor(src_idx);
    frac       = src_idx - base_idx;

    col_out = complex(zeros(Nr, 1));
    w_sum   = zeros(Nr, 1);
    for k = (1 - half_K):half_K
        idx_k = base_idx + k;
        valid = (idx_k >= 1) & (idx_k <= Nr);
        idx_c = min(max(idx_k, 1), Nr);
        dx    = frac - k;
        % Hamming-windowed sinc kernel
        w_k   = sinc(dx) .* (0.54 + 0.46 * cos(pi * dx / half_K));
        w_k   = w_k .* double(valid);
        col_out = col_out + S_rd(idx_c, m) .* w_k;
        w_sum   = w_sum + w_k;
    end
    nz = abs(w_sum) > 1e-6;
    col_out(nz) = col_out(nz) ./ w_sum(nz);
    S_rcmc(:, m) = col_out;
end

rcmc_info.f_eta     = f_eta;
rcmc_info.max_rcm_m = max(R_axis) * max(coeff_d);
rcmc_info.max_bins  = rcmc_info.max_rcm_m / dr;

end
