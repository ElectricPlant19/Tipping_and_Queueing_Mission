function [I_rda, rda_info] = Azimuth_Compression(S_rcmc, cfg, orb, wf, rcmc_info)
%AZIMUTH_COMPRESSION Range-Doppler domain azimuth matched filtering.
%   Applies the range-dependent azimuth compression reference function:
%       H_az(f_eta, R) = exp(-1j * pi * f_eta^2 / K_a(R))
%   (Wait: exact hyperbolic phase matching in Doppler domain is
%       exp(+1j * 4*pi*R/lambda * sqrt(1 - (lambda*f_eta/(2*veff))^2))
%   which removes residual quadratic/higher-order azimuth phase accurately.)
%
%   Also maps the focused (azimuth, slant-range) image coordinates to
%   ground-range coordinates for direct comparison with BPA.

[Nr, M] = size(S_rcmc);
lambda  = cfg.radar.lambda;
veff    = orb.veff;
f_eta   = rcmc_info.f_eta;                  % [1 x M]
R_axis  = wf.r_fast(:);                     % [Nr x 1]

%% 1. Azimuth Spectral Window
switch lower(cfg.proc.azimuth_window)
    case 'rect'
        w_az = ones(1, M);
    case 'hamming'
        % Window only over active synthetic-aperture Doppler bandwidth
        mask = abs(f_eta - orb.doppler_centroid_Hz) <= (0.55 * orb.B_doppler);
        w_az = zeros(1, M);
        n_m  = sum(mask);
        if n_m > 4
            w_az(mask) = hamming(n_m).';
            w_az = w_az * (n_m / sum(w_az));
        else
            w_az = hamming(M).';
        end
    case 'hann'
        mask = abs(f_eta - orb.doppler_centroid_Hz) <= (0.55 * orb.B_doppler);
        w_az = zeros(1, M);
        n_m  = sum(mask);
        if n_m > 4
            w_az(mask) = hann(n_m).';
            w_az = w_az * (n_m / sum(w_az));
        else
            w_az = hann(M).';
        end
    otherwise
        error('Azimuth_Compression:UnknownWin', 'Unknown azimuth_window: %s', cfg.proc.azimuth_window);
end

%% 2. Exact Hyperbolic Azimuth Matched Filter (Range-Doppler Domain)
% Echo signal phase for scatterer at range R0 is:
%   phi(eta) = -4*pi/lambda * sqrt(R0^2 + veff^2*eta^2)
% Stationary-phase Fourier transform yields phase:
%   Phi(f_eta) = -4*pi*R0/lambda * sqrt(1 - (lambda*f_eta/(2*veff))^2)
% Removing constant reference phase -4*pi*R0/lambda (already factored out
% in Echo_Generator), the matched filter multiplies by:
%   H_az = exp(+1j * 4*pi*R/lambda * (sqrt(1 - (lambda*f_eta/(2*veff))^2) - 1))
arg_sq = max(1 - (lambda * f_eta / (2 * veff)).^2, 0);
H_phase = (4 * pi * R_axis / lambda) .* (sqrt(arg_sq) - 1);
H_az    = exp(1j * H_phase) .* w_az;

% Match and transform back to slow-time (azimuth) domain
S_foc = S_rcmc .* H_az;
I_rda = fftshift(ifft(ifftshift(S_foc, 2), M, 2), 2);

%% 3. Ground Coordinate Axes for RDA Image
% Note: Because Echo_Generator has negative range slope for approaching
% satellite and positive for receding, azimuth time eta maps to ground
% azimuth coordinate x_az = vg * eta (or veff * eta scaled for curved orbit).
az_axis_m    = orb.eta * orb.vg;            % [1 x M] ground azimuth [m]
rg_slant_m   = wf.r_rel(:);                 % [Nr x 1] relative slant range [m]
rg_ground_m  = rg_slant_m / sind(orb.incidence_deg);

% Store normalized complex image (rows: range, cols: azimuth)
rda_info.az_axis_m   = az_axis_m;
rda_info.rg_slant_m  = rg_slant_m;
rda_info.rg_ground_m = rg_ground_m;
rda_info.peak        = max(abs(I_rda(:)));

end
