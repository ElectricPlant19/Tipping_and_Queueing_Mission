function [s_rc_comp, moco_info] = Motion_Comp(s_rc, cfg, orb, wf)
%MOTION_COMP Phase Gradient Autofocus (PGA) residual motion compensation.
%   Estimates unknown pulse-to-pulse satellite LOS phase errors directly from
%   the range-compressed SAR data (without needing the true ephemeris!) and
%   applies the inverse phase correction prior to image formation.
%
%   Algorithm (Prominent-Point / Iterative PGA on Range-Compressed Data):
%     1. Select the top K high-SCR range bins containing bright ship scatterers.
%     2. Remove each bin's quadratic azimuth chirp rate (de-ramp in slow time)
%        using the known nominal navigation orbit orb.R0 and orb.veff.
%     3. Estimate the inter-pulse phase gradient via maximum-likelihood
%        weighted cross-correlation:
%            delta_phi(m) = angle( sum_k conj(z_k(m)) * z_k(m+1) )
%     4. Integrate delta_phi(m) and remove mean & linear tilt (preserves
%        absolute ship azimuth position and avoids shifting the image!).
%     5. Iterate and apply exp(-1j * phi_est(m)) to every range bin.

[Nr, M] = size(s_rc);
lambda  = cfg.radar.lambda;
veff    = orb.veff;
R0      = orb.R0;
eta     = orb.eta;                          % [1 x M]

s_rc_comp = s_rc;
phi_total = zeros(1, M);

n_iter = cfg.moco.pga_iterations;
n_bins = cfg.moco.num_prominent_bins;

% Identify range bins with highest slow-time energy (ship scatterers)
bin_energy = sum(abs(s_rc).^2, 2);
[~, sort_idx] = sort(bin_energy, 'descend');
sel_bins = sort_idx(1:min(n_bins, Nr));

% Compute nominal azimuth de-ramp phase for each selected range bin
% Removes known hyperbolic phase so only unknown motion error + constant
% linear Doppler offset (target azimuth position) remains.
R_sel = wf.r_fast(sel_bins);                % [K x 1]
deramp_phase = (4 * pi / lambda) * (sqrt(R_sel.^2 + (veff * eta).^2) - R_sel);

for it = 1:n_iter
    % Extract selected bins and apply current de-ramp
    Z = s_rc_comp(sel_bins, :) .* exp(1j * deramp_phase);

    % Center each range bin's dominant scatterer in Doppler via circular shift
    % (eliminates linear phase slope from off-center azimuth position!)
    Z_dop = fft(Z, M, 2);
    [~, pk_col] = max(abs(Z_dop), [], 2);
    Z_ctr = complex(zeros(size(Z_dop)));
    for k = 1:size(Z_dop, 1)
        Z_ctr(k, :) = circshift(Z_dop(k, :), 1 - pk_col(k));
    end

    % Adaptive window around centered peak in Doppler (suppresses noise/clutter)
    win_half = max(round(M / (2^(it + 1))), 16);
    w_dop = zeros(1, M);
    w_dop(1:win_half) = 1;
    w_dop(M - win_half + 2:M) = 1;
    Z_win = ifft(Z_ctr .* w_dop, M, 2);

    % Maximum-likelihood phase-gradient estimator across all prominent bins
    dphi = angle(sum(conj(Z_win(:, 1:M-1)) .* Z_win(:, 2:M), 1));
    phi_est = [0, cumsum(dphi)];

    % Detrend constant & linear phase (preserves absolute target geolocation)
    p_lin   = polyfit(eta, phi_est, 1);
    phi_est = phi_est - polyval(p_lin, eta);

    % Accumulate & apply correction across ALL range bins
    phi_total = phi_total + phi_est;
    s_rc_comp = s_rc_comp .* exp(-1j * phi_est);
end

%% Compare Estimated Phase Error vs Ground Truth (Diagnostic Only)
true_phi = orb.motion_err_phase_rad;
% Align constant & linear trend of true phase for apples-to-apples RMS metric
p_tr = polyfit(eta, true_phi, 1);
true_phi_dt = true_phi - polyval(p_tr, eta);

% Handle optional sign ambiguity check (detrended residual error)
res_err_rad = phi_total - true_phi_dt;
rms_before  = sqrt(mean(true_phi_dt.^2));
rms_after   = sqrt(mean(res_err_rad.^2));

moco_info.phi_true_rad   = true_phi_dt;
moco_info.phi_est_rad    = phi_total;
moco_info.res_err_rad    = res_err_rad;
moco_info.rms_before_rad = rms_before;
moco_info.rms_after_rad  = rms_after;
moco_info.rms_before_deg = rad2deg(rms_before);
moco_info.rms_after_deg  = rad2deg(rms_after);
moco_info.n_bins_used    = numel(sel_bins);
moco_info.n_iter         = n_iter;

end
