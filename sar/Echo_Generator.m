function [D_ship, echo_info] = Echo_Generator(cfg, orb, wf, ship, use_true_orbit)
%ECHO_GENERATOR Simulates raw complex baseband SAR echoes D_ship(t, eta)
%   for the discrete 3D ship point targets with full operational realism:
%     - Aspect-, frequency-, and polarization-dependent RCS per pulse
%     - Two-way tapered antenna pattern with boresight pointing jitter
%     - Optional true perturbed satellite orbit (for motion error / PGA demo)
%     - Optional 6-DOF ship translation & roll/pitch/yaw rotation per pulse
%     - Exact WGS84 ECEF slant range & Fourier-shift LFM chirp synthesis
%
%   Note: Continuous distributed ocean clutter is synthesized separately
%   via Ocean_Clutter_Model.m and added prior to Channel_Model.m.

if nargin < 5 || isempty(use_true_orbit)
    use_true_orbit = false;
end

c      = cfg.const.c;
lambda = cfg.radar.lambda;
R0     = orb.R0;
M      = orb.M;
Nr     = wf.Nr;
N      = ship.N;

if use_true_orbit && cfg.moco.enable_motion_err
    pos_sat = orb.pos_ecef_true;
else
    pos_sat = orb.pos_ecef;
end

fr_fft  = wf.f_r_fft;
stx_fft = wf.s_tx_fft;

% Active passband frequencies only (s_tx_fft is negligible outside)
active_f = abs(fr_fft) <= (0.56 * cfg.radar.B);
fr_act   = fr_fft(active_f);
k_rg_f   = -1j * 4 * pi * fr_act / c;       % [Nr_act x 1]
k_carr   = -1j * 4 * pi / lambda;

S_act = complex(zeros(numel(fr_act), M));

% Keep a copy of orbit struct with selected trajectory for Antenna/RCS calls
orb_eval = orb;
orb_eval.pos_ecef = pos_sat;

% Track mean RCS & antenna gain diagnostics across aperture
rcs_amp_accum = zeros(1, N);
gain_accum    = 0.0;
az_shift_m    = 0.0;

if ~cfg.ship_motion.enabled
    %% Fast Vectorized Stationary Ship Path
    [pts_ecef, normals_ecef, ~] = Ship_Motion_Model(cfg, orb_eval, ship, round(M/2));

    % Compute two-way antenna pattern [M x N]
    gain_2way = Antenna_Model(cfg, orb_eval, pts_ecef);
    gain_accum = mean(gain_2way(:));

    % Sample aspect-dependent RCS across a coarse slow-time grid and interpolate
    % (exact to <0.001 dB because aspect changes smoothly by <0.5 deg across aperture!)
    n_rcs_grid = min(M, 17);
    g_idx = round(linspace(1, M, n_rcs_grid));
    a_grid = complex(zeros(n_rcs_grid, N));
    for kg = 1:n_rcs_grid
        a_grid(kg, :) = RCS_Model(cfg, orb_eval, ship, pts_ecef, normals_ecef, g_idx(kg)).';
    end
    a_all = interp1(g_idx, a_grid, 1:M, 'linear');
    rcs_amp_accum = mean(abs(a_all), 1);

    % Exact Euclidean slant range and active-band Fourier-shift echo synthesis
    scat_batch = 64;
    for i1 = 1:scat_batch:N
        i2  = min(i1 + scat_batch - 1, N);
        nb  = i2 - i1 + 1;
        p_b = pts_ecef(i1:i2, :);
        g_b = gain_2way(:, i1:i2);
        a_b = a_all(:, i1:i2);

        R_b = zeros(M, nb);
        for k = 1:nb
            dx = pos_sat(:, 1) - p_b(k, 1);
            dy = pos_sat(:, 2) - p_b(k, 2);
            dz = pos_sat(:, 3) - p_b(k, 3);
            R_b(:, k) = sqrt(dx.*dx + dy.*dy + dz.*dz);
        end

        dR_b    = R_b - R0;
        A_b     = (g_b .* ((R0 ./ R_b).^2)) .* a_b;
        ph_carr = A_b .* exp(k_carr * dR_b);

        for k = 1:nb
            dr_col = dR_b(:, k).';
            ph_col = ph_carr(:, k).';
            S_act  = S_act + exp(k_rg_f * dr_col) .* ph_col;
        end
    end
else
    %% Per-Pulse Rigid-Body Moving & Rotating Ship Path (Item F)
    % Vectorized matrix-vector BLAS accumulation per pulse m
    for m = 1:M
        [pts_m, norms_m, m_info] = Ship_Motion_Model(cfg, orb_eval, ship, m);
        if m == round(M/2)
            az_shift_m = m_info.az_shift_m;
            v_radial   = m_info.v_radial_mps;
        end

        g_m = Antenna_Model(cfg, orb_eval, pts_m, m);     % [1 x N]
        a_m = RCS_Model(cfg, orb_eval, ship, pts_m, norms_m, m).'; % [1 x N]
        rcs_amp_accum = rcs_amp_accum + abs(a_m);
        gain_accum    = gain_accum + mean(g_m);

        dx = pos_sat(m, 1) - pts_m(:, 1);
        dy = pos_sat(m, 2) - pts_m(:, 2);
        dz = pos_sat(m, 3) - pts_m(:, 3);
        R_m  = sqrt(dx.*dx + dy.*dy + dz.*dz);          % [N x 1]
        dR_m = R_m - R0;

        ph_m = (g_m.' .* ((R0 ./ R_m).^2) .* a_m.') .* exp(k_carr * dR_m); % [N x 1]
        S_act(:, m) = exp(k_rg_f * dR_m.') * ph_m;
    end
    rcs_amp_accum = rcs_amp_accum / M;
    gain_accum    = gain_accum / M;
    echo_info.v_radial_mps = v_radial;
end

% Embed active band into full spectrum, multiply by LFM chirp spectrum, IFFT
S_rx = complex(zeros(Nr, M));
S_rx(active_f, :) = S_act;
S_rx   = S_rx .* stx_fft;
D_ship = fftshift(ifft(S_rx, Nr, 1), 1);

echo_info.used_true_orbit   = use_true_orbit;
echo_info.mean_two_way_gain = gain_accum;
echo_info.mean_rcs_amp      = rcs_amp_accum;
echo_info.az_shift_theory_m = az_shift_m;
echo_info.D_ship_peak       = max(abs(D_ship(:)));

end
