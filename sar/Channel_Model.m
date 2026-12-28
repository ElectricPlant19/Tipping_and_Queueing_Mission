function [D_out, ch] = Channel_Model(cfg, orb, wf, D_clean)
%CHANNEL_MODEL Models realistic SAR propagation, receiver, and ADC effects:
%   1. Two-way free-space propagation + atmospheric attenuation link budget
%   2. Analog IF system bandwidth limitation (anti-aliasing bandpass filter)
%   3. Pulse timing / synchronization jitter & LO oscillator phase noise
%   4. Receiver thermal noise (kB * T0 * B * NF)
%   5. Uniform I/Q ADC quantization with AGC headroom & SQNR reporting

rng(cfg.sim.rng_seed + 707);

[Nr, M] = size(D_clean);
D_out   = D_clean;

%% 1. Physical Link Budget (Free-Space 1/R^4 + System + Atmospheric Loss)
G_lin      = 10^(cfg.radar.G_dBi / 10);
NF_lin     = 10^(cfg.radar.NF_dB / 10);
L_sys_lin  = 10^(cfg.radar.losses_dB / 10);
L_atm_lin  = 10^(cfg.radar.atmos_loss_dB / 10);
R0         = orb.R0;
lambda     = cfg.radar.lambda;

Pr_1m2     = (cfg.radar.Pt * G_lin^2 * lambda^2 * 1.0) / ...
             ((4*pi)^3 * R0^4 * L_sys_lin * L_atm_lin);
P_noise    = cfg.const.kB * cfg.radar.T0 * cfg.radar.fs * NF_lin;
SNR_raw_1m2_dB = 10 * log10(Pr_1m2 / P_noise);
G_rg_dB    = 10 * log10(wf.TBP);
G_az_dB    = 10 * log10(orb.M * 0.7);
SNR_img_1m2_dB = SNR_raw_1m2_dB + G_rg_dB + G_az_dB;

%% 2. Two-Way Atmospheric Amplitude Attenuation (Relative Ref)
% Note: 1/R^2 spreading already applied per scatterer in Echo_Generator.
% Here we track atmospheric attenuation in dB for link-budget fidelity.
ch.atmos_loss_dB = cfg.radar.atmos_loss_dB;

%% 3. Analog IF System Bandwidth Limitation
if cfg.rx.enable_bw_limit
    f_r_fft = wf.f_r_fft;
    half_bw = cfg.rx.if_bw_hz / 2;
    % Smooth 6th-order Butterworth-like frequency roll-off
    H_if = 1 ./ sqrt(1 + (abs(f_r_fft) ./ half_bw).^12);
    S_f  = fft(ifftshift(D_out, 1), Nr, 1) .* H_if;
    D_out = fftshift(ifft(S_f, Nr, 1), 1);
end

%% 4. Pulse Timing / Synchronization Jitter & LO Phase Noise
if cfg.rx.enable_timing_err
    dt_jit  = cfg.rx.timing_jitter_s * randn(1, M);     % Per-pulse timing [s]
    dphi_lo = deg2rad(cfg.rx.phase_noise_deg) * randn(1, M);
    % Apply fractional timing shift in range-frequency domain + LO phase
    S_f = fft(ifftshift(D_out, 1), Nr, 1);
    S_f = S_f .* exp(-1j * 2 * pi * wf.f_r_fft * dt_jit) .* exp(1j * dphi_lo);
    D_out = fftshift(ifft(S_f, Nr, 1), 1);
    ch.timing_rms_ns   = std(dt_jit) * 1e9;
    ch.phase_noise_deg = rad2deg(std(dphi_lo));
else
    ch.timing_rms_ns   = 0.0;
    ch.phase_noise_deg = 0.0;
end

%% 5. Receiver Thermal Noise
if cfg.sim.enable_noise
    sigma_n = 10^(-cfg.rx.raw_snr_dB / 20);
    noise   = (sigma_n / sqrt(2)) * (randn(Nr, M) + 1j * randn(Nr, M));
    D_out   = D_out + noise;
else
    sigma_n = 0.0;
end

%% 6. ADC Uniform I/Q Quantization (with AGC Full-Scale Headroom)
if cfg.rx.enable_quant
    bits  = cfg.rx.adc_bits;
    n_lvl = 2^bits;
    % Compute AGC scale over active received swath samples (avoids empty guard rows)
    act_mask = abs(D_out(:)) > 0.15 * std(abs(D_out(:)));
    if any(act_mask)
        sig_I = std(real(D_out(act_mask)));
        sig_Q = std(imag(D_out(act_mask)));
    else
        sig_I = std(real(D_out(:)));
        sig_Q = std(imag(D_out(:)));
    end
    sig_r = max(sig_I, sig_Q);
    V_fs  = cfg.rx.adc_clip_sigma * sig_r;  % Full-scale half-range [AGC]
    lsb   = (2 * V_fs) / n_lvl;

    q_func = @(x) max(min(round(x / lsb) * lsb, V_fs - lsb), -V_fs);
    D_q    = q_func(real(D_out)) + 1j * q_func(imag(D_out));

    err_q  = D_q - D_out;
    p_sig  = mean(abs(D_out(:)).^2);
    p_err  = mean(abs(err_q(:)).^2);
    sqnr_dB = 10 * log10(max(p_sig, 1e-18) / max(p_err, 1e-18));
    clip_pct = 100 * mean((abs(real(D_out(:))) >= V_fs) | (abs(imag(D_out(:))) >= V_fs));

    D_out = D_q;
    ch.adc_bits      = bits;
    ch.sqnr_dB       = sqnr_dB;
    ch.clip_pct      = clip_pct;
    ch.V_fs          = V_fs;
    ch.sample_quant_err = real(err_q(1:min(Nr,200), 1:min(M,200)));
else
    ch.adc_bits      = Inf;
    ch.sqnr_dB       = Inf;
    ch.clip_pct      = 0.0;
    ch.V_fs          = Inf;
    ch.sample_quant_err = 0;
end

%% 7. Pack Metadata
ch.Pr_1m2_W        = Pr_1m2;
ch.P_noise_W       = P_noise;
ch.SNR_raw_1m2_dB  = SNR_raw_1m2_dB;
ch.G_rg_dB         = G_rg_dB;
ch.G_az_dB         = G_az_dB;
ch.SNR_img_1m2_dB  = SNR_img_1m2_dB;
ch.sim_sigma_n     = sigma_n;
ch.sim_raw_snr_dB  = cfg.rx.raw_snr_dB;

end
