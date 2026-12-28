function meas = RF_AIS_Channel(tc, scen, idx_t)
%RF_AIS_CHANNEL Models VHF AIS reception across the 3-satellite RF cluster
%   and produces TDOA/FDOA measurements with physics-based CRLB variance,
%   GPS-disciplined clock jitter, and oscillator frequency error.
%
%   At timestep idx_t:
%     - Link budget: FSPL + ionospheric/pol loss + interference margin
%     - Slant ranges R_i and range rates R_dot_i for satellites i = 1, 2, 3
%     - Exact TOA / FOA including clock jitter & oscillator drift
%     - TDOA pairs: (dt_12, dt_13) = (t_2 - t_1, t_3 - t_1) [s]
%     - FDOA pairs: (df_12, df_13) = (f_2 - f_1, f_3 - f_1) [Hz]
%     - Measurement covariance matrix R [4 x 4] from CRLB + clock/osc error

c      = tc.const.c;
fc     = tc.ais.fc_hz;
lambda = c / fc;
B      = tc.ais.bandwidth_hz;
T_int  = tc.ais.burst_dur_s;
BT     = B * T_int;

p_tx = scen.ship_pos_ecef(idx_t, :);
v_tx = scen.ship_vel_ecef(idx_t, :);

R_m     = zeros(1, 3);
Rdot_ms = zeros(1, 3);
snr_lin = zeros(1, 3);
snr_dB  = zeros(1, 3);
fspl_dB = zeros(1, 3);

Pt_dBm  = 10 * log10(tc.ais.tx_power_w * 1e3);
NF_lin  = 10^(tc.rf.noise_figure_dB / 10);
Pn_W    = tc.const.kB * tc.rf.noise_temp_K * B * NF_lin;
Pn_dBm  = 10 * log10(Pn_W * 1e3);

for k = 1:3
    p_s = scen.rf_pos_ecef(idx_t, :, k);
    v_s = scen.rf_vel_ecef(idx_t, :, k);
    d_v = p_s - p_tx;
    r_k = norm(d_v);
    u_k = d_v / r_k;

    R_m(k)     = r_k;
    Rdot_ms(k) = dot(v_s - v_tx, u_k);

    fspl_dB(k) = 20 * log10(4 * pi * r_k / lambda);
    Pr_dBm     = Pt_dBm + tc.ais.tx_gain_dBi + tc.rf.rx_gain_dBi ...
                 - fspl_dB(k) - tc.rf.atmos_iono_loss_dB - tc.rf.interference_dB;
    snr_dB(k)  = Pr_dBm - Pn_dBm;
    snr_lin(k) = 10^(snr_dB(k) / 10);
end

%% Cramér-Rao Lower Bound (CRLB) for TDOA & FDOA
% Effective RMS bandwidth & duration for rectangular-spectrum GMSK burst
beta_rms = B / sqrt(12);
T_rms    = T_int / sqrt(12);

% Per-satellite thermal TOA & FOA CRLB std
sig_toa_th = 1 ./ (2 * pi * beta_rms * sqrt(2 * BT .* snr_lin));
sig_foa_th = 1 ./ (2 * pi * T_rms    * sqrt(2 * BT .* snr_lin));

% Add GPS-disciplined clock jitter & oscillator stability error
if tc.rf.enable_impairments
    sig_clk = tc.rf.clk_jitter_ns * 1e-9;
    sig_osc = tc.rf.osc_err_hz;
else
    sig_clk = 0;
    sig_osc = 0;
end

sig_toa = hypot(sig_toa_th, sig_clk);       % [1 x 3]
sig_foa = hypot(sig_foa_th, sig_osc);       % [1 x 3]

%% Exact True TOA / FOA + Correlated Noise (Shared Reference Sat 1!)
toa_true = R_m / c;
foa_true = fc * (1 - Rdot_ms / c);

e_toa = sig_toa .* randn(1, 3);
e_foa = sig_foa .* randn(1, 3);

toa_meas = toa_true + e_toa;
foa_meas = foa_true + e_foa;

% Form differential measurements relative to RF-1:
%   z = [dt_12, dt_13, df_12, df_13]^T
dt_12_true = toa_true(2) - toa_true(1);
dt_13_true = toa_true(3) - toa_true(1);
df_12_true = foa_true(2) - foa_true(1);
df_13_true = foa_true(3) - foa_true(1);

z_meas = [ toa_meas(2) - toa_meas(1); ...
           toa_meas(3) - toa_meas(1); ...
           foa_meas(2) - foa_meas(1); ...
           foa_meas(3) - foa_meas(1) ];

% Exact measurement noise covariance R (accounts for shared RF-1 noise!)
v1t = sig_toa(1)^2; v2t = sig_toa(2)^2; v3t = sig_toa(3)^2;
v1f = sig_foa(1)^2; v2f = sig_foa(2)^2; v3f = sig_foa(3)^2;

R_cov = [ v1t + v2t,  v1t,        0,          0; ...
          v1t,        v1t + v3t,  0,          0; ...
          0,          0,          v1f + v2f,  v1f; ...
          0,          0,          v1f,        v1f + v3f ];

meas.idx_t       = idx_t;
meas.t_s         = scen.t_vec(idx_t);
meas.z           = z_meas;
meas.z_true      = [dt_12_true; dt_13_true; df_12_true; df_13_true];
meas.R_cov       = R_cov;
meas.R_m         = R_m;
meas.Rdot_ms     = Rdot_ms;
meas.fspl_dB     = fspl_dB;
meas.snr_dB      = snr_dB;
meas.sig_tdoa_ns = sqrt([v1t+v2t, v1t+v3t]) * 1e9;
meas.sig_fdoa_hz = sqrt([v1f+v2f, v1f+v3f]);

end
