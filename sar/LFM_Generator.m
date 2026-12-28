function wf = LFM_Generator(cfg, orb)
%LFM_GENERATOR Generates the complex baseband LFM chirp waveform and grids.
%   Transmitted baseband signal:
%       s_tx(t) = w(t) * exp(1j * pi * Kr * t^2)
%   where Kr = B / Tp is the chirp rate.
%
%   Defines the range-gated fast-time window centered at t0 = 2*R0/c with
%   sufficient guard margin so that no echo wraps around during FFT-based
%   exact fractional-delay synthesis or matched filtering.

c  = cfg.const.c;
B  = cfg.radar.B;
Tp = cfg.radar.Tp;
Kr = cfg.radar.Kr;
fs = cfg.radar.fs;
dt = 1 / fs;

%% 1. Fast-Time Receive Window Sizing
% Need enough span for: scene swath + chirp duration + max RCM + guards
swath_time = 2 * cfg.rx.swath_slant_m / c;
rcm_time   = 2 * orb.RCM_max_m / c;
T_rx_min   = Tp + swath_time + rcm_time + 2 * cfg.rx.guard_time_s;

% Choose convenient FFT-friendly even number of samples
Nr = 2^nextpow2(ceil(T_rx_min * fs));
% Keep Nr compact if nextpow2 jumped unnecessarily high while still safe
Nr_alt = ceil(T_rx_min * fs / 64) * 64;
if Nr_alt < 0.75 * Nr
    Nr = Nr_alt;
end

t_rel  = ((0:Nr-1).' - Nr/2) * dt;          % Relative fast time [s], centered at 0
t0     = 2 * orb.R0 / c;                    % Reference round-trip delay [s]
t_fast = t0 + t_rel;                        % Absolute fast time [s]
r_rel  = (c / 2) * t_rel;                   % Relative slant range [m]
r_fast = orb.R0 + r_rel;                    % Absolute slant range [m]

% Frequency axis corresponding to fft(x, [], 1) (unshifted)
f_r = ((-Nr/2):(Nr/2 - 1)).' * (fs / Nr);
f_r_fft = ifftshift(f_r);

%% 2. Transmitted Baseband LFM Pulse (Centered at t_rel = 0)
in_pulse = abs(t_rel) <= Tp / 2;
switch lower(cfg.radar.window_tx)
    case 'rect'
        w_tx = double(in_pulse);
    case 'tukey'
        w_tx = zeros(Nr, 1);
        idx_p = find(in_pulse);
        w_tx(idx_p) = tukeywin(numel(idx_p), 0.15);
    otherwise
        error('LFM_Generator:UnknownWindow', 'Unknown window_tx: %s', cfg.radar.window_tx);
end

s_tx = w_tx .* exp(1j * pi * Kr * t_rel.^2);
% Normalize energy so matched-filter peak amplitude of unit scatterer = 1.0
E_tx = sum(abs(s_tx).^2);
s_tx_fft = fft(ifftshift(s_tx), Nr, 1);

%% 3. Range Matched-Filter Frequency Response (with Optional Window)
switch lower(cfg.proc.range_window)
    case 'rect'
        w_rg = ones(Nr, 1);
    case 'hamming'
        w_rg = zeros(Nr, 1);
        band_mask = abs(f_r) <= (B / 2);
        n_band = sum(band_mask);
        w_rg(band_mask) = hamming(n_band);
        % Normalize window to preserve peak gain of unit-amplitude scatterer
        w_rg = w_rg * (n_band / sum(w_rg));
    case 'hann'
        w_rg = zeros(Nr, 1);
        band_mask = abs(f_r) <= (B / 2);
        n_band = sum(band_mask);
        w_rg(band_mask) = hann(n_band);
        w_rg = w_rg * (n_band / sum(w_rg));
    otherwise
        error('LFM_Generator:UnknownRangeWin', 'Unknown range_window: %s', cfg.proc.range_window);
end
w_rg_fft = ifftshift(w_rg);

% Matched filter H(f) = conj(S_tx(f)) / E_tx * W_rg(f)
% Note: because E_tx = sum(|s_tx|^2) = (1/Nr)*sum(|S_tx|^2), dividing by E_tx
% makes a unit scatterer compress to exact peak magnitude ~1.0 (before window).
H_rg_fft = (conj(s_tx_fft) / E_tx) .* w_rg_fft;

%% 4. Pack Output Struct
wf.dt       = dt;
wf.fs       = fs;
wf.Nr       = Nr;
wf.Tp       = Tp;
wf.B        = B;
wf.Kr       = Kr;
wf.TBP      = B * Tp;                       % Time-bandwidth product
wf.t0       = t0;
wf.t_rel    = t_rel;
wf.t_fast   = t_fast;
wf.r_rel    = r_rel;
wf.r_fast   = r_fast;
wf.f_r      = f_r;
wf.f_r_fft  = f_r_fft;
wf.s_tx     = s_tx;
wf.s_tx_fft = s_tx_fft;
wf.E_tx     = E_tx;
wf.H_rg_fft = H_rg_fft;
wf.w_rg     = w_rg;
wf.range_bin_m = (c / 2) * dt;

end
