function [s_rc, rc_info] = Range_Compression(D_raw, wf)
%RANGE_COMPRESSION Performs LFM range matched filtering in frequency domain.
%   Correlates each received pulse with the time-reversed conjugate of the
%   transmitted chirp:
%       s_rc(t, eta) = s_rx(t, eta) * conj(s_tx(-t))
%
%   Also returns a zero-padded (oversampled) version optionally used by
%   the Back Projection Algorithm (BPA) for accurate fractional-bin lookup.

Nr = wf.Nr;

% Transform fast-time rows (centered at Nr/2+1) -> unshifted FFT bins
S_raw = fft(ifftshift(D_raw, 1), Nr, 1);

% Multiply by precomputed matched-filter frequency response (with window)
S_rc  = S_raw .* wf.H_rg_fft;

% Transform back to fast-time domain (centered at Nr/2+1)
s_rc  = fftshift(ifft(S_rc, Nr, 1), 1);

rc_info.S_rc_fft = S_rc;
rc_info.Nr       = Nr;
rc_info.r_rel    = wf.r_rel;
rc_info.r_fast   = wf.r_fast;
rc_info.peak     = max(abs(s_rc(:)));

end
