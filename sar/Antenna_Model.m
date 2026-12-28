function gain_2way = Antenna_Model(cfg, orb, target_ecef, pulse_idx)
%ANTENNA_MODEL Computes normalized two-way antenna field pattern gain.
%   Models a planar rectangular aperture (La x Wa) with either uniform or
%   cosine-pedestal illumination taper steered along orb.boresight_ecef.
%
%   Calling modes:
%     gain_2way = Antenna_Model(cfg, orb, target_ecef)            -> [M x N]
%     gain_2way = Antenna_Model(cfg, orb, target_ecef, pulse_idx) -> [1 x N]

La     = cfg.radar.La;
Wa     = cfg.radar.Wa;
lambda = cfg.radar.lambda;
taper  = lower(cfg.radar.antenna_taper);

if nargin >= 4 && ~isempty(pulse_idx)
    pulses = pulse_idx;
else
    pulses = 1:orb.M;
end

nP = numel(pulses);
N  = size(target_ecef, 1);

if ~cfg.sim.enable_antenna
    gain_2way = ones(nP, N);
    return;
end

gain_2way = zeros(nP, N);

for k = 1:nP
    m  = pulses(k);
    rs = orb.pos_ecef(m, :);
    vs = orb.vel_ecef(m, :);
    b  = orb.boresight_ecef(m, :);

    u_az = vs - dot(vs, b) * b;
    u_az = u_az / norm(u_az);
    u_el = cross(b, u_az);
    u_el = u_el / norm(u_el);

    d_vec = target_ecef - rs;
    R_m   = vecnorm(d_vec, 2, 2);
    u_los = d_vec ./ max(R_m, 1.0);

    u_az_arg = (La / lambda) * (u_los * u_az.');
    u_el_arg = (Wa / lambda) * (u_los * u_el.');

    if strcmp(taper, 'cosine')
        % Cosine-on-pedestal (-10 dB edge taper): lower sidelobes than sinc
        g_az = 0.35 * sinc(u_az_arg) + 0.65 * 0.5 * (sinc(u_az_arg - 0.5) + sinc(u_az_arg + 0.5));
        g_el = 0.35 * sinc(u_el_arg) + 0.65 * 0.5 * (sinc(u_el_arg - 0.5) + sinc(u_el_arg + 0.5));
        % Normalize boresight peak to 1.0
        g_peak = 0.35 + 0.65 * sinc(0.5);
        g_az = g_az / g_peak;
        g_el = g_el / g_peak;
    else
        g_az = sinc(u_az_arg);
        g_el = sinc(u_el_arg);
    end

    gain_2way(k, :) = ((g_az .* g_el).^2).';
end

end
