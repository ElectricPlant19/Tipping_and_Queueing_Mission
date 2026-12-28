function a_complex = RCS_Model(cfg, orb, ship, pts_ecef_m, normals_ecef_m, pulse_idx)
%RCS_MODEL Physically grounded aspect-, frequency-, and polarization-dependent
%   complex RCS scattering coefficient model for ship point scatterers.
%
%   Computes:
%       a_i(eta_m) = sqrt(sigma_i(k_hat, fc, pol, mechanism)) * exp(1j * phi_i)
%
%   Supported canonical mechanisms:
%     'trihedral'  : Broadside/corner reflector (weak aspect sensitivity)
%     'dihedral'   : Double-bounce hull-deck / waterline edge (strong specular peak)
%     'flat_plate' : Structural facet (cos^p obliquity + rough/specular lobe)
%     'cylinder'   : Vertical mast / funnel / crane (azimuth-invariant)
%     'isotropic'  : Reference point scatterer
%
%   NOTE: Analytical canonical point-target RCS approximation — does not
%   replace full-wave CEM / Physical Optics / SBR electromagnetic solvers.
%
%   Inputs:
%     cfg            : configuration struct
%     orb            : orbit struct from Orbit_Propagator
%     ship           : ship struct from Ship_Generator
%     pts_ecef_m     : [N x 3] scatterer ECEF positions at pulse pulse_idx [m]
%     normals_ecef_m : [N x 3] unit surface normals in ECEF at pulse pulse_idx
%     pulse_idx      : scalar pulse index m in 1..M
%
%   Output:
%     a_complex      : [N x 1] complex scattering coefficient sqrt(sigma)*exp(j*phi)

N = ship.N;

if ~cfg.rcs.enabled
    a_complex = ship.coeff;
    return;
end

rs = orb.pos_ecef(pulse_idx, :);            % [1 x 3] satellite ECEF position
% Unit line-of-sight vector pointing FROM scatterer TOWARD satellite
d_vec = rs - pts_ecef_m;                    % [N x 3]
R_m   = vecnorm(d_vec, 2, 2);
k_hat = d_vec ./ max(R_m, 1.0);             % [N x 3]

% Cosine of local incidence angle relative to surface normal
cos_inc = sum(k_hat .* normals_ecef_m, 2);  % [-1, 1]
abs_cos = abs(cos_inc);

% Polarization scaling factors (canonical analytical approximation)
pol = upper(cfg.rcs.polarization);
switch pol
    case 'VV'
        p_tri = 1.00; p_dih = 0.88; p_plt = 1.00; p_cyl = 1.00;
    case 'HH'
        p_tri = 1.00; p_dih = 1.05; p_plt = 0.92; p_cyl = 0.82;
    case 'HV'
        % Cross-polarization is much weaker on canonical flat/trihedral targets
        p_tri = 0.10; p_dih = 0.28; p_plt = 0.14; p_cyl = 0.12;
    otherwise
        error('RCS_Model:UnknownPol', 'Unknown polarization: %s', pol);
end

% Frequency scaling relative to nominal X-band 9.65 GHz
f_ratio = cfg.radar.fc / 9.65e9;
aspect_strength = cfg.rcs.aspect_strength;  % 0 = isotropic, 1 = full aspect model

sigma_eff = zeros(N, 1);
mech      = ship.mechanism;                 % [N x 1] string array
sigma0    = ship.sigma0_m2;                 % [N x 1] nominal RCS [m^2]

% Vectorized per canonical mechanism
m_tri = (mech == "trihedral");
if any(m_tri)
    % Trihedral stays strong across wide +/-35 deg cone
    g = 0.72 + 0.28 * abs_cos(m_tri).^0.5;
    g = (1 - aspect_strength) + aspect_strength * g;
    sigma_eff(m_tri) = sigma0(m_tri) .* g * (p_tri * f_ratio^2);
end

m_dih = (mech == "dihedral");
if any(m_dih)
    % Double-bounce edge: strong when illuminated near orthogonal to fold
    % plus gentle floor from micro-roughness/secondary facets
    spec = exp(-((1 - abs_cos(m_dih)) / 0.28).^2);
    g = 0.42 + 0.85 * spec;
    g = (1 - aspect_strength) + aspect_strength * g;
    sigma_eff(m_dih) = sigma0(m_dih) .* g * (p_dih * f_ratio);
end

m_plt = (mech == "flat_plate");
if any(m_plt)
    % Faceted metallic hull/deck plate: rough Lambertian + weak specular term
    lam = max(abs_cos(m_plt), 0.15).^1.2;
    spec = 0.55 * exp(-((1 - abs_cos(m_plt)) / 0.16).^2);
    g = 0.45 * lam + spec + 0.18;
    g = (1 - aspect_strength) + aspect_strength * g;
    sigma_eff(m_plt) = sigma0(m_plt) .* g * (p_plt * f_ratio^0.5);
end

m_cyl = (mech == "cylinder");
if any(m_cyl)
    % Vertical cylinder: azimuth invariant, scales gently with grazing angle
    g = 0.78 + 0.22 * (1 - abs_cos(m_cyl)).^0.5;
    g = (1 - aspect_strength) + aspect_strength * g;
    sigma_eff(m_cyl) = sigma0(m_cyl) .* g * (p_cyl * f_ratio^0.5);
end

m_iso = ~(m_tri | m_dih | m_plt | m_cyl);
if any(m_iso)
    sigma_eff(m_iso) = sigma0(m_iso);
end

% Normalize by reference amplitude scale so peak mast matches cfg.ship.amp.mast
% while preserving exact relative RCS dB ratios across components & aspects.
ref_scale = cfg.rcs.amp_norm_scale;
amp_eff   = sqrt(max(sigma_eff, 0)) / ref_scale;

a_complex = amp_eff .* exp(1j * ship.phase);

end
