function ship = Ship_Generator(cfg)
%SHIP_GENERATOR Generates a 3D ship modeled as discrete radar point scatterers
%   with physical canonical RCS values (sigma0 [m^2]), surface normals, and
%   scattering mechanisms ('flat_plate', 'dihedral', 'trihedral', 'cylinder').

rng(cfg.sim.rng_seed);

L  = cfg.ship.length_m;
B  = cfg.ship.beam_m;
H  = cfg.ship.hull_height_m;
Hs = cfg.ship.super_height_m;
Hb = cfg.ship.bridge_height_m;
Hm = cfg.ship.mast_height_m;

a_hull   = cfg.ship.amp.hull;
a_super  = cfg.ship.amp.super;
a_bridge = cfg.ship.amp.bridge;
a_mast   = cfg.ship.amp.mast;
a_deck   = cfg.ship.amp.deck;

s_hull   = cfg.rcs.sigma0.hull;
s_wl     = cfg.rcs.sigma0.waterline;
s_super  = cfg.rcs.sigma0.super;
s_bridge = cfg.rcs.sigma0.bridge;
s_mast   = cfg.rcs.sigma0.mast;
s_deck   = cfg.rcs.sigma0.deck;

x_bow_start = 0.16 * L;
half_beam = @(x) (B/2) .* ( ...
    (x <= x_bow_start) .* 1.0 + ...
    (x >  x_bow_start) .* max(0.0, 1 - ((x - x_bow_start) / (L/2 - x_bow_start)).^1.55) );

pts   = [];
norms = [];
amps  = [];
sig0  = [];
comp  = strings(0, 1);
mech  = strings(0, 1);

    function add_pts(X, Y, Z, amp_val, sig_val, label, mech_type, nx, ny, nz)
        X = X(:); Y = Y(:); Z = Z(:);
        n = numel(X);
        if nargin < 8
            nx = zeros(n, 1); ny = zeros(n, 1); nz = ones(n, 1);
        else
            if isscalar(nx), nx = repmat(nx, n, 1); end
            if isscalar(ny), ny = repmat(ny, n, 1); end
            if isscalar(nz), nz = repmat(nz, n, 1); end
            nx = nx(:); ny = ny(:); nz = nz(:);
        end
        n_vec = [nx, ny, nz];
        n_vec = n_vec ./ max(vecnorm(n_vec, 2, 2), 1e-9);
        pts   = [pts;   X, Y, Z]; %#ok<AGROW>
        norms = [norms; n_vec]; %#ok<AGROW>
        amps  = [amps;  repmat(amp_val, n, 1)]; %#ok<AGROW>
        sig0  = [sig0;  repmat(sig_val, n, 1)]; %#ok<AGROW>
        comp  = [comp;  repmat(string(label), n, 1)]; %#ok<AGROW>
        mech  = [mech;  repmat(string(mech_type), n, 1)]; %#ok<AGROW>
    end

%% 1. Hull Sides & Deck Perimeter
nx_hull = 28;
xh = linspace(-L/2, x_bow_start, nx_hull);
yb_h = half_beam(xh);

% Waterline (hull-sea double bounce dihedral!)
add_pts(xh,  yb_h, repmat(0.6, 1, nx_hull), 0.90*a_hull, s_wl,   "Hull", "dihedral", 0,  1, 0.25);
add_pts(xh, -yb_h, repmat(0.6, 1, nx_hull), 0.90*a_hull, s_wl,   "Hull", "dihedral", 0, -1, 0.25);
% Mid-hull plates
add_pts(xh,  yb_h, repmat(0.55*H, 1, nx_hull), 0.93*a_hull, s_hull, "Hull", "flat_plate", 0,  1, 0.05);
add_pts(xh, -yb_h, repmat(0.55*H, 1, nx_hull), 0.93*a_hull, s_hull, "Hull", "flat_plate", 0, -1, 0.05);
% Deck sheer line (dihedral lip)
add_pts(xh,  yb_h, repmat(H, 1, nx_hull), a_hull, 1.15*s_hull, "Hull", "dihedral", 0,  0.8, 0.6);
add_pts(xh, -yb_h, repmat(H, 1, nx_hull), a_hull, 1.15*s_hull, "Hull", "dihedral", 0, -0.8, 0.6);

% Longitudinal deck inner framing
xd_in = linspace(-0.46*L, 0.12*L, 12);
add_pts(xd_in,  0.55*B/2*ones(size(xd_in)), H*ones(size(xd_in)), 0.72*a_hull, 0.6*s_hull, "Hull", "flat_plate", 0, 0, 1);
add_pts(xd_in, -0.55*B/2*ones(size(xd_in)), H*ones(size(xd_in)), 0.72*a_hull, 0.6*s_hull, "Hull", "flat_plate", 0, 0, 1);

%% 2. Converging Bow
nx_bow = 14;
xb = linspace(x_bow_start + 0.02*L, L/2 - 0.01*L, nx_bow);
yb_b = half_beam(xb);
dy_dx = -1.55 * (B/2) * (((xb - x_bow_start)/(L/2 - x_bow_start)).^0.55) / (L/2 - x_bow_start);
for z_lvl = [0.8, 0.55*H, H + 0.4]
    amp_b = a_hull * (0.9 + 0.15 * (z_lvl / (H + 0.4)));
    m_type = "flat_plate"; if z_lvl < 1.0, m_type = "dihedral"; end
    add_pts(xb,  yb_b, repmat(z_lvl, 1, nx_bow), amp_b, s_hull, "Bow", m_type, -dy_dx,  ones(size(xb)), 0.15);
    add_pts(xb, -yb_b, repmat(z_lvl, 1, nx_bow), amp_b, s_hull, "Bow", m_type, -dy_dx, -ones(size(xb)), 0.15);
end
for x_fc = [0.24*L, 0.32*L, 0.40*L]
    yf = linspace(-0.85*half_beam(x_fc), 0.85*half_beam(x_fc), 5);
    add_pts(repmat(x_fc, size(yf)), yf, repmat(H + 0.5, size(yf)), a_hull, s_hull, "Bow", "flat_plate", 0, 0, 1);
end
ptC_body = [L/2, 0.0, H + 0.7];
add_pts(ptC_body(1), ptC_body(2), ptC_body(3), 1.15 * a_hull, 1.35 * s_hull, "Bow", "trihedral", 0.7, 0, 0.7);

%% 3. Wider Flat Stern Transom
yst = linspace(-B/2, B/2, 9);
zst = linspace(0.8, H, 4);
[YS, ZS] = meshgrid(yst, zst);
add_pts(repmat(-L/2, size(YS)), YS, ZS, a_hull, s_hull, "Stern", "dihedral", -1, 0, 0.25);

ptA_body = [-L/2, B/2, H];
add_pts(ptA_body(1), ptA_body(2), ptA_body(3), 1.10 * a_hull, 1.30 * s_hull, "Stern", "trihedral", -0.6, 0.6, 0.5);

%% 4. Central Stepped Superstructure
xs_vals = linspace(-0.24*L, 0.02*L, 7);
ys_vals = linspace(-0.34*B, 0.34*B, 6);
[XSp, YSp] = meshgrid(xs_vals, ys_vals);
edge_mask = (XSp == xs_vals(1)) | (XSp == xs_vals(end)) | ...
            (YSp == ys_vals(1)) | (YSp == ys_vals(end));
add_pts(XSp(edge_mask), YSp(edge_mask), repmat(Hs, sum(edge_mask(:)), 1), a_super, s_super, "Superstructure", "dihedral", 0, 0.5, 0.85);
add_pts(XSp(edge_mask), YSp(edge_mask), repmat(0.5*(H+Hs), sum(edge_mask(:)), 1), 0.9*a_super, 0.85*s_super, "Superstructure", "flat_plate", 0, 1, 0.2);

%% 5. Bridge (Dense Elevated Cluster)
xb_vals = linspace(-0.14*L, -0.02*L, 6);
yb_vals = linspace(-0.38*B,  0.38*B, 7);
[XBr, YBr] = meshgrid(xb_vals, yb_vals);
add_pts(XBr(:), YBr(:), repmat(Hb, numel(XBr), 1), a_bridge, s_bridge, "Bridge", "dihedral", 0, 0.3, 0.95);
yb_fw = linspace(-0.38*B, 0.38*B, 7);
add_pts(repmat(-0.02*L, size(yb_fw)), yb_fw, repmat(0.5*(Hs+Hb), size(yb_fw)), 0.95*a_bridge, 0.9*s_bridge, "Bridge", "flat_plate", 0.95, 0, 0.3);

%% 6. Radar Mast (Strong Isolated Trihedral Peak + Cylindrical Support)
mast_x = -0.08 * L;
mast_y =  0.0;
zm_support = linspace(Hb + 1.0, Hm - 2.0, 4);
add_pts(repmat(mast_x, size(zm_support)), repmat(mast_y, size(zm_support)), zm_support, 0.70*a_mast, 0.55*s_mast, "Mast", "cylinder", 0, 1, 0);
ptB_body = [mast_x, mast_y, Hm];
add_pts(ptB_body(1), ptB_body(2), ptB_body(3), 1.45 * a_mast, 2.10 * s_mast, "Mast", "trihedral", 0, 0.7, 0.7);

%% 7. Deck Structures (Cargo Hatches, Funnel, Cranes)
hatch_centers_x = [0.09*L, 0.19*L];
for hcx = hatch_centers_x
    xhc = linspace(hcx - 0.032*L, hcx + 0.032*L, 4);
    yhc = linspace(-0.22*B, 0.22*B, 4);
    [XHC, YHC] = meshgrid(xhc, yhc);
    add_pts(XHC(:), YHC(:), repmat(H + 1.8, numel(XHC), 1), a_deck, s_deck, "Deck", "flat_plate", 0, 0, 1);
end

xf_vals = linspace(-0.22*L, -0.17*L, 3);
yf_vals = linspace(-0.14*B,  0.14*B, 3);
[XFn, YFn] = meshgrid(xf_vals, yf_vals);
add_pts(XFn(:), YFn(:), repmat(Hs + 2.4, numel(XFn), 1), 1.15*a_deck, 1.3*s_deck, "Deck", "cylinder", 0, 1, 0);

x_aft = linspace(-0.41*L, -0.29*L, 5);
y_aft = linspace(-0.25*B,  0.25*B, 4);
[XA, YA] = meshgrid(x_aft, y_aft);
aft_edge = (XA == x_aft(1)) | (XA == x_aft(end)) | (YA == y_aft(1)) | (YA == y_aft(end));
add_pts(XA(aft_edge), YA(aft_edge), repmat(H + 1.4, sum(aft_edge(:)), 1), a_deck, s_deck, "Deck", "flat_plate", 0, 0, 1);

for cx = [0.04*L, -0.34*L]
    add_pts([cx, cx], [0, 0], [H + 2.5, H + 4.5], 1.25*a_deck, 1.4*s_deck, "Deck", "cylinder", 0, 1, 0);
end

%% 8. Deduplicate Near-Coincident Points
[~, uniq_idx] = unique(round(pts, 3), 'rows', 'stable');
pts   = pts(uniq_idx, :);
norms = norms(uniq_idx, :);
amps  = amps(uniq_idx);
sig0  = sig0(uniq_idx);
comp  = comp(uniq_idx);
mech  = mech(uniq_idx);

[~, idxA] = min(vecnorm(pts - ptA_body, 2, 2));
[~, idxB] = min(vecnorm(pts - ptB_body, 2, 2));
[~, idxC] = min(vecnorm(pts - ptC_body, 2, 2));

%% 9. Scattering Phases
N = size(pts, 1);
if cfg.ship.random_phase
    phases = 2 * pi * rand(N, 1);
else
    phases = zeros(N, 1);
end
phases(idxB) = 0.0;

%% 10. Rotate Ship Body Frame -> SAR Ground Frame
hdg = deg2rad(cfg.ship.heading_deg);
Rz  = [ cos(hdg), -sin(hdg), 0; ...
        sin(hdg),  cos(hdg), 0; ...
        0,         0,        1 ];
pts_sar = (pts * Rz.') + [cfg.ship.center_az_m, cfg.ship.center_rg_m, 0];

%% 11. Ship Hull Polygon in SAR Ground Frame
x_poly = [linspace(-L/2, L/2, 40), linspace(L/2, -L/2, 40)];
y_poly = [half_beam(linspace(-L/2, L/2, 40)), -half_beam(linspace(L/2, -L/2, 40))];
hull_poly_body = [x_poly(:), y_poly(:), zeros(numel(x_poly), 1)];
hull_poly_sar  = (hull_poly_body * Rz.') + [cfg.ship.center_az_m, cfg.ship.center_rg_m, 0];

%% 12. Pack Output Struct
ship.pts_body      = pts;
ship.normals_body  = norms;
ship.pts_sar       = pts_sar;
ship.amp           = amps;
ship.sigma0_m2     = sig0;
ship.phase         = phases;
ship.coeff         = amps .* exp(1j * phases);
ship.component     = comp;
ship.mechanism     = mech;
ship.N             = N;
ship.idx_A         = idxA;
ship.idx_B         = idxB;
ship.idx_C         = idxC;
ship.hull_poly_sar = hull_poly_sar(:, 1:2);
ship.labels_unique = ["Hull", "Bow", "Stern", "Superstructure", "Bridge", "Mast", "Deck"];

end
