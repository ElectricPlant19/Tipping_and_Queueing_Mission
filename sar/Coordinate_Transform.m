function out = Coordinate_Transform(mode, varargin)
%COORDINATE_TRANSFORM Exact WGS84 coordinate transformations (ECI/ECEF/ENU).
%
%   Supported modes:
%     ecef = Coordinate_Transform('lla2ecef', lat_deg, lon_deg, alt_m, cfg)
%     R    = Coordinate_Transform('enu2ecef_rot', lat_deg, lon_deg)
%     ecef = Coordinate_Transform('enu2ecef', enu_xyz, lat_deg, lon_deg, alt_m, cfg)
%     enu  = Coordinate_Transform('ecef2enu', ecef_xyz, lat_deg, lon_deg, alt_m, cfg)
%     eci  = Coordinate_Transform('ecef2eci', ecef_xyz, gmst_rad)
%     ecef = Coordinate_Transform('eci2ecef', eci_xyz, gmst_rad)
%
%   Vector arrays may be [N x 3] or [3 x N]; output matches input orientation.

switch lower(mode)
    case 'lla2ecef'
        lat_deg = varargin{1};
        lon_deg = varargin{2};
        alt_m   = varargin{3};
        cfg     = varargin{4};
        a  = cfg.const.Re_eq;
        e2 = cfg.const.e2;
        sin_lat = sind(lat_deg);
        cos_lat = cosd(lat_deg);
        sin_lon = sind(lon_deg);
        cos_lon = cosd(lon_deg);
        N = a ./ sqrt(1 - e2 .* sin_lat.^2);
        x = (N + alt_m) .* cos_lat .* cos_lon;
        y = (N + alt_m) .* cos_lat .* sin_lon;
        z = (N .* (1 - e2) + alt_m) .* sin_lat;
        out = [x(:), y(:), z(:)];

    case 'enu2ecef_rot'
        lat_deg = varargin{1};
        lon_deg = varargin{2};
        slat = sind(lat_deg); clat = cosd(lat_deg);
        slon = sind(lon_deg); clon = cosd(lon_deg);
        % Columns are East, North, Up unit vectors expressed in ECEF
        out = [ -slon,  -slat * clon,  clat * clon; ...
                 clon,  -slat * slon,  clat * slon; ...
                 0.0,    clat,         slat ];

    case 'enu2ecef'
        enu_xyz = varargin{1};
        lat_deg = varargin{2};
        lon_deg = varargin{3};
        alt_m   = varargin{4};
        cfg     = varargin{5};
        r0 = Coordinate_Transform('lla2ecef', lat_deg, lon_deg, alt_m, cfg);
        R  = Coordinate_Transform('enu2ecef_rot', lat_deg, lon_deg);
        transposed = (size(enu_xyz, 1) == 3 && size(enu_xyz, 2) ~= 3);
        if transposed
            out = (R * enu_xyz) + r0.';
        else
            out = (enu_xyz * R.') + r0;
        end

    case 'ecef2enu'
        ecef_xyz = varargin{1};
        lat_deg  = varargin{2};
        lon_deg  = varargin{3};
        alt_m    = varargin{4};
        cfg      = varargin{5};
        r0 = Coordinate_Transform('lla2ecef', lat_deg, lon_deg, alt_m, cfg);
        R  = Coordinate_Transform('enu2ecef_rot', lat_deg, lon_deg);
        transposed = (size(ecef_xyz, 1) == 3 && size(ecef_xyz, 2) ~= 3);
        if transposed
            out = R.' * (ecef_xyz - r0.');
        else
            out = (ecef_xyz - r0) * R;
        end

    case 'ecef2eci'
        ecef_xyz = varargin{1};
        gmst_rad = varargin{2};
        c = cos(gmst_rad); s = sin(gmst_rad);
        % Rotate by +gmst about +Z to go from ECEF to ECI
        Rz = [ c, -s, 0; ...
               s,  c, 0; ...
               0,  0, 1 ];
        transposed = (size(ecef_xyz, 1) == 3 && size(ecef_xyz, 2) ~= 3);
        if transposed
            out = Rz * ecef_xyz;
        else
            out = ecef_xyz * Rz.';
        end

    case 'eci2ecef'
        eci_xyz  = varargin{1};
        gmst_rad = varargin{2};
        c = cos(gmst_rad); s = sin(gmst_rad);
        % Rotate by -gmst about +Z to go from ECI to ECEF
        Rz = [  c, s, 0; ...
               -s, c, 0; ...
                0, 0, 1 ];
        transposed = (size(eci_xyz, 1) == 3 && size(eci_xyz, 2) ~= 3);
        if transposed
            out = Rz * eci_xyz;
        else
            out = eci_xyz * Rz.';
        end

    otherwise
        error('Coordinate_Transform:UnknownMode', 'Unknown mode: %s', mode);
end
end
