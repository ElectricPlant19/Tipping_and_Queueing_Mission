function cfg = SAR_Config()
%SAR_CONFIG Central configuration for the operationally realistic end-to-end
%   satellite SAR simulator (RCS, ocean swell clutter, antenna pattern,
%   receiver/ADC impairments, satellite motion errors + PGA, and ship motion).
%
%   Usage:
%       cfg = SAR_Config();

%% 1. Physical & Earth Constants (WGS84 / EGM96)
cfg.const.c       = 299792458.0;            % Speed of light [m/s]
cfg.const.kB      = 1.380649e-23;           % Boltzmann constant [J/K]
cfg.const.mu      = 3.986004418e14;         % Earth GM [m^3/s^2]
cfg.const.omega_E = 7.2921150e-5;           % Earth rotation rate [rad/s]
cfg.const.Re_eq   = 6378137.0;              % WGS84 equatorial radius [m]
cfg.const.f_flat  = 1 / 298.257223563;      % WGS84 flattening
cfg.const.e2      = cfg.const.f_flat * (2 - cfg.const.f_flat);
cfg.const.Re_mean = 6371008.8;              % Mean Earth radius [m]

%% 2. Simulation Mode & Reproducibility
cfg.sim.rng_seed        = 42;               % Random seed for reproducibility
cfg.sim.orbit_mode      = 'curved';         % 'curved' (LEO) or 'straight'
cfg.sim.enable_noise    = true;             % Add thermal receiver noise
cfg.sim.enable_clutter  = true;             % Add continuous K-dist ocean swell clutter
cfg.sim.enable_antenna  = true;             % Apply two-way antenna pattern
cfg.sim.enable_rd_proc  = true;             % Also run Range-Doppler Algorithm (RDA)
cfg.sim.run_moco_demo   = true;             % Run Window 5: motion error + PGA autofocus
cfg.sim.run_ship_motion_demo = true;        % Run Window 6: moving ship comparison
cfg.sim.save_figures    = true;             % Save all windows as PNG
cfg.sim.output_dir      = fullfile(pwd, 'results');

%% 3. Scene Reference Location (Open Ocean - Arabian Sea)
cfg.scene.lat_deg = 15.0;                   % Geodetic latitude [deg]
cfg.scene.lon_deg = 72.0;                   % Geodetic longitude [deg]
cfg.scene.alt_m   = 0.0;                    % Mean sea level [m]

%% 4. Satellite Orbit & Imaging Geometry (Sun-Synchronous LEO, Right-Looking)
cfg.orbit.altitude_m       = 514e3;         % Circular LEO altitude [m] (TerraSAR-X-like)
cfg.orbit.inclination_deg  = 97.4;          % Target inclination [deg]
cfg.orbit.incidence_deg    = 38.0;          % Broadside incidence angle at scene center [deg]
cfg.orbit.look_side        = 'right';       % 'right' or 'left' side-looking
cfg.orbit.pass_direction   = 'ascending';   % 'ascending' or 'descending'
cfg.orbit.gmst0_rad        = 0.0;           % Initial GMST at slow time eta = 0 [rad]
cfg.orbit.yaw_steering     = true;          % Zero-Doppler yaw steering of antenna

%% 5. Radar Waveform & System Parameters (X-Band Stripmap SAR)
cfg.radar.fc             = 9.65e9;          % Carrier frequency [Hz] (X-band)
cfg.radar.lambda         = cfg.const.c / cfg.radar.fc; % Wavelength [m] (~3.11 cm)
cfg.radar.B              = 100e6;           % LFM chirp bandwidth [Hz] -> dR = 1.50 m
cfg.radar.Tp             = 2.0e-6;          % Transmitted pulse duration [s]
cfg.radar.Kr             = cfg.radar.B / cfg.radar.Tp; % Chirp rate [Hz/s]
cfg.radar.fs             = 140e6;           % ADC complex baseband sampling rate [Hz]
cfg.radar.La             = 3.0;             % Physical antenna length in azimuth [m]
cfg.radar.Wa             = 0.7;             % Physical antenna width in elevation [m]
cfg.radar.antenna_taper  = 'cosine';        % 'uniform' or 'cosine' pedestal taper
cfg.radar.pointing_jitter_deg = 0.008;      % Attitude/boresight RMS jitter [deg]
cfg.radar.Pt             = 2200;            % Peak transmit power [W]
cfg.radar.G_dBi          = 42.0;            % One-way peak antenna gain [dBi]
cfg.radar.NF_dB          = 4.0;             % Receiver noise figure [dB]
cfg.radar.T0             = 290;             % Reference noise temperature [K]
cfg.radar.losses_dB      = 3.5;             % System hardware losses [dB]
cfg.radar.atmos_loss_dB  = 1.2;             % Two-way atmospheric/rain attenuation [dB]
cfg.radar.PRF            = 5600;            % Pulse repetition frequency [Hz]
cfg.radar.window_tx      = 'rect';          % Transmit pulse envelope ('rect' or 'tukey')

% Derived theoretical parameters
cfg.radar.delta_R_slant = cfg.const.c / (2 * cfg.radar.B);
cfg.radar.delta_R_gnd   = cfg.radar.delta_R_slant / sind(cfg.orbit.incidence_deg);
cfg.radar.theta_az_3dB  = 0.886 * cfg.radar.lambda / cfg.radar.La;
cfg.radar.theta_el_3dB  = 0.886 * cfg.radar.lambda / cfg.radar.Wa;

%% 6. Slow-Time Collection Window
cfg.collect.aperture_factor   = 0.85;       % Fraction of 3-dB beamwidth dwell
cfg.collect.force_even_pulses = true;       % Convenient for centered FFT

%% 7. Fast-Time Receive Window & Receiver / ADC Impairments (Item D)
cfg.rx.swath_slant_m      = 320.0;          % Range-gated slant swath [m]
cfg.rx.guard_time_s       = 0.6e-6;         % Extra guard on each side [s]
cfg.rx.raw_snr_dB         = 14.0;           % Per-sample SNR of unit scatterer
cfg.rx.enable_bw_limit    = true;           % Analog IF anti-aliasing bandpass filter
cfg.rx.if_bw_hz           = 108e6;          % Two-sided IF receiver bandwidth [Hz]
cfg.rx.enable_timing_err  = true;           % Pulse timing jitter & oscillator phase noise
cfg.rx.timing_jitter_s    = 0.35e-9;        % RMS pulse timing jitter [s] (~5 cm slant)
cfg.rx.phase_noise_deg    = 2.0;            % RMS pulse-to-pulse LO phase noise [deg]
cfg.rx.enable_quant       = true;           % ADC I/Q uniform quantization
cfg.rx.adc_bits           = 8;              % Quantizer bit depth per I/Q rail
cfg.rx.adc_clip_sigma     = 4.5;            % Full-scale headroom [x active std] (AGC)

%% 8. Ship Target Geometry & Canonical RCS Modelling (Item A)
cfg.ship.length_m        = 120.0;           % Overall length LOA [m]
cfg.ship.beam_m          = 24.0;            % Maximum beam (width) [m]
cfg.ship.hull_height_m   = 6.0;             % Freeboard / hull deck height [m]
cfg.ship.super_height_m  = 11.0;            % Superstructure top height [m]
cfg.ship.bridge_height_m = 15.0;            % Bridge roof height [m]
cfg.ship.mast_height_m   = 26.0;            % Radar mast peak height [m]
cfg.ship.heading_deg     = 22.0;            % Ship heading relative to azimuth [deg]
cfg.ship.center_az_m     = 0.0;             % Ship center offset in azimuth [m]
cfg.ship.center_rg_m     = 0.0;             % Ship center offset in ground range [m]
cfg.ship.random_phase    = true;            % Assign random scattering phase per scatterer

% Illustrative base relative amplitudes
cfg.ship.amp.hull       = 0.60;
cfg.ship.amp.super      = 0.70;
cfg.ship.amp.bridge     = 0.90;
cfg.ship.amp.mast       = 1.00;
cfg.ship.amp.deck       = 0.50;

% Physically grounded canonical RCS model parameters
cfg.rcs.enabled          = true;            % Aspect-, freq-, pol-dependent RCS
cfg.rcs.polarization     = 'HH';            % 'VV', 'HH', or 'HV' (HH favored for ships)
cfg.rcs.aspect_strength  = 1.0;             % 0 = isotropic, 1 = full aspect dependence
% Nominal single-scatterer RCS [m^2] (illustrative canonical values)
cfg.rcs.sigma0.hull      = 36.0;            % Hull plate facet (~15.6 dBsm)
cfg.rcs.sigma0.waterline = 55.0;            % Hull-sea double-bounce dihedral (~17.4 dBsm)
cfg.rcs.sigma0.super     = 52.0;            % Superstructure bulkhead (~17.2 dBsm)
cfg.rcs.sigma0.bridge    = 85.0;            % Bridge dihedral/trihedral cluster (~19.3 dBsm)
cfg.rcs.sigma0.mast      = 120.0;           % Mast trihedral peak (~20.8 dBsm)
cfg.rcs.sigma0.deck      = 28.0;            % Deck structures/hatches (~14.5 dBsm)
cfg.rcs.amp_norm_scale   = sqrt(cfg.rcs.sigma0.mast) / 1.45; % Keeps mast peak ~1.45

%% 9. Realistic Distributed Ocean Clutter Background (Item B)
cfg.ocean.field_extent_az_m = 260.0;        % Continuous sea patch extent in az [m]
cfg.ocean.field_extent_rg_m = 260.0;        % Continuous sea patch extent in rg [m]
cfg.ocean.clutter_amp       = 0.11;         % Nominal RMS sea backscatter amplitude
cfg.ocean.k_shape_nu        = 3.5;          % K-dist Gamma texture shape (low = spiky sea)
cfg.ocean.swell_wavelength_m= 42.0;         % Primary ocean swell wavelength [m]
cfg.ocean.swell_dir_deg     = 52.0;         % Swell propagation direction [deg]
cfg.ocean.swell_mod_depth   = 0.65;         % Spatial swell modulation depth [0..1]

%% 10. Satellite Motion Errors & Motion Compensation (Item E)
cfg.moco.enable_motion_err  = true;         % Perturb true orbit relative to nav orbit
cfg.moco.err_radial_amp_m   = 0.045;        % Sinusoidal radial drift amplitude [m]
cfg.moco.err_cross_amp_m    = 0.075;        % Sinusoidal cross-track error [m]
cfg.moco.err_freq_cycles    = 2.6;          % Cycles across synthetic aperture
cfg.moco.err_highfreq_m     = 0.008;        % Subtle micro-vibration jitter [m]
cfg.moco.pga_iterations     = 7;            % Iterative PGA autofocus passes
cfg.moco.num_prominent_bins = 28;           % High-SCR ship range bins for PGA

%% 11. Ship Motion: Translation & Sea-State Rotation (Item F)
% For the primary scene (Windows 1-4), keep ship stationary by default;
% Window 6 automatically runs a moving-ship demo using the parameters below!
cfg.ship_motion.enabled        = false;     % Primary scene stationary toggle
cfg.ship_motion.surge_mps      = 2.2;       % Forward speed along heading (~4.3 knots)
cfg.ship_motion.sway_mps       = 0.0;       % Cross-heading drift [m/s]
cfg.ship_motion.roll_amp_deg   = 1.2;       % Sea-state roll amplitude [deg]
cfg.ship_motion.roll_period_s  = 7.5;       % Roll period [s]
cfg.ship_motion.pitch_amp_deg  = 0.6;       % Pitch amplitude [deg]
cfg.ship_motion.pitch_period_s = 5.5;       % Pitch period [s]
cfg.ship_motion.yaw_amp_deg    = 0.4;       % Yaw amplitude [deg]
cfg.ship_motion.yaw_period_s   = 11.0;      % Yaw period [s]

%% 12. SAR Signal Processing & Image Grid Settings
cfg.proc.range_window   = 'hamming';        % 'rect', 'hamming', or 'hann'
cfg.proc.azimuth_window = 'hamming';        % 'rect', 'hamming', or 'hann'
cfg.proc.rc_interp_os   = 4;                % Range-compressed zero-pad factor for BPA
cfg.proc.img_extent_az  = 240.0;            % Image grid azimuth extent [m]
cfg.proc.img_extent_rg  = 240.0;            % Image grid ground-range extent [m]
cfg.proc.pixel_size_m   = 0.75;             % Image pixel spacing [m]
cfg.proc.dyn_range_dB   = 40.0;             % Display dynamic range [dB]

end
