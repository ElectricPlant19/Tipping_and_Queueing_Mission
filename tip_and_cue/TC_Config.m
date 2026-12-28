function tc = TC_Config()
%TC_CONFIG Configuration for the 4-satellite Tip-and-Cue (T&C) maritime
%   surveillance simulation (3 leading RF satellites + 1 trailing SAR sat).
%
%   Usage:
%       tc = TC_Config();

%% 1. Physical Constants
tc.const.c       = 299792458.0;             % Speed of light [m/s]
tc.const.kB      = 1.380649e-23;            % Boltzmann constant [J/K]
tc.const.mu      = 3.986004418e14;          % Earth GM [m^3/s^2]
tc.const.omega_E = 7.2921150e-5;            % Earth rotation rate [rad/s]
tc.const.Re      = 6378137.0;               % WGS84 equatorial radius [m]
tc.const.f_flat  = 1 / 298.257223563;       % WGS84 flattening

%% 2. Scenario Timing & Reproducibility
tc.sim.rng_seed        = 2026;
tc.sim.start_time      = datetime(2026, 12, 28, 12, 0, 0, 'TimeZone', 'UTC');
tc.sim.duration_s      = 420.0;             % Total scenario duration [s]
tc.sim.sample_time_s   = 1.0;               % Scenario propagation step [s]
tc.sim.save_figures    = true;
tc.sim.output_dir      = fullfile(pwd, 'results_tc');

%% 3. 4-Satellite LEO Formation (3 RF Leaders + 1 Trailing SAR)
tc.constell.altitude_m       = 525e3;       % Circular LEO altitude [m]
tc.constell.inclination_deg  = 97.5;        % Sun-synchronous inclination [deg]
tc.constell.propagator       = 'two-body-keplerian';
tc.constell.rf_pass_time_s   = 140.0;       % Nominal RF centroid broadside time [s]
tc.constell.sar_trail_s      = 110.0;       % Trailing SAR lag (60–180 s spec)
tc.constell.west_offset_deg  = 3.55;        % Places orbit west of ship -> right-looking ~36 deg

% Projected triangular formation offsets for RF-1, RF-2, RF-3 (~100 km baselines)
% [dRAAN_deg, dNu_deg] relative to RF centroid
tc.constell.rf_offsets_deg = [ ...
     0.00,  0.48;    % RF-1 (Apex / Leader)
     0.56, -0.36;    % RF-2 (East-Aft)
    -0.56, -0.36 ];  % RF-3 (West-Aft)

% Ground elevation masks for access()
tc.constell.rf_min_elev_deg  = 10.0;        % RF wide-area FoV min elevation [deg]
tc.constell.sar_min_elev_deg = 25.0;        % SAR access envelope min elevation [deg]

%% 4. Maritime Target & VHF AIS Emitter
tc.ship.lat0_deg        = 15.0;             % Initial ship latitude [deg N] (Arabian Sea)
tc.ship.lon0_deg        = 72.0;             % Initial ship longitude [deg E]
tc.ship.speed_knots     = 16.0;             % Vessel speed [knots] (12–20 kn spec)
tc.ship.speed_mps       = tc.ship.speed_knots * 0.514444;
tc.ship.course_deg      = 62.0;             % True course clockwise from North [deg]
tc.ship.mode            = 'spoof';          % 'normal', 'spoof', or 'dark'
tc.ship.spoof_offset_km = [9.5, 6.8];       % False AIS [East, North] offset [km]

% VHF AIS Transmitter Parameters
tc.ais.fc_hz            = 161.975e6;        % AIS Channel 1 (162.025 MHz optional)
tc.ais.bandwidth_hz     = 25e3;             % AIS channel bandwidth [Hz]
tc.ais.bit_rate_bps     = 9600;             % GMSK data rate [bps]
tc.ais.tx_power_w       = 12.5;             % Class-A AIS transmit power [W] (41 dBm)
tc.ais.burst_dur_s      = 26.67e-3;         % Burst duration [s]
tc.ais.tx_gain_dBi      = 2.15;             % Half-wave dipole ship antenna [dBi]
tc.ais.burst_interval_s = 6.0;              % Time between captured AIS bursts [s]
tc.ais.dark_burst_count = 3;                % Sparse bursts in 'dark' mode

%% 5. RF Satellite Receiver & Channel Impairments (3-Sat Cluster)
tc.rf.rx_gain_dBi       = 4.0;              % Passive VHF patch/helix antenna [dBi]
tc.rf.atmos_iono_loss_dB= 1.8;              % Atmospheric + ionospheric + pol loss [dB]
tc.rf.interference_dB   = 6.0;              % VHF maritime sky/interference margin [dB]
tc.rf.noise_temp_K      = 480.0;            % System noise temperature [K]
tc.rf.noise_figure_dB   = 4.0;              % Receiver NF [dB]
tc.rf.clk_jitter_ns     = 25.0;             % GPS-disciplined clock jitter RMS [ns] (10–100 ns)
tc.rf.osc_err_hz        = 0.12;             % Oscillator stability error RMS [Hz]
tc.rf.enable_impairments= true;

%% 6. TDOA/FDOA Fusion Solver & EKF Tracker
tc.solver.max_bursts      = 12;             % Max AIS bursts fused in RF collection window
tc.solver.min_bursts      = 6;              % Minimum bursts before cue trigger
tc.solver.conf_level      = 0.95;           % Confidence ellipse (95% chi2_2 = 5.9915)
tc.solver.chi2_95         = 5.9914645;      % Exact chi-square(df=2, p=0.95)
tc.ekf.process_vel_std    = 0.35;           % Velocity random-walk std [m/s/sqrt(s)]
tc.ekf.init_vel_std_mps   = 12.0;           % Initial unknown ship velocity std [m/s]

%% 7. Tip-and-Cue Latency, ISL & SAR Attitude Slew Constraints
tc.latency.rf_fix_s       = 5.5;            % Integration + solver processing time [s]
tc.latency.isl_prop_s     = 1.2;            % ISL routing/relay delay [s] (verified w/ access)
tc.latency.tasking_s      = 0.5;            % Mode selection & command uplink [s]
tc.sar_task.max_slew_dps  = 3.0;            % Max spacecraft roll/pitch slew rate [deg/s]
tc.sar_task.settle_s      = 6.0;            % Attitude settling time [s]
tc.sar_task.inc_min_deg   = 20.0;           % Valid SAR incidence angle lower limit [deg]
tc.sar_task.inc_max_deg   = 50.0;           % Valid SAR incidence angle upper limit [deg]
tc.sar_task.spot_swath_m  = 10e3;           % Spotlight operational swath width [m]
tc.sar_task.strip_swath_m = 30e3;           % Stripmap operational swath width [m]
tc.sar_task.chip_min_m    = 420.0;          % Minimum local high-res BPA chip extent [m]

end
