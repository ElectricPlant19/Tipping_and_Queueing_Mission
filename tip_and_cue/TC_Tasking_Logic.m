function task = TC_Tasking_Logic(tc, scen, pred, t_now_s)
%TC_TASKING_LOGIC Operational Tip-and-Cue latency budget, ISL relay check,
%   SAR mode selection, attitude slew calculation, and Trigger Gate logic.
%
%   Evaluates 3 mandatory Trigger Gates before queuing the SAR pipeline:
%     Gate 1 (Timeline): t_now + t_latency + t_slew <= t_sar_look_end
%     Gate 2 (Geometry): inc_min_deg <= required_incidence_deg <= inc_max_deg
%     Gate 3 (Swath):    ellipse_95.a_m <= selected_swath_width / 2

%% 1. ISL Access Check Between RF-1 (Lead) and SAR-1 (Trailing)
[~, i_now] = min(abs(scen.t_vec - t_now_s));
isl_ok = scen.isl_status(i_now);

%% 2. Latency Budget Breakdown
t_rf_fix  = tc.latency.rf_fix_s;
t_isl     = tc.latency.isl_prop_s;
t_tasking = tc.latency.tasking_s;
t_latency = t_rf_fix + t_isl + t_tasking;

%% 3. SAR Mode Selection Based on Predicted 95% Uncertainty Ellipse
a_95 = pred.ellipse_95.a_m;
if a_95 <= tc.sar_task.spot_swath_m / 2
    sar_mode   = 'Spotlight';
    swath_m    = tc.sar_task.spot_swath_m;
    gate_swath = true;
elseif a_95 <= tc.sar_task.strip_swath_m / 2
    sar_mode   = 'Stripmap';
    swath_m    = tc.sar_task.strip_swath_m;
    gate_swath = true;
else
    sar_mode   = 'None (Ellipse Too Large)';
    swath_m    = 0;
    gate_swath = false;
end

%% 4. Attitude Slew Angle & Slew Time (from SAR-1 Nadir to Predicted Target)
[~, i_col] = min(abs(scen.t_vec - pred.t_collect_s));
rs_col = scen.sar_pos_ecef(i_col, :);
vs_col = scen.sar_vel_ecef(i_col, :);
rt_col = pred.pos_ecef;

u_nadir = -rs_col / norm(rs_col);
d_los   = rt_col - rs_col;
u_los   = d_los / norm(d_los);
u_up_t  = rt_col / norm(rt_col);

% Required off-nadir roll/pitch slew angle from nadir [deg]
slew_angle_deg = acosd(min(max(dot(u_nadir, u_los), -1), 1));
inc_req_deg    = acosd(min(max(dot(-u_los, u_up_t), -1), 1));
v_hat          = vs_col / norm(vs_col);
squint_deg     = asind(min(max(dot(u_los, v_hat), -1), 1));

% Decompose off-nadir slew into roll & pitch components
u_cross = cross(u_nadir, v_hat); u_cross = u_cross / norm(u_cross);
roll_deg  = atan2d(dot(u_los, u_cross), dot(u_los, u_nadir));
pitch_deg = atan2d(dot(u_los, v_hat),   dot(u_los, u_nadir));

t_slew = (slew_angle_deg / tc.sar_task.max_slew_dps) + tc.sar_task.settle_s;

%% 5. SAR Valid Look Window & 3 Trigger Gates
valid_idx = find(scen.sar_valid_win);
if ~isempty(valid_idx)
    t_win_start = scen.t_vec(valid_idx(1));
    t_win_end   = scen.t_vec(valid_idx(end));
else
    t_win_start = NaN;
    t_win_end   = NaN;
end

t_ready_s = t_now_s + t_latency + t_slew;

gate_time = ~isnan(t_win_end) && (t_ready_s <= t_win_end) && (pred.t_collect_s >= t_ready_s);
gate_geom = (inc_req_deg >= tc.sar_task.inc_min_deg) && ...
            (inc_req_deg <= tc.sar_task.inc_max_deg);

cue_approved = isl_ok && gate_time && gate_geom && gate_swath;

%% 6. Pack Tasking Decision Struct
task.t_now_s        = t_now_s;
task.t_collect_s    = pred.t_collect_s;
task.t_win_start_s  = t_win_start;
task.t_win_end_s    = t_win_end;
task.t_rf_fix_s     = t_rf_fix;
task.t_isl_s        = t_isl;
task.t_tasking_s    = t_tasking;
task.t_latency_s    = t_latency;
task.t_slew_s       = t_slew;
task.t_ready_s      = t_ready_s;
task.margin_s       = pred.t_collect_s - t_ready_s;
task.isl_access     = isl_ok;
task.sar_mode       = sar_mode;
task.swath_width_m  = swath_m;
task.slew_angle_deg = slew_angle_deg;
task.roll_deg       = roll_deg;
task.pitch_deg      = pitch_deg;
task.inc_req_deg    = inc_req_deg;
task.squint_deg     = squint_deg;
task.gate_time      = gate_time;
task.gate_geom      = gate_geom;
task.gate_swath     = gate_swath;
task.cue_approved   = cue_approved;

end
