%% Module 1 Part IV Simulation (Toolbox-Free)
% Pacemaker sensing/pacing pipeline simulation.

clear; clc; close all;

%% 0) Simulation settings
fs = 1000;         % Hz
T  = 12;           % s
t  = (0:1/fs:T).'; % time vector

rng(2);

%% 1) Physiological input: synthetic intracardiac EGM (mV)
hr_true_bpm = 40;
rr_true = 60/hr_true_bpm;   % s/beat
beat_times = 0.8:rr_true:T;

% Spike shape
egm_peak_mV  = 2.0;
egm_width_ms = 10;
sigma = (egm_width_ms/1000);

egm_mV = zeros(size(t));
for k = 1:numel(beat_times)
    egm_mV = egm_mV + egm_peak_mV * exp(-0.5*((t - beat_times(k))/sigma).^2);
end

baseline_amp_mV = 0.3;
baseline_hz     = 0.3;
noise_rms_mV    = 0.25;

egm_mV = egm_mV ...
    + baseline_amp_mV*sin(2*pi*baseline_hz*t) ...
    + noise_rms_mV*randn(size(t));

input_physiological_mV = egm_mV;

%% 2) Sensor + conditioning chain
% Toolbox-free bandpass: 1st-order HP then LP
x_V = input_physiological_mV / 1000;  % mV to V

% High-pass
fc_hp = 0.5;
RC_hp = 1/(2*pi*fc_hp);
dt    = 1/fs;
alpha_hp = RC_hp/(RC_hp + dt);

hp_V = zeros(size(x_V));
hp_V(1) = 0;
for n = 2:numel(x_V)
    hp_V(n) = alpha_hp*(hp_V(n-1) + x_V(n) - x_V(n-1));
end

% Low-pass
fc_lp = 40;
RC_lp = 1/(2*pi*fc_lp);
alpha_lp = dt/(RC_lp + dt);

bp_V = zeros(size(hp_V));
bp_V(1) = alpha_lp*hp_V(1);
for n = 2:numel(hp_V)
    bp_V(n) = bp_V(n-1) + alpha_lp*(hp_V(n) - bp_V(n-1));
end

gain = 500;
amp_V = gain * bp_V;

rect_V = abs(amp_V);

% Envelope (moving average)
env_win_ms = 50;
Nenv = max(1, round((env_win_ms/1000)*fs));
env_V = zeros(size(rect_V));
cumsum_rect = cumsum([0; rect_V]);

for n = 1:numel(rect_V)
    i0 = max(1, n - Nenv + 1);
    env_V(n) = (cumsum_rect(n+1) - cumsum_rect(i0)) / (n - i0 + 1);
end

output_conditioned_env_V = env_V;

%% 3) Sensing: threshold + refractory
thr_V = 0.35;
refractory_s = 0.25;

sense = false(size(t));
last_sense_t = -Inf;

for n = 1:numel(t)
    if output_conditioned_env_V(n) > thr_V
        if (t(n) - last_sense_t) > refractory_s
            sense(n) = true;
            last_sense_t = t(n);
        end
    end
end

sense_times = t(sense);

%% 4) Pacemaker timing
escape_interval_s = 1.10;  % pace if no recent event

pace_trigger = false(size(t));
last_event_t = -Inf;

for n = 1:numel(t)
    if sense(n)
        last_event_t = t(n);
    end

    if (t(n) - last_event_t) > escape_interval_s
        pace_trigger(n) = true;
        last_event_t = t(n);
    end
end

pace_times = t(pace_trigger);

%% 5) Therapy output: biphasic pacing waveform (V)
pace_amp_V = 3.0;
phase_pw_s = 0.8e-3;
interphase_gap_s = 0.3e-3;

n_phase = max(1, round(phase_pw_s*fs));
n_gap   = max(1, round(interphase_gap_s*fs));

pace_out_V = zeros(size(t));

for k = 1:numel(pace_times)
    idx0 = find(t >= pace_times(k), 1, 'first');
    if isempty(idx0), continue; end

    idx1 = min(numel(t), idx0 + n_phase - 1);
    idx2 = min(numel(t), idx1 + n_gap);
    idx3 = min(numel(t), idx2 + n_phase - 1);

    % Biphasic pulse: negative then recharge.
    pace_out_V(idx0:idx1) = pace_out_V(idx0:idx1) - pace_amp_V;
    pace_out_V(idx2:idx3) = pace_out_V(idx2:idx3) + 0.6*pace_amp_V;
end

output_pace_waveform_V = pace_out_V;

%% 6) HR estimate from sensed events (bpm)
hr_est_bpm = NaN;
if numel(sense_times) >= 3
    rr_est = diff(sense_times);
    hr_inst = 60 ./ rr_est;
    hr_est_bpm = median(hr_inst(~isnan(hr_inst) & isfinite(hr_inst)));
end

%% 7) Plots
figure('Name','Input EGM (mV)');
plot(t, input_physiological_mV);
grid on;
xlabel('Time (s)'); ylabel('EGM input (mV)');
title('Physiological input signal (synthetic intracardiac EGM)');

figure('Name','Conditioned output + sensing');
plot(t, output_conditioned_env_V); grid on; hold on;
yline(thr_V,'--','Threshold');
stem(sense_times, thr_V*ones(size(sense_times)),'filled');
xlabel('Time (s)'); ylabel('Conditioned envelope (V)');
title('Sensor/conditioning output and sensed events');

figure('Name','Pacing output waveform');
plot(t, output_pace_waveform_V);
grid on;
xlabel('Time (s)'); ylabel('Pace output (V)');
title('Therapy output: biphasic pacing pulse train');

figure;
plot(t, pace_out_V);
xlim([1.5 2.0]);   % zoom around one pulse
grid on;
xlabel('Time (s)');
ylabel('Pace output (V)');
title('Zoomed pacing pulse');

figure('Name','Sense vs Pace timeline');
stem(sense_times, ones(size(sense_times)),'filled'); hold on; grid on;
stem(pace_times, 1.2*ones(size(pace_times)),'filled');
ylim([0 1.6]);
xlabel('Time (s)');
ylabel('Event markers');
title('Event timeline: sensed beats (1.0) and paced beats (1.2)');
legend('Sense','Pace','Location','best');

%% 8) Printed outputs
fprintf('\n=== Module 1 Part IV Expected Outputs ===\n');
fprintf('Sample rate:               %d Hz\n', fs);
fprintf('Duration:                  %.2f s\n', T);
fprintf('True intrinsic HR:         %.1f bpm\n', hr_true_bpm);
fprintf('Bandpass HP fc:            %.2f Hz\n', fc_hp);
fprintf('Bandpass LP fc:            %.1f Hz\n', fc_lp);
fprintf('Amplifier gain:            %g\n', gain);
fprintf('Envelope window:           %d ms\n', env_win_ms);
fprintf('Sense threshold (envelope):%.2f V\n', thr_V);
fprintf('Refractory:                %.2f s\n', refractory_s);
fprintf('Escape interval:           %.2f s\n', escape_interval_s);
fprintf('Pace amplitude:            %.2f V\n', pace_amp_V);
fprintf('Pulse phase width:         %.1f ms\n', phase_pw_s*1000);
fprintf('Interphase gap:            %.1f ms\n', interphase_gap_s*1000);
fprintf('Sensed events:             %d\n', numel(sense_times));
fprintf('Paced events:              %d\n', numel(pace_times));
if ~isnan(hr_est_bpm)
    fprintf('Estimated HR from sensing: %.1f bpm (median)\n', hr_est_bpm);
else
    fprintf('Estimated HR from sensing: (insufficient senses)\n');
end

%% 9) Sanity checks
assert(all(isfinite(input_physiological_mV)), 'Input contains NaN/Inf.');
assert(all(isfinite(output_conditioned_env_V)), 'Envelope contains NaN/Inf.');
assert(numel(t) == numel(output_pace_waveform_V), 'Output vector size mismatch.');
assert(numel(sense_times) >= 1, 'No sensed events detected—lower thr_V or increase gain.');
