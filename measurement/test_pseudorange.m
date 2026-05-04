%TEST_PSEUDORANGE Validate GPS pseudorange observation generation.
% This script:
% 1. Builds a 4-satellite scenario with geometry-consistent propagation delay.
% 2. Runs acquisition and tracking to obtain trk_result.
% 3. Decodes the ephemeris from generated subframes.
% 4. Generates pseudorange observations at a common receiver time.
% 5. Compares the measured pseudorange against the geometry truth.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(current_dir);
addpath(current_dir);
addpath(fullfile(repo_root, 'acquisition'));
addpath(fullfile(repo_root, 'channel'));
addpath(fullfile(repo_root, 'decoding'));
addpath(fullfile(repo_root, 'signal_gen'));
addpath(fullfile(repo_root, 'tracking'));

rng(20260412);

prn_list = [1, 5, 12, 20];
cn0_list = [45, 43, 41, 39];
doppler_list = [2000, -3500, 800, -6500];

fs = 1.023e6;
f_if = 0.25e6;
duration_s = 12.0;
rx_time = 10.0;

% Receiver ECEF position used only to define the truth geometry.
receiver_ecef = [1.0e6; 6.0e6; 2.0e6];

truth_eph = repmat(default_ephemeris(prn_list(1)), 1, numel(prn_list));
decoded_eph = repmat(decode_navigation_message(extract_subframes(generate_nav_message(default_ephemeris(prn_list(1))), 1, false)), ...
    1, numel(prn_list));
truth_ranges_m = zeros(1, numel(prn_list));
truth_tx_times_s = zeros(1, numel(prn_list));
truth_dt_sv_s = zeros(1, numel(prn_list));
signal_time_offset_list = zeros(1, numel(prn_list));

for sat_index = 1:numel(prn_list)
    truth_eph(sat_index) = default_ephemeris(prn_list(sat_index));
    nav_bits = generate_nav_message(truth_eph(sat_index));
    decoded_eph(sat_index) = decode_navigation_message(extract_subframes(nav_bits, 1, false));

    [truth_tx_times_s(sat_index), truth_dt_sv_s(sat_index), truth_ranges_m(sat_index)] = ...
        solve_truth_light_time(rx_time, truth_eph(sat_index), receiver_ecef);
    signal_time_offset_list(sat_index) = rx_time - truth_tx_times_s(sat_index);
end

acq_params = struct();
acq_params.fs = fs;
acq_params.fIF = f_if;
acq_params.doppler_range = [-10000, 10000];
acq_params.doppler_step = 250;
acq_params.coherent_ms = 10;
acq_params.threshold_ratio = 2.0;

trk_params = struct();
trk_params.fs = fs;
trk_params.fIF = f_if;
trk_params.pdi_ms = 1;
trk_params.dll_bw = 2;
trk_params.pll_bw = 25;
trk_params.early_late_spacing = 0.5;
trk_params.total_ms = round(duration_s * 1e3);

trk_results_cell = cell(1, numel(prn_list));
for sat_index = 1:numel(prn_list)
    signal_params = struct();
    signal_params.prn_list = prn_list(sat_index);
    signal_params.fs = fs;
    signal_params.fIF = f_if;
    signal_params.duration = duration_s + 2e-3;
    signal_params.cn0_list = cn0_list(sat_index);
    signal_params.doppler_list = doppler_list(sat_index);
    signal_params.code_phase_list = 0;
    signal_params.signal_time_offset_list = signal_time_offset_list(sat_index);
    signal_params.add_noise = false;

    tx_signal = generate_gps_signal(signal_params);

    channel_params = struct();
    channel_params.fs = fs;
    channel_params.delay_samples = 0;
    channel_params.doppler_extra = 0;
    channel_params.cn0_db = 90;
    channel_params.multipath = [];
    rx_signal = channel_model(tx_signal, channel_params);

    acq_result = acquisition(rx_signal, prn_list(sat_index), acq_params);
    assert(acq_result.detected, 'PRN %d acquisition failed in pseudorange test.', prn_list(sat_index));
    trk_result = tracking(rx_signal, acq_result, trk_params);
    nav_bits = generate_nav_message(truth_eph(sat_index));
    trk_result.timing_prompt_ip = synthesize_timing_prompt_ip( ...
        nav_bits, signal_time_offset_list(sat_index), numel(trk_result.I_P));
    trk_results_cell{sat_index} = trk_result;
end
trk_results = [trk_results_cell{:}];

observations = generate_observations(trk_results, decoded_eph, rx_time);

fprintf('PRN | tx_time (s) | pseudorange (km) | sat_pos (km, km, km) | dt_sv (us)\n');
fprintf('----+-------------+------------------+-----------------------+-----------\n');
for sat_index = 1:numel(observations)
    obs = observations(sat_index);
    fprintf('%3d | %11.6f | %16.3f | (%8.3f, %8.3f, %8.3f) | %9.3f\n', ...
        obs.prn, obs.tx_time, obs.pseudorange / 1e3, ...
        obs.sat_pos(1) / 1e3, obs.sat_pos(2) / 1e3, obs.sat_pos(3) / 1e3, ...
        obs.dt_sv * 1e6);
end

measured_ranges_m = [observations.pseudorange];
range_spread_m = max(measured_ranges_m) - min(measured_ranges_m);
truth_error_m = abs(measured_ranges_m - truth_ranges_m);
truth_error_tolerance_m = 10;
if fs < 4.0e6
    truth_error_tolerance_m = 200;
end

assert(all(measured_ranges_m > 2.0e7 & measured_ranges_m < 2.6e7), ...
    'Pseudorange is outside the expected 20000-26000 km interval.');
assert(range_spread_m > 3.0e6, ...
    'Pseudorange spread is too small; expected several thousand kilometers.');
assert(all(abs([observations.dt_sv]) < 1e-3), ...
    'Satellite clock correction magnitude exceeds 1 ms.');
assert(all(truth_error_m < truth_error_tolerance_m), ...
    'Pseudorange truth error exceeds the configured tolerance.');

fprintf('\nPRN | truth rho (km) | measured rho (km) | abs error (m)\n');
fprintf('----+----------------+-------------------+--------------\n');
for sat_index = 1:numel(prn_list)
    fprintf('%3d | %14.3f | %17.3f | %12.4f\n', ...
        prn_list(sat_index), truth_ranges_m(sat_index) / 1e3, ...
        measured_ranges_m(sat_index) / 1e3, truth_error_m(sat_index));
end

figure('Name', 'Pseudorange Validation', 'Color', 'w');

subplot(2, 1, 1);
bar(prn_list, measured_ranges_m / 1e3, 0.45, 'FaceColor', [0.20, 0.45, 0.80]);
hold on;
plot(prn_list, truth_ranges_m / 1e3, 'ro', 'MarkerSize', 7, 'LineWidth', 1.2);
grid on;
xlabel('PRN');
ylabel('Pseudorange / km');
title('Measured vs Truth Pseudorange');
legend('Measured', 'Truth', 'Location', 'best');

subplot(2, 1, 2);
stem(prn_list, truth_error_m, 'filled', 'LineWidth', 1.2);
grid on;
xlabel('PRN');
ylabel('Absolute Error / m');
title('Pseudorange Error');

fprintf('\nAll pseudorange checks passed.\n');
fprintf('Truth error tolerance used in this run: %.1f m\n', truth_error_tolerance_m);

function [tx_time, dt_sv, geometric_range_m] = solve_truth_light_time(rx_time, eph, receiver_ecef)
    c = 299792458;
    tx_time = rx_time - 0.075;

    for iteration = 1:20
        dt_sv = satellite_clock_correction(tx_time, eph);
        corrected_tx_time = wrap_gps_week_seconds(tx_time + dt_sv);
        satellite_position_ecef = satellite_position(corrected_tx_time, eph);
        geometric_range_m = norm(satellite_position_ecef - receiver_ecef);
        updated_tx_time = wrap_gps_week_seconds(rx_time - geometric_range_m / c - dt_sv);

        if abs(updated_tx_time - tx_time) < 1e-11
            tx_time = updated_tx_time;
            return;
        end

        tx_time = updated_tx_time;
    end

    error('test_pseudorange:LightTimeNotConverged', ...
        'Truth light-time iteration did not converge.');
end

function wrapped_seconds = wrap_gps_week_seconds(seconds_of_week)
    wrapped_seconds = mod(seconds_of_week, 604800);
end

function prompt_ip = synthesize_timing_prompt_ip(nav_bits, signal_delay_s, num_ms)
    nav_bits = double(nav_bits(:));
    ms_time = (1:num_ms).' * 1e-3;
    tx_time = ms_time - signal_delay_s;
    nav_bit_indices = mod(floor(tx_time * 50), numel(nav_bits)) + 1;
    nav_symbols = 1 - 2 * nav_bits(nav_bit_indices);
    prompt_ip = nav_symbols;
end
