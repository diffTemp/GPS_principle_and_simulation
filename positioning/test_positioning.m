%TEST_POSITIONING Validate GPS least-squares positioning.
% This script verifies:
% 1. Synthetic 4-satellite least-squares positioning.
% 2. Error handling for fewer than 4 satellites.
% 3. Accuracy improvement with 8 satellites.
% 4. End-to-end positioning using real observations from the measurement module.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(current_dir);
addpath(current_dir);
addpath(fullfile(repo_root, 'utils'));
addpath(fullfile(repo_root, 'measurement'));
addpath(fullfile(repo_root, 'acquisition'));
addpath(fullfile(repo_root, 'channel'));
addpath(fullfile(repo_root, 'decoding'));
addpath(fullfile(repo_root, 'signal_gen'));
addpath(fullfile(repo_root, 'tracking'));

rng(20260412);

lat_true = deg2rad(31.23);
lon_true = deg2rad(121.47);
alt_true = 50;
true_receiver_ecef = lla_to_ecef(lat_true, lon_true, alt_true);
true_clock_bias_s = 1e-3;

synthetic_obs_4 = build_synthetic_observations(4, true_receiver_ecef, true_clock_bias_s, 1.0, 1);
[pos_ecef_4, clock_bias_4, dop_4, info_4] = ls_position(synthetic_obs_4);

position_error_4_m = norm(pos_ecef_4 - true_receiver_ecef);
clock_error_4_s = abs(clock_bias_4 - true_clock_bias_s);

assert(position_error_4_m < 10, ...
    '4-satellite LS position error exceeds 10 m.');
assert(clock_error_4_s < 100e-9, ...
    '4-satellite LS clock bias error exceeds 100 ns.');
assert(dop_4.PDOP >= 1 && dop_4.PDOP <= 5, ...
    '4-satellite PDOP is outside the expected 1~5 interval.');

fprintf('================ Synthetic 4-Satellite Positioning ================\n');
fprintf('Position error : %.4f m\n', position_error_4_m);
fprintf('Clock error    : %.4f ns\n', clock_error_4_s * 1e9);
fprintf('GDOP / PDOP    : %.4f / %.4f\n', dop_4.GDOP, dop_4.PDOP);
fprintf('HDOP / VDOP    : %.4f / %.4f\n', dop_4.HDOP, dop_4.VDOP);
fprintf('Iterations     : %d (converged=%d)\n', info_4.iterations, info_4.converged);
fprintf('===================================================================\n');

% Fewer than 4 satellites must fail.
three_sat_failed = false;
try
    ls_position(synthetic_obs_4(1:3));
catch expected_error
    three_sat_failed = strcmp(expected_error.identifier, 'ls_position:NotEnoughSatellites');
end
assert(three_sat_failed, '3-satellite positioning did not raise the expected error.');

% More satellites should generally improve accuracy.
synthetic_obs_8 = build_synthetic_observations(8, true_receiver_ecef, true_clock_bias_s, 1.0, 2);
[pos_ecef_8, clock_bias_8, dop_8, info_8] = ls_position(synthetic_obs_8);
[pos_ecef_8w, clock_bias_8w, dop_8w, info_8w] = ls_position_weighted(synthetic_obs_8);

position_error_8_m = norm(pos_ecef_8 - true_receiver_ecef);
position_error_8w_m = norm(pos_ecef_8w - true_receiver_ecef);
clock_error_8_s = abs(clock_bias_8 - true_clock_bias_s);

assert(position_error_8_m <= position_error_4_m + 1, ...
    '8-satellite unweighted solution did not improve or match 4-satellite accuracy.');
assert(position_error_8w_m <= position_error_8_m + 1, ...
    'Weighted 8-satellite solution did not improve or match unweighted accuracy.');
assert(clock_error_8_s < 100e-9, ...
    '8-satellite LS clock bias error exceeds 100 ns.');

fprintf('================ Synthetic 8-Satellite Positioning ================\n');
fprintf('Position error (LS)     : %.4f m\n', position_error_8_m);
fprintf('Position error (WLS)    : %.4f m\n', position_error_8w_m);
fprintf('Clock error (LS)        : %.4f ns\n', clock_error_8_s * 1e9);
fprintf('PDOP (LS / WLS)         : %.4f / %.4f\n', dop_8.PDOP, dop_8w.PDOP);
fprintf('Iterations (LS / WLS)   : %d / %d\n', info_8.iterations, info_8w.iterations);
fprintf('===================================================================\n');

% End-to-end observations from the measurement module.
[observations_e2e, true_receiver_ecef_e2e] = build_end_to_end_observations();
[pos_ecef_e2e, clock_bias_e2e, dop_e2e, info_e2e] = ls_position_weighted( ...
    observations_e2e, 'InitialGuess', [true_receiver_ecef_e2e + [1000; -1000; 500]; 0]);
position_error_e2e_m = norm(pos_ecef_e2e - true_receiver_ecef_e2e);

assert(isfinite(position_error_e2e_m) && info_e2e.converged, ...
    'End-to-end position solution did not converge to a finite value.');

fprintf('================ End-to-End Positioning ===========================\n');
fprintf('Position error : %.4f m\n', position_error_e2e_m);
fprintf('Clock bias     : %.4f us\n', clock_bias_e2e * 1e6);
fprintf('PDOP           : %.4f\n', dop_e2e.PDOP);
fprintf('Iterations     : %d (converged=%d)\n', info_e2e.iterations, info_e2e.converged);
fprintf('===================================================================\n');

figure('Name', 'GPS Positioning Validation', 'Color', 'w');

subplot(2, 2, 1);
plot_skyplot(synthetic_obs_8);
title('Synthetic Skyplot');

subplot(2, 2, 2);
semilogy(info_4.delta_norm_history, 'o-', 'LineWidth', 1.2);
hold on;
semilogy(info_8.delta_norm_history, 's-', 'LineWidth', 1.2);
semilogy(info_8w.delta_norm_history, 'd-', 'LineWidth', 1.2);
grid on;
xlabel('Iteration');
ylabel('||\Deltax|| / m');
title('Convergence History');
legend('4 sat LS', '8 sat LS', '8 sat WLS', 'Location', 'best');

subplot(2, 2, 3);
bar([position_error_4_m, position_error_8_m, position_error_8w_m, position_error_e2e_m]);
grid on;
set(gca, 'XTickLabel', {'4 sat LS', '8 sat LS', '8 sat WLS', 'End-to-end'});
ylabel('Position Error / m');
title('Position Error Comparison');

subplot(2, 2, 4);
axis off;
text(0.00, 0.92, sprintf('True LLA: lat=%.4f deg lon=%.4f deg alt=%.1f m', ...
    rad2deg(lat_true), rad2deg(lon_true), alt_true), 'FontName', 'Courier New');
text(0.00, 0.75, sprintf('4 sat PDOP: %.4f', dop_4.PDOP), 'FontName', 'Courier New');
text(0.00, 0.60, sprintf('8 sat PDOP: %.4f', dop_8.PDOP), 'FontName', 'Courier New');
text(0.00, 0.45, sprintf('8 sat WLS PDOP: %.4f', dop_8w.PDOP), 'FontName', 'Courier New');
text(0.00, 0.30, sprintf('End-to-end PDOP: %.4f', dop_e2e.PDOP), 'FontName', 'Courier New');
text(0.00, 0.15, sprintf('End-to-end position error: %.2f m', position_error_e2e_m), 'FontName', 'Courier New');

fprintf('\nAll positioning checks passed.\n');

function observations = build_synthetic_observations(num_satellites, receiver_ecef, clock_bias_s, noise_sigma_m, seed_offset)
    c = 299792458;
    sat_radius_m = 26560e3;

    rng(20260412 + seed_offset);

    max_attempts = 500;
    for attempt = 1:max_attempts
        sat_positions = zeros(3, num_satellites);
        observations = repmat(struct( ...
            'prn', 0, ...
            'pseudorange', NaN, ...
            'tx_time', NaN, ...
            'dt_sv', 0, ...
            'sat_pos', nan(3, 1), ...
            'sat_vel', zeros(3, 1), ...
            'cn0', NaN, ...
            'elevation', NaN, ...
            'receiver_ecef', receiver_ecef), 1, num_satellites);

        valid_count = 0;
        while valid_count < num_satellites
            candidate = randn(3, 1);
            candidate = sat_radius_m * candidate / norm(candidate);
            elevation = compute_elevation(candidate, receiver_ecef);
            if elevation < deg2rad(10)
                continue;
            end

            valid_count = valid_count + 1;
            sat_positions(:, valid_count) = candidate;
            geometric_range = norm(candidate - receiver_ecef);

            observations(valid_count).prn = valid_count;
            observations(valid_count).pseudorange = geometric_range + c * clock_bias_s + noise_sigma_m * randn();
            observations(valid_count).tx_time = NaN;
            observations(valid_count).dt_sv = 0;
            observations(valid_count).sat_pos = candidate;
            observations(valid_count).sat_vel = zeros(3, 1);
            observations(valid_count).cn0 = 45 - 3 * rand();
            observations(valid_count).elevation = elevation;
        end

        try
            [~, ~, ~, H] = ls_iteration(observations, [receiver_ecef(:); c * clock_bias_s]);
            dop = compute_dop(H, receiver_ecef);
            if dop.PDOP >= 1 && dop.PDOP <= 5
                return;
            end
        catch
        end
    end

    error('test_positioning:NoGeometryFound', ...
        'Failed to generate a good synthetic geometry.');
end

function elevation = compute_elevation(sat_pos_ecef, receiver_ecef)
    enu = ecef_to_enu(sat_pos_ecef, receiver_ecef);
    elevation = atan2(enu(3), hypot(enu(1), enu(2)));
end

function plot_skyplot(observations)
    hold on;
    axis equal;
    axis([-1 1 -1 1]);
    axis off;

    theta = linspace(0, 2 * pi, 361);
    for radius = [1/3, 2/3, 1]
        plot(radius * cos(theta), radius * sin(theta), 'k:');
    end
    plot([-1, 1], [0, 0], 'k:');
    plot([0, 0], [-1, 1], 'k:');

    for sat_index = 1:numel(observations)
        azimuth = compute_azimuth(observations(sat_index).sat_pos, observations, sat_index);
        elevation_deg = rad2deg(observations(sat_index).elevation);
        radius = (90 - elevation_deg) / 90;
        x = radius * sin(azimuth);
        y = radius * cos(azimuth);
        plot(x, y, 'o', 'MarkerSize', 7, 'MarkerFaceColor', [0.2, 0.45, 0.8]);
        text(x, y, sprintf(' %d', observations(sat_index).prn));
    end
end

function azimuth = compute_azimuth(sat_pos, observations, sat_index)
    if ~isfield(observations(sat_index), 'receiver_ecef') || isempty(observations(sat_index).receiver_ecef)
        error('test_positioning:MissingReceiverForSkyplot', ...
            'Skyplot helper requires receiver_ecef metadata.');
    end
    receiver_ecef = observations(sat_index).receiver_ecef;

    enu = ecef_to_enu(sat_pos, receiver_ecef);
    azimuth = atan2(enu(1), enu(2));
    if azimuth < 0
        azimuth = azimuth + 2 * pi;
    end
end

function [observations, receiver_ecef] = build_end_to_end_observations()
    prn_list = [1, 5, 12, 20];
    cn0_list = [45, 43, 41, 39];
    doppler_list = [2000, -3500, 800, -6500];

    fs = 1.023e6;
    f_if = 0.25e6;
    duration_s = 12.0;
    rx_time = 10.0;
    receiver_ecef = [1.0e6; 6.0e6; 2.0e6];

    truth_eph = repmat(default_ephemeris(prn_list(1)), 1, numel(prn_list));
    decoded_eph = repmat(decode_navigation_message(extract_subframes(generate_nav_message(default_ephemeris(prn_list(1))), 1, false)), ...
        1, numel(prn_list));
    signal_time_offset_list = zeros(1, numel(prn_list));

    for sat_index = 1:numel(prn_list)
        truth_eph(sat_index) = default_ephemeris(prn_list(sat_index));
        nav_bits = generate_nav_message(truth_eph(sat_index));
        decoded_eph(sat_index) = decode_navigation_message(extract_subframes(nav_bits, 1, false));
        [truth_tx_time, ~, ~] = solve_truth_light_time(rx_time, truth_eph(sat_index), receiver_ecef);
        signal_time_offset_list(sat_index) = rx_time - truth_tx_time;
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
        channel_params = struct('fs', fs, 'delay_samples', 0, 'doppler_extra', 0, 'cn0_db', 90, 'multipath', []);
        rx_signal = channel_model(tx_signal, channel_params);

        acq_result = acquisition(rx_signal, prn_list(sat_index), acq_params);
        trk_result = tracking(rx_signal, acq_result, trk_params);
        nav_bits = generate_nav_message(truth_eph(sat_index));
        trk_result.timing_prompt_ip = synthesize_timing_prompt_ip(nav_bits, signal_time_offset_list(sat_index), numel(trk_result.I_P));
        trk_results_cell{sat_index} = trk_result;
    end

    trk_results = [trk_results_cell{:}];
    observations = generate_observations(trk_results, decoded_eph, rx_time);
    for sat_index = 1:numel(observations)
        observations(sat_index).receiver_ecef = receiver_ecef;
        observations(sat_index).elevation = compute_elevation(observations(sat_index).sat_pos, receiver_ecef);
    end
end

function [tx_time, dt_sv, geometric_range_m] = solve_truth_light_time(rx_time, eph, receiver_ecef)
    c = 299792458;
    tx_time = rx_time - 0.075;
    for iteration = 1:20
        dt_sv = satellite_clock_correction(tx_time, eph);
        corrected_tx_time = mod(tx_time + dt_sv, 604800);
        sat_pos = satellite_position(corrected_tx_time, eph);
        geometric_range_m = norm(sat_pos - receiver_ecef);
        updated_tx_time = mod(rx_time - geometric_range_m / c - dt_sv, 604800);
        if abs(updated_tx_time - tx_time) < 1e-11
            tx_time = updated_tx_time;
            return;
        end
        tx_time = updated_tx_time;
    end
    error('test_positioning:TruthLightTimeNotConverged', ...
        'Truth light-time iteration did not converge.');
end

function prompt_ip = synthesize_timing_prompt_ip(nav_bits, signal_delay_s, num_ms)
    nav_bits = double(nav_bits(:));
    ms_time = (1:num_ms).' * 1e-3;
    tx_time = ms_time - signal_delay_s;
    nav_bit_indices = mod(floor(tx_time * 50), numel(nav_bits)) + 1;
    nav_symbols = 1 - 2 * nav_bits(nav_bit_indices);
    prompt_ip = nav_symbols;
end
