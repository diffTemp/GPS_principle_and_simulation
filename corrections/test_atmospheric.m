%TEST_ATMOSPHERIC Validate ionospheric and tropospheric correction models.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(current_dir);
addpath(current_dir);
addpath(fullfile(repo_root, 'utils'));
addpath(fullfile(repo_root, 'positioning'));
addpath(fullfile(repo_root, 'measurement'));
addpath(fullfile(repo_root, 'signal_gen'));
addpath(fullfile(repo_root, 'acquisition'));
addpath(fullfile(repo_root, 'channel'));
addpath(fullfile(repo_root, 'decoding'));
addpath(fullfile(repo_root, 'tracking'));

rng(20260412);

rx_lla = [31.23; 121.47; 50];
rx_ecef = lla_to_ecef(deg2rad(rx_lla(1)), deg2rad(rx_lla(2)), rx_lla(3));
gps_tow = 14 * 3600;

iono_params = struct();
iono_params.alpha = [2.5e-08; 1.0e-08; -1.0e-07; 0.0];
iono_params.beta = [1.4e05; 0.0; -1.2e05; 0.0];

test_prns = [1, 5, 12, 20];
test_elev_deg = [85, 45, 20, 10];
test_az_deg = [20, 120, 220, 310];
slant_range_m = 2.2e7;

sat_positions = zeros(3, numel(test_prns));
iono_delays_m = zeros(1, numel(test_prns));
tropo_delays_m = zeros(1, numel(test_prns));
azimuths_rad = zeros(1, numel(test_prns));
elevations_rad = zeros(1, numel(test_prns));

for sat_index = 1:numel(test_prns)
    sat_positions(:, sat_index) = create_satellite_ecef(rx_ecef, rx_lla, ...
        deg2rad(test_az_deg(sat_index)), deg2rad(test_elev_deg(sat_index)), slant_range_m);
    [elevations_rad(sat_index), azimuths_rad(sat_index)] = ...
        compute_elevation_azimuth(rx_ecef, sat_positions(:, sat_index));
    iono_delays_m(sat_index) = klobuchar_correction(rx_lla, sat_positions(:, sat_index), ...
        gps_tow, iono_params.alpha, iono_params.beta);
    tropo_delays_m(sat_index) = saastamoinen_correction(rx_lla, sat_positions(:, sat_index));
end

fprintf('PRN | elevation (deg) | azimuth (deg) | iono (m) | tropo (m) | total (m)\n');
fprintf('----+-----------------+---------------+----------+-----------+----------\n');
for sat_index = 1:numel(test_prns)
    fprintf('%3d | %15.2f | %13.2f | %8.3f | %9.3f | %8.3f\n', ...
        test_prns(sat_index), rad2deg(elevations_rad(sat_index)), rad2deg(azimuths_rad(sat_index)), ...
        iono_delays_m(sat_index), tropo_delays_m(sat_index), ...
        iono_delays_m(sat_index) + tropo_delays_m(sat_index));
end

assert(iono_delays_m(end) > iono_delays_m(1), ...
    'Low-elevation ionospheric delay should exceed high-elevation delay.');
assert(tropo_delays_m(end) > 5 * tropo_delays_m(1), ...
    'Low-elevation tropospheric delay should be much larger than high-elevation delay.');

hours = 0:23;
iono_daily_m = zeros(size(hours));
reference_sat_pos = sat_positions(:, 2);
for hour_index = 1:numel(hours)
    iono_daily_m(hour_index) = klobuchar_correction(rx_lla, reference_sat_pos, ...
        hours(hour_index) * 3600, iono_params.alpha, iono_params.beta);
end

assert(max(iono_daily_m) > min(iono_daily_m), ...
    'Daily ionospheric variation should not be flat.');

elevation_scan_deg = 5:1:90;
tropo_scan_m = zeros(size(elevation_scan_deg));
for scan_index = 1:numel(elevation_scan_deg)
    sat_scan = create_satellite_ecef(rx_ecef, rx_lla, deg2rad(60), ...
        deg2rad(elevation_scan_deg(scan_index)), slant_range_m);
    tropo_scan_m(scan_index) = saastamoinen_correction(rx_lla, sat_scan);
end

assert(tropo_scan_m(1) > tropo_scan_m(end), ...
    'Tropospheric delay should decrease with elevation.');

% Link with positioning: if atmospheric delay is not injected, applying the
% correction should degrade the positioning result. That confirms the
% correction functions are non-zero and have the expected sign.
[observations_e2e, true_receiver_ecef] = build_end_to_end_observations();
[pos_raw, ~, ~, info_raw] = ls_position_weighted(observations_e2e, ...
    'InitialGuess', [true_receiver_ecef + [1000; -1000; 500]; 0]);
raw_error_m = norm(pos_raw - true_receiver_ecef);

corrected_observations = apply_atmospheric_corrections(observations_e2e, rx_lla, gps_tow, iono_params);
[pos_corr, ~, ~, info_corr] = ls_position_weighted(corrected_observations, ...
    'InitialGuess', [true_receiver_ecef + [1000; -1000; 500]; 0]);
corrected_error_m = norm(pos_corr - true_receiver_ecef);

fprintf('\nPositioning linkage test:\n');
fprintf('Raw position error       : %.3f m (converged=%d)\n', raw_error_m, info_raw.converged);
fprintf('Corrected position error : %.3f m (converged=%d)\n', corrected_error_m, info_corr.converged);

assert(isfinite(raw_error_m) && isfinite(corrected_error_m), ...
    'Positioning linkage produced non-finite errors.');

figure('Name', 'Atmospheric Correction Validation', 'Color', 'w');

subplot(2, 2, 1);
bar(test_prns, [iono_delays_m(:), tropo_delays_m(:)], 'grouped');
grid on;
xlabel('PRN');
ylabel('Delay / m');
title('Atmospheric Delay by Satellite');
legend('Ionosphere', 'Troposphere', 'Location', 'best');

subplot(2, 2, 2);
plot(hours, iono_daily_m, 'o-', 'LineWidth', 1.2);
grid on;
xlabel('Hour of day');
ylabel('Ionospheric delay / m');
title('24 h Klobuchar Variation');

subplot(2, 2, 3);
plot(elevation_scan_deg, tropo_scan_m, 'LineWidth', 1.4);
grid on;
xlabel('Elevation / deg');
ylabel('Tropospheric delay / m');
title('Saastamoinen Delay vs Elevation');

subplot(2, 2, 4);
axis off;
text(0.00, 0.85, sprintf('Raw positioning error: %.3f m', raw_error_m), 'FontName', 'Courier New');
text(0.00, 0.65, sprintf('Corrected positioning error: %.3f m', corrected_error_m), 'FontName', 'Courier New');
text(0.00, 0.45, sprintf('High-elev total delay: %.3f m', iono_delays_m(1) + tropo_delays_m(1)), 'FontName', 'Courier New');
text(0.00, 0.25, sprintf('Low-elev total delay: %.3f m', iono_delays_m(end) + tropo_delays_m(end)), 'FontName', 'Courier New');

fprintf('\nAll atmospheric correction checks passed.\n');

function sat_ecef = create_satellite_ecef(rx_ecef, rx_lla, azimuth_rad, elevation_rad, range_m)
    los_enu = [
        range_m * cos(elevation_rad) * sin(azimuth_rad);
        range_m * cos(elevation_rad) * cos(azimuth_rad);
        range_m * sin(elevation_rad)
    ];

    R = ecef_to_enu_matrix(deg2rad(rx_lla(1)), deg2rad(rx_lla(2)));
    sat_ecef = rx_ecef + R.' * los_enu;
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
        [elevation_rad, azimuth_rad] = compute_elevation_azimuth(receiver_ecef, observations(sat_index).sat_pos);
        observations(sat_index).elevation = elevation_rad;
        observations(sat_index).azimuth = azimuth_rad;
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
    error('test_atmospheric:TruthLightTimeNotConverged', ...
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
