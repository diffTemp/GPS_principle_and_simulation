%TEST_RAIM Validate residual-based GPS RAIM.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(current_dir);
addpath(current_dir);
addpath(fullfile(repo_root, 'utils'));
addpath(fullfile(repo_root, 'positioning'));

rng(20260412);

lat_true = deg2rad(31.23);
lon_true = deg2rad(121.47);
alt_true = 50;
true_receiver_ecef = lla_to_ecef(lat_true, lon_true, alt_true);
true_clock_bias_s = 1e-3;
c = 299792458;
false_alarm_prob = 1e-3;

sat_positions = generate_satellite_geometry(true_receiver_ecef, 6, 20200e3);
obs_nominal = build_observations(true_receiver_ecef, true_clock_bias_s, sat_positions, 5.0);
[pos_nominal, clock_nominal] = ls_position(obs_nominal);
[fault_nominal, statistic_nominal, threshold_nominal] = raim_detection( ...
    obs_nominal, [pos_nominal; c * clock_nominal], false_alarm_prob);

assert(~fault_nominal, 'RAIM falsely declared a fault in the nominal case.');

fprintf('================ RAIM Nominal Test ==============================\n');
fprintf('Test statistic : %.4f\n', statistic_nominal);
fprintf('Threshold      : %.4f\n', threshold_nominal);
fprintf('Fault detected : %d\n', fault_nominal);
fprintf('=================================================================\n');

% Inject a 100 m fault on one satellite.
fault_index = 3;
obs_faulty = obs_nominal;
obs_faulty(fault_index).pseudorange = obs_faulty(fault_index).pseudorange + 100;

[pos_faulty, clock_faulty] = ls_position(obs_faulty);
[fault_detected, statistic_faulty, threshold_faulty] = raim_detection( ...
    obs_faulty, [pos_faulty; c * clock_faulty], false_alarm_prob);
[fault_prn, position_excluded] = raim_identification(obs_faulty);
position_error_faulty = norm(pos_faulty - true_receiver_ecef);
position_error_excluded = norm(position_excluded.pos_ecef - true_receiver_ecef);
[HPL, VPL] = compute_protection_levels(obs_faulty, 6.0);

assert(fault_detected, 'RAIM failed to detect the injected fault.');
assert(fault_prn == obs_faulty(fault_index).prn, ...
    'RAIM identified the wrong faulty satellite.');
assert(position_error_excluded < position_error_faulty, ...
    'Excluding the identified fault did not improve the position solution.');
assert(HPL > 0 && VPL > 0, 'Protection levels must be positive.');

fprintf('================ RAIM Fault Test ================================\n');
fprintf('Injected fault PRN      : %d\n', obs_faulty(fault_index).prn);
fprintf('Detected fault          : %d\n', fault_detected);
fprintf('Identified fault PRN    : %d\n', fault_prn);
fprintf('Fault statistic / thr   : %.4f / %.4f\n', statistic_faulty, threshold_faulty);
fprintf('Position error (faulty) : %.4f m\n', position_error_faulty);
fprintf('Position error (FDE)    : %.4f m\n', position_error_excluded);
fprintf('HPL / VPL               : %.4f / %.4f m\n', HPL, VPL);
fprintf('=================================================================\n');

fault_sizes_m = 0:20:200;
num_trials = 40;
detection_probability = zeros(size(fault_sizes_m));

for size_index = 1:numel(fault_sizes_m)
    detected_count = 0;
    for trial_index = 1:num_trials
        obs_trial = build_observations(true_receiver_ecef, true_clock_bias_s, sat_positions, 5.0);
        obs_trial(fault_index).pseudorange = obs_trial(fault_index).pseudorange + fault_sizes_m(size_index);
        [pos_trial, clock_trial] = ls_position(obs_trial);
        detected_count = detected_count + raim_detection( ...
            obs_trial, [pos_trial; c * clock_trial], false_alarm_prob);
    end
    detection_probability(size_index) = detected_count / num_trials;
end

assert(detection_probability(end) > detection_probability(1), ...
    'Detection probability should increase with fault magnitude.');
assert(detection_probability(fault_sizes_m == 100) >= 0.5, ...
    'Detection probability at 100 m fault is unexpectedly low.');

figure('Name', 'RAIM Validation', 'Color', 'w');

subplot(2, 1, 1);
bar([position_error_faulty, position_error_excluded]);
grid on;
set(gca, 'XTickLabel', {'Faulty LS', 'Exclude-1 FDE'});
ylabel('Position Error / m');
title('RAIM Fault Exclusion Performance');

subplot(2, 1, 2);
plot(fault_sizes_m, detection_probability, 'o-', 'LineWidth', 1.2);
grid on;
xlabel('Injected fault / m');
ylabel('Detection probability');
title('RAIM Detection Probability');

fprintf('\nAll RAIM checks passed.\n');

function sat_positions = generate_satellite_geometry(receiver_ecef, num_satellites, altitude_m)
    earth_radius_m = 6378137.0;
    sat_radius_m = earth_radius_m + altitude_m;
    sat_positions = zeros(3, num_satellites);

    valid_count = 0;
    while valid_count < num_satellites
        candidate = randn(3, 1);
        candidate = sat_radius_m * candidate / norm(candidate);
        enu = ecef_to_enu(candidate, receiver_ecef);
        elevation = atan2(enu(3), hypot(enu(1), enu(2)));
        if elevation < deg2rad(10)
            continue;
        end
        valid_count = valid_count + 1;
        sat_positions(:, valid_count) = candidate;
    end
end

function observations = build_observations(receiver_ecef, clock_bias_s, sat_positions, noise_sigma_m)
    num_satellites = size(sat_positions, 2);
    observations = repmat(struct( ...
        'prn', 0, ...
        'pseudorange', NaN, ...
        'sat_pos', nan(3, 1), ...
        'sat_vel', zeros(3, 1), ...
        'cn0', 45, ...
        'elevation', NaN), 1, num_satellites);

    for sat_index = 1:num_satellites
        sat_pos = sat_positions(:, sat_index);
        enu = ecef_to_enu(sat_pos, receiver_ecef);
        elevation = atan2(enu(3), hypot(enu(1), enu(2)));
        geometric_range = norm(sat_pos - receiver_ecef);

        observations(sat_index).prn = sat_index;
        observations(sat_index).pseudorange = geometric_range + 299792458 * clock_bias_s + noise_sigma_m * randn();
        observations(sat_index).sat_pos = sat_pos;
        observations(sat_index).sat_vel = zeros(3, 1);
        observations(sat_index).cn0 = 45 - 3 * rand();
        observations(sat_index).elevation = elevation;
    end
end
