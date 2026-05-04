%TEST_EKF Validate the GPS PVT extended Kalman filter.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
repo_root = fileparts(current_dir);
addpath(current_dir);
addpath(fullfile(repo_root, 'utils'));
addpath(fullfile(repo_root, 'positioning'));

rng(20260412);

dt = 1.0;
num_epochs = 100;
lat_true = deg2rad(31.23);
lon_true = deg2rad(121.47);
alt_true = 50;
true_pos_static = lla_to_ecef(lat_true, lon_true, alt_true);
true_clock_bias_s = 1e-3;
c = 299792458;

sat_positions = generate_satellite_geometry(true_pos_static, 8, 20200e3);
obs_static = build_observation_sequence(true_pos_static, zeros(3, 1), true_clock_bias_s, ...
    sat_positions, num_epochs, dt, 5.0, false);

ls_positions_static = zeros(num_epochs, 3);
for epoch_index = 1:num_epochs
    [ls_pos, ~] = ls_position(obs_static{epoch_index});
    ls_positions_static(epoch_index, :) = ls_pos.';
end

[trajectory_static, ekf_history_static] = run_ekf(obs_static, dt);
ls_error_static = ls_positions_static - true_pos_static.';
ekf_error_static = trajectory_static - true_pos_static.';

ls_std_static = mean(std(ls_error_static, 0, 1));
ekf_std_static = mean(std(ekf_error_static, 0, 1));
assert(ekf_std_static < 0.7 * ls_std_static, ...
    'EKF did not reduce static position scatter by at least 30%%.');

fprintf('================ Static EKF Test ================================\n');
fprintf('LS mean axis std   : %.4f m\n', ls_std_static);
fprintf('EKF mean axis std  : %.4f m\n', ekf_std_static);
fprintf('Reduction ratio    : %.4f\n', ekf_std_static / ls_std_static);
fprintf('=================================================================\n');

% Constant-velocity test
true_vel = [10; 5; 0];
obs_dynamic = build_observation_sequence(true_pos_static, true_vel, true_clock_bias_s, ...
    sat_positions, num_epochs, dt, 5.0, false);
[trajectory_dynamic, ekf_history_dynamic] = run_ekf(obs_dynamic, dt);

estimated_velocity = zeros(num_epochs, 3);
for epoch_index = 1:num_epochs
    estimated_velocity(epoch_index, :) = ekf_history_dynamic(epoch_index).x(4:6).';
end

velocity_error_final = norm(mean(estimated_velocity(end-19:end, :), 1).' - true_vel);
assert(velocity_error_final < 1.0, ...
    'Final EKF velocity error exceeds 1 m/s.');

fprintf('================ Dynamic EKF Test ===============================\n');
fprintf('True velocity      : [%.2f %.2f %.2f] m/s\n', true_vel);
fprintf('Final mean velocity: [%.2f %.2f %.2f] m/s\n', mean(estimated_velocity(end-19:end, :), 1));
fprintf('Velocity error     : %.4f m/s\n', velocity_error_final);
fprintf('=================================================================\n');

% Observation outage test
obs_outage = obs_dynamic;
for epoch_index = 50:70
    obs_outage{epoch_index} = obs_outage{epoch_index}(1:2);
end
[trajectory_outage, ekf_history_outage] = run_ekf(obs_outage, dt);

true_positions_dynamic = zeros(num_epochs, 3);
for epoch_index = 1:num_epochs
    true_positions_dynamic(epoch_index, :) = (true_pos_static + true_vel * (epoch_index - 1) * dt).';
end

outage_error = vecnorm(trajectory_outage - true_positions_dynamic, 2, 2);
assert(all(isfinite(outage_error)), 'EKF outage test produced non-finite position estimates.');
assert(max(outage_error(50:70)) < 500, ...
    'EKF drifted excessively during the reduced-satellite outage.');
assert(outage_error(end) < 50, ...
    'EKF did not recover after satellite visibility returned.');

fprintf('================ Outage EKF Test ================================\n');
fprintf('Max outage error   : %.4f m\n', max(outage_error(50:70)));
fprintf('Final recovered err: %.4f m\n', outage_error(end));
fprintf('=================================================================\n');

figure('Name', 'GPS EKF Validation', 'Color', 'w');

subplot(3, 2, 1);
plot3(ls_positions_static(:, 1), ls_positions_static(:, 2), ls_positions_static(:, 3), 'r.', 'MarkerSize', 8);
hold on;
plot3(trajectory_static(:, 1), trajectory_static(:, 2), trajectory_static(:, 3), 'b-', 'LineWidth', 1.2);
plot3(true_pos_static(1), true_pos_static(2), true_pos_static(3), 'ko', 'MarkerFaceColor', 'k');
grid on;
xlabel('X / m'); ylabel('Y / m'); zlabel('Z / m');
title('Static LS vs EKF Trajectory');
legend('LS', 'EKF', 'Truth', 'Location', 'best');

subplot(3, 2, 2);
plot(estimated_velocity, 'LineWidth', 1.1);
hold on;
yline(true_vel(1), '--', 'Color', [0.1 0.4 0.8]);
yline(true_vel(2), '--', 'Color', [0.9 0.4 0.1]);
yline(true_vel(3), '--', 'Color', [0.2 0.7 0.2]);
grid on;
xlabel('Epoch');
ylabel('Velocity / m/s');
title('Velocity Estimate');
legend('v_x', 'v_y', 'v_z', 'truth v_x', 'truth v_y', 'truth v_z', 'Location', 'best');

subplot(3, 2, 3);
clock_bias_hist = arrayfun(@(entry) entry.x(7) / c, ekf_history_dynamic).';
clock_drift_hist = arrayfun(@(entry) entry.x(8), ekf_history_dynamic).';
yyaxis left;
plot(clock_bias_hist * 1e6, 'LineWidth', 1.1);
ylabel('Clock Bias / \mus');
yyaxis right;
plot(clock_drift_hist, 'LineWidth', 1.1);
ylabel('Clock Drift / m/s');
grid on;
xlabel('Epoch');
title('Clock States');

subplot(3, 2, 4);
sigma_diag = zeros(num_epochs, 8);
for epoch_index = 1:num_epochs
    sigma_diag(epoch_index, :) = sqrt(diag(ekf_history_dynamic(epoch_index).P)).';
end
plot(sigma_diag, 'LineWidth', 1.0);
grid on;
xlabel('Epoch');
ylabel('1\sigma');
title('Covariance Diagonal Standard Deviations');

subplot(3, 2, 5);
innovation_rms = arrayfun(@(entry) entry.innovation_rms, ekf_history_dynamic).';
plot(innovation_rms, 'LineWidth', 1.1);
grid on;
xlabel('Epoch');
ylabel('Innovation RMS / m');
title('Innovation Sequence');

subplot(3, 2, 6);
plot(vecnorm(trajectory_outage - true_positions_dynamic, 2, 2), 'LineWidth', 1.1);
hold on;
xline(50, 'r--');
xline(70, 'r--');
grid on;
xlabel('Epoch');
ylabel('Position Error / m');
title('Outage Error and Recovery');

fprintf('\nAll EKF checks passed.\n');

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

function observations_sequence = build_observation_sequence(initial_pos, velocity, clock_bias_s, ...
        sat_positions, num_epochs, dt, noise_sigma_m, include_cn0_variation)
    num_satellites = size(sat_positions, 2);
    observations_sequence = cell(num_epochs, 1);

    for epoch_index = 1:num_epochs
        receiver_pos = initial_pos + velocity * (epoch_index - 1) * dt;
        epoch_obs = repmat(struct( ...
            'prn', 0, ...
            'pseudorange', NaN, ...
            'tx_time', NaN, ...
            'dt_sv', 0, ...
            'sat_pos', nan(3, 1), ...
            'sat_vel', zeros(3, 1), ...
            'cn0', NaN, ...
            'elevation', NaN), 1, num_satellites);

        for sat_index = 1:num_satellites
            sat_pos = sat_positions(:, sat_index);
            geometric_range = norm(sat_pos - receiver_pos);
            enu = ecef_to_enu(sat_pos, receiver_pos);
            elevation = atan2(enu(3), hypot(enu(1), enu(2)));

            epoch_obs(sat_index).prn = sat_index;
            epoch_obs(sat_index).pseudorange = geometric_range + 299792458 * clock_bias_s + noise_sigma_m * randn();
            epoch_obs(sat_index).tx_time = NaN;
            epoch_obs(sat_index).dt_sv = 0;
            epoch_obs(sat_index).sat_pos = sat_pos;
            epoch_obs(sat_index).sat_vel = zeros(3, 1);
            epoch_obs(sat_index).elevation = elevation;
            if include_cn0_variation
                epoch_obs(sat_index).cn0 = 42 + 6 * rand();
            else
                epoch_obs(sat_index).cn0 = 45;
            end
        end

        observations_sequence{epoch_index} = epoch_obs;
    end
end
