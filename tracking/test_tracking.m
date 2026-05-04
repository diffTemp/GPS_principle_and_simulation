%TEST_TRACKING GPS L1 C/A tracking test
% 1. Build a 200 ms single-satellite IF signal.
% 2. Run acquisition and tracking.
% 3. Verify convergence, carrier-frequency error, and bit-sign flips.
% 4. Plot tracking diagnostics.
% 5. Run an additional multi-satellite batch tracking test.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
addpath(current_dir);
addpath(fullfile(current_dir, '..', 'acquisition'));
addpath(fullfile(current_dir, '..', 'signal_gen'));
addpath(fullfile(current_dir, '..', 'channel'));

rng(20260412);

fs = 16.368e6;
f_if = 4.092e6;

%% Single-satellite test
single_prn = 1;
true_cn0 = 45;
true_doppler = 2000;
single_duration_s = 220e-3;
channel_delay_samples = 4680.5;

signal_params = struct();
signal_params.prn_list = single_prn;
signal_params.fs = fs;
signal_params.fIF = f_if;
signal_params.duration = single_duration_s;
signal_params.cn0_list = true_cn0;
signal_params.doppler_list = true_doppler;
signal_params.code_phase_list = 0;
signal_params.add_noise = false;

tx_signal = generate_gps_signal(signal_params);
tx_signal = apply_test_navigation_bits(tx_signal, fs, 20);

channel_params = struct();
channel_params.fs = fs;
channel_params.delay_samples = channel_delay_samples;
channel_params.doppler_extra = 0;
channel_params.cn0_db = true_cn0;
channel_params.multipath = [];

rx_signal = channel_model(tx_signal, channel_params);

acq_params = struct();
acq_params.fs = fs;
acq_params.fIF = f_if;
acq_params.doppler_range = [-10000, 10000];
acq_params.doppler_step = 500;
acq_params.coherent_ms = 10;
acq_params.threshold_ratio = 2.0;

acq_result = acquisition(rx_signal, single_prn, acq_params);
assert(acq_result.detected, 'Single-satellite acquisition failed.');

trk_params = struct();
trk_params.fs = fs;
trk_params.fIF = f_if;
trk_params.pdi_ms = 1;
trk_params.dll_bw = 2;
trk_params.pll_bw = 25;
trk_params.early_late_spacing = 0.5;
trk_params.total_ms = 200;

trk_result = tracking(rx_signal, acq_result, trk_params);

time_axis_ms = 1:trk_params.total_ms;
true_carrier_freq = f_if + true_doppler + channel_params.doppler_extra;
true_code_freq = 1.023e6 + (true_doppler + channel_params.doppler_extra) / 1540;

steady_start_ms = 60;
steady_indices = steady_start_ms:trk_params.total_ms;
carrier_error = trk_result.carrier_freq - true_carrier_freq;
steady_carrier_error_mean = mean(abs(carrier_error(steady_indices)));
carrier_convergence_ms = estimate_convergence_ms(abs(carrier_error), 5, 10);

prompt_sign = sign(trk_result.I_P(steady_indices));
prompt_sign(prompt_sign == 0) = 1;
sign_flip_count = nnz(diff(prompt_sign) ~= 0);
prompt_block_means = zeros(1, floor(numel(steady_indices) / 20));
for block_index = 1:numel(prompt_block_means)
    block_start = steady_indices(1) + (block_index - 1) * 20;
    block_stop = block_start + 19;
    prompt_block_means(block_index) = mean(trk_result.I_P(block_start:block_stop));
end
positive_block_count = nnz(prompt_block_means > 0);
negative_block_count = nnz(prompt_block_means < 0);

prompt_mag = hypot(trk_result.I_P, trk_result.Q_P);
early_mag = hypot(trk_result.I_E, trk_result.Q_E);
late_mag = hypot(trk_result.I_L, trk_result.Q_L);

assert(carrier_convergence_ms < 50, 'Carrier convergence time exceeds 50 ms.');
assert(steady_carrier_error_mean < 5, 'Steady-state carrier-frequency error exceeds 5 Hz.');
assert(positive_block_count >= 2 && negative_block_count >= 2, ...
    'Prompt correlator does not show clear positive and negative bit states.');

figure('Name', 'GPS Tracking Result', 'Color', 'w');

subplot(3, 3, 1);
plot(time_axis_ms, trk_result.I_P, 'b-', 'LineWidth', 1.0);
hold on;
plot(time_axis_ms, trk_result.Q_P, 'r-', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('Correlator Output');
title('Prompt I and Q');
legend('I_P', 'Q_P', 'Location', 'best');

subplot(3, 3, 2);
scatter(trk_result.I_P, trk_result.Q_P, 12, time_axis_ms, 'filled');
grid on;
xlabel('I_P');
ylabel('Q_P');
title('Prompt Constellation');
colorbar;

subplot(3, 3, 3);
plot(time_axis_ms, trk_result.dll_disc, 'k-', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('DLL Disc');
title('DLL Discriminator');

subplot(3, 3, 4);
plot(time_axis_ms, trk_result.pll_disc, 'm-', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('PLL Disc (rad)');
title('PLL Discriminator');

subplot(3, 3, 5);
plot(time_axis_ms, trk_result.carrier_freq, 'b-', 'LineWidth', 1.0);
hold on;
yline(true_carrier_freq, 'r--', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('Carrier Frequency (Hz)');
title('Carrier Frequency Tracking');
legend('Estimate', 'Truth', 'Location', 'best');

subplot(3, 3, 6);
plot(time_axis_ms, trk_result.code_freq, 'b-', 'LineWidth', 1.0);
hold on;
yline(true_code_freq, 'r--', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('Code Frequency (Hz)');
title('Code Frequency Tracking');
legend('Estimate', 'Truth', 'Location', 'best');

subplot(3, 3, 7);
plot(time_axis_ms, early_mag, 'c-', 'LineWidth', 1.0);
hold on;
plot(time_axis_ms, prompt_mag, 'b-', 'LineWidth', 1.0);
plot(time_axis_ms, late_mag, 'g-', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('Magnitude');
title('Early / Prompt / Late');
legend('E', 'P', 'L', 'Location', 'best');

subplot(3, 3, 8);
plot(time_axis_ms, trk_result.code_phase, 'b-', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('Code Phase (chips)');
title('Code Phase History');

subplot(3, 3, 9);
plot(time_axis_ms, trk_result.carrier_phase, 'b-', 'LineWidth', 1.0);
grid on;
xlabel('Time (ms)');
ylabel('Carrier Phase (rad)');
title('Carrier Phase History');

fprintf('================ Single-Satellite Tracking Report ================\n');
fprintf('PRN: %d\n', single_prn);
fprintf('Acquired Doppler: %.1f Hz, Steady-State Carrier Error Mean: %.3f Hz\n', ...
    acq_result.doppler, steady_carrier_error_mean);
fprintf('Carrier Convergence Time: %d ms\n', carrier_convergence_ms);
fprintf('Prompt Sign Flip Count: %d\n', sign_flip_count);
fprintf('Prompt Block States: +%d / -%d\n', positive_block_count, negative_block_count);
fprintf('=================================================================\n');

%% Multi-satellite batch tracking test
multi_prn_list = [1, 5, 12, 20];
multi_cn0_list = [45, 42, 40, 38];
multi_doppler_list = [1800, -2500, 600, -5200];
multi_code_phase_list = [0, 128.5, 511.25, 860.75];

multi_signal_params = struct();
multi_signal_params.prn_list = multi_prn_list;
multi_signal_params.fs = fs;
multi_signal_params.fIF = f_if;
multi_signal_params.duration = 120e-3;
multi_signal_params.cn0_list = multi_cn0_list;
multi_signal_params.doppler_list = multi_doppler_list;
multi_signal_params.code_phase_list = multi_code_phase_list;
multi_signal_params.add_noise = false;

multi_tx_signal = generate_gps_signal(multi_signal_params);
multi_tx_signal = apply_test_navigation_bits(multi_tx_signal, fs, 20);

multi_channel_params = struct();
multi_channel_params.fs = fs;
multi_channel_params.delay_samples = 3600.25;
multi_channel_params.doppler_extra = 0;
multi_channel_params.cn0_db = 55;
multi_channel_params.multipath = [];

multi_rx_signal = channel_model(multi_tx_signal, multi_channel_params);
multi_acq_results = acquisition_all(multi_rx_signal, 1:32, acq_params);
detected_indices = find([multi_acq_results.detected]);

assert(all(ismember(multi_prn_list, detected_indices)), ...
    'At least one present satellite was missed in the multi-satellite test.');

multi_trk_params = trk_params;
multi_trk_params.total_ms = 100;

multi_trk_results = tracking_all(multi_rx_signal, multi_acq_results(detected_indices), multi_trk_params);

fprintf('================ Multi-Satellite Tracking Report ================\n');
fprintf('Detected PRNs: %s\n', mat2str(detected_indices));
for result_index = 1:numel(multi_trk_results)
    result = multi_trk_results(result_index);
    if isempty(result.carrier_freq)
        continue;
    end
    fprintf('PRN %2d | Final Carrier %.2f Hz | Final Code %.2f Hz\n', ...
        result.prn, result.carrier_freq(end), result.code_freq(end));
end
fprintf('================================================================\n');

function signal_out = apply_test_navigation_bits(signal_in, fs, bit_period_ms)
    num_samples = numel(signal_in);
    samples_per_bit = round(fs * bit_period_ms * 1e-3);
    num_bits = ceil(num_samples / samples_per_bit);
    bit_sequence = (-1) .^ (0:(num_bits - 1));
    bit_samples = repelem(bit_sequence, samples_per_bit);
    signal_out = signal_in(:).' .* bit_samples(1:num_samples);
end

function convergence_ms = estimate_convergence_ms(error_series, tolerance_hz, window_length)
    convergence_ms = inf;

    for sample_index = 1:(numel(error_series) - window_length + 1)
        if all(error_series(sample_index:(sample_index + window_length - 1)) < tolerance_hz)
            convergence_ms = sample_index;
            return;
        end
    end
end
