%TEST_BIT_SYNC GPS navigation-bit synchronization and frame synchronization.
% This script verifies four steps on top of tracking() prompt outputs:
% 1. Bit synchronization from 1 ms I_P samples.
% 2. 20 ms coherent integration and bit demodulation.
% 3. Frame synchronization using the TLM preamble.
% 4. Extraction of five 300-bit subframes.
%
% Practical note:
% - A 1 s prompt sequence is enough for bit synchronization and demodulation.
% - Frame synchronization needs at least 6.2 s because two preambles must
%   be observed 300 bits apart.
% - Five-subframe extraction needs 1500 bits = 30 s. Generating a full
%   30 s RF record with the current non-streaming signal generator is
%   memory-heavy, so this script uses:
%     Stage A: real RF -> acquisition -> tracking, for true-interface verification.
%     Stage B: long synthetic prompt-domain I_P, for full frame synchronization
%              and five-subframe extraction.

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
addpath(current_dir);
addpath(fullfile(current_dir, '..', 'acquisition'));
addpath(fullfile(current_dir, '..', 'channel'));
addpath(fullfile(current_dir, '..', 'signal_gen'));
addpath(fullfile(current_dir, '..', 'tracking'));

rng(20260412);

%% Common truth data
prn = 1;
true_nav_bits = generate_nav_message(default_ephemeris(prn));
expected_preamble = [1; 0; 0; 0; 1; 0; 1; 1];

%% Stage A: RF chain verification with acquisition and tracking
% 1 s is sufficient to verify the real tracking() output can support
% bit synchronization and 20 ms bit demodulation.
fs = 1.023e6;
f_if = 0.25e6;
true_cn0 = 45;
true_doppler = 1500;
rf_duration_s = 1.0;

signal_params = struct();
signal_params.prn_list = prn;
signal_params.fs = fs;
signal_params.fIF = f_if;
signal_params.duration = rf_duration_s;
signal_params.cn0_list = true_cn0;
signal_params.doppler_list = true_doppler;
signal_params.code_phase_list = 0;
signal_params.add_noise = false;

tx_signal = generate_gps_signal(signal_params);
rx_signal = tx_signal;

acq_params = struct();
acq_params.fs = fs;
acq_params.fIF = f_if;
acq_params.doppler_range = [-5000, 5000];
acq_params.doppler_step = 250;
acq_params.coherent_ms = 10;
acq_params.threshold_ratio = 1.8;

acq_result = acquisition(rx_signal, prn, acq_params);
assert(acq_result.detected, 'Stage A acquisition failed.');

trk_params = struct();
trk_params.fs = fs;
trk_params.fIF = f_if;
trk_params.pdi_ms = 1;
trk_params.dll_bw = 2;
trk_params.pll_bw = 25;
trk_params.early_late_spacing = 0.5;
trk_params.total_ms = round(rf_duration_s * 1e3);

trk_result = tracking(rx_signal, acq_result, trk_params);

[rf_sync_offset, rf_hist_counts, rf_transition_indices, rf_metrics] = bit_synchronization(trk_result.I_P);
[rf_bits, rf_bit_sums] = demodulate_bits(trk_result.I_P, rf_sync_offset);

[rf_best_ber, rf_truth_start, rf_truth_inverted] = align_with_truth(rf_bits, true_nav_bits);
rf_truth_bits = build_truth_slice(true_nav_bits, rf_truth_start, numel(rf_bits), rf_truth_inverted);

assert(rf_metrics.peak_to_second_ratio > 2.0, ...
    'Stage A bit-sync histogram does not show a dominant peak.');
assert(rf_best_ber == 0, ...
    'Stage A demodulated bits do not match the transmitted truth bits.');

fprintf('================ Stage A: RF Tracking Validation ================\n');
fprintf('Tracking duration        : %.1f s (%d ms)\n', rf_duration_s, trk_params.total_ms);
fprintf('Bit sync offset          : %d ms\n', rf_sync_offset);
fprintf('Transition count         : %d\n', rf_metrics.num_transitions);
fprintf('Histogram peak/2nd ratio : %.2f\n', rf_metrics.peak_to_second_ratio);
fprintf('Demodulated bits         : %d\n', numel(rf_bits));
fprintf('Best BER vs truth        : %.6f\n', rf_best_ber);
fprintf('Note                     : 1 s only verifies bit sync/demod, not frame sync\n');
fprintf('=================================================================\n');

figure('Name', 'Stage A - RF Tracking Bit Synchronization', 'Color', 'w');

subplot(3, 1, 1);
plot(1:400, trk_result.I_P(1:400), 'b-', 'LineWidth', 1.0);
grid on;
xlabel('Time / ms');
ylabel('I_P');
title('First 400 ms Prompt Correlator Output');

subplot(3, 1, 2);
stem(0:19, rf_hist_counts, 'filled', 'LineWidth', 1.2);
hold on;
stem(rf_sync_offset, rf_hist_counts(rf_sync_offset + 1), 'r', 'filled', 'LineWidth', 1.4);
grid on;
xlabel('Bit boundary offset / ms');
ylabel('Count');
title('Bit Transition Histogram');
legend('Histogram', 'Detected Peak', 'Location', 'best');

subplot(3, 1, 3);
stairs(1:min(80, numel(rf_bits)), rf_bits(1:min(80, numel(rf_bits))), 'b-', 'LineWidth', 1.2);
hold on;
stairs(1:min(80, numel(rf_truth_bits)), rf_truth_bits(1:min(80, numel(rf_truth_bits))), 'r--', 'LineWidth', 1.2);
grid on;
ylim([-0.2, 1.2]);
xlabel('Bit index');
ylabel('Bit value');
title('Demodulated Bits vs Truth (First 80 Bits)');
legend('Received', 'Truth', 'Location', 'best');

figure('Name', 'Stage A - Bit Decision Statistics', 'Color', 'w');
subplot(2, 1, 1);
plot(rf_bit_sums, 'k-', 'LineWidth', 1.0);
grid on;
xlabel('Bit index');
ylabel('20 ms sum');
title('20 ms Coherent Bit Sums');

subplot(2, 1, 2);
scatter(rf_transition_indices, mod(rf_transition_indices, 20), 16, 'filled');
grid on;
xlabel('Transition index / ms');
ylabel('mod 20');
title('Prompt Sign Transition Positions');

%% Stage B: Long prompt-domain validation for full 1500-bit extraction
% The prompt-domain sequence emulates the steady-state output of tracking():
% one I_P value per ms, same 20 ms navigation-bit persistence, optional
% whole-stream inversion, and additive prompt noise.
steady_start_ms = 200;
steady_segment = trk_result.I_P(steady_start_ms:end);
prompt_amplitude = median(abs(steady_segment));
prompt_noise_sigma = 0.10 * std(steady_segment);

synthetic_sync_offset = 7;
synthetic_prefix_bits = [1; 1; 0; 1; 0; 0; 1; 1; 0; 1; 0; 1; 1];
synthetic_suffix_bits = true_nav_bits(1:320);
synthetic_bits_truth = [synthetic_prefix_bits; true_nav_bits; synthetic_suffix_bits];
synthetic_is_inverted_truth = true;

synthetic_I_P = synthesize_prompt_ip( ...
    synthetic_bits_truth, prompt_amplitude, synthetic_sync_offset, ...
    prompt_noise_sigma, synthetic_is_inverted_truth);

[syn_sync_offset, syn_hist_counts, syn_transition_indices, syn_metrics] = bit_synchronization(synthetic_I_P);
[syn_bits, syn_bit_sums] = demodulate_bits(synthetic_I_P, syn_sync_offset);
[syn_frame_start, syn_is_inverted] = frame_synchronization(syn_bits);
syn_subframes = extract_subframes(syn_bits, syn_frame_start, syn_is_inverted);
syn_extracted_bits = vertcat(syn_subframes{:});

expected_frame_start = numel(synthetic_prefix_bits) + 1;
expected_is_inverted = synthetic_is_inverted_truth;
syn_ber = mean(xor(logical(syn_extracted_bits), logical(true_nav_bits)));
syn_detected_preamble = syn_bits(syn_frame_start:(syn_frame_start + 7));

assert(syn_sync_offset == synthetic_sync_offset, ...
    'Stage B bit synchronization offset does not match the synthetic truth.');
assert(syn_metrics.peak_to_second_ratio > 5.0, ...
    'Stage B histogram peak is not sufficiently dominant.');
assert(syn_frame_start == expected_frame_start, ...
    'Stage B frame start does not match the known frame position.');
assert(syn_is_inverted == expected_is_inverted, ...
    'Stage B failed to resolve the whole-stream inversion.');
assert(isequal(resolve_preamble_polarity(syn_detected_preamble, syn_is_inverted), expected_preamble), ...
    'Stage B detected preamble is inconsistent with the GPS TLM preamble.');
assert(numel(syn_subframes) == 5, 'Stage B did not extract five subframes.');
assert(syn_ber == 0, 'Stage B BER is not zero.');

fprintf('================ Stage B: Full Frame Extraction =================\n');
fprintf('Synthetic prompt length   : %d ms\n', numel(synthetic_I_P));
fprintf('Bit sync offset           : %d ms\n', syn_sync_offset);
fprintf('Transition count          : %d\n', syn_metrics.num_transitions);
fprintf('Histogram peak/2nd ratio  : %.2f\n', syn_metrics.peak_to_second_ratio);
fprintf('Demodulated bits          : %d\n', numel(syn_bits));
fprintf('Frame start               : bit %d\n', syn_frame_start);
fprintf('Is inverted               : %d\n', syn_is_inverted);
fprintf('Extracted subframes       : %d x 300 bit\n', numel(syn_subframes));
fprintf('BER over 1500 truth bits  : %.6f\n', syn_ber);
fprintf('=================================================================\n');

figure('Name', 'Stage B - Full 1500-bit Validation', 'Color', 'w');

subplot(3, 1, 1);
plot(1:500, synthetic_I_P(1:500), 'b-', 'LineWidth', 1.0);
grid on;
xlabel('Time / ms');
ylabel('I_P');
title('Synthetic Prompt Output (First 500 ms)');

subplot(3, 1, 2);
stem(0:19, syn_hist_counts, 'filled', 'LineWidth', 1.2);
hold on;
stem(syn_sync_offset, syn_hist_counts(syn_sync_offset + 1), 'r', 'filled', 'LineWidth', 1.4);
grid on;
xlabel('Bit boundary offset / ms');
ylabel('Count');
title('Synthetic Bit Transition Histogram');
legend('Histogram', 'Detected Peak', 'Location', 'best');

subplot(3, 1, 3);
stairs(1:120, syn_extracted_bits(1:120), 'b-', 'LineWidth', 1.2);
hold on;
stairs(1:120, true_nav_bits(1:120), 'r--', 'LineWidth', 1.2);
grid on;
ylim([-0.2, 1.2]);
xlabel('Bit index');
ylabel('Bit value');
title('Extracted Frame Bits vs Truth (First 120 Bits)');
legend('Extracted', 'Truth', 'Location', 'best');

figure('Name', 'Stage B - Bit Statistics', 'Color', 'w');
subplot(2, 1, 1);
plot(syn_bit_sums, 'k-', 'LineWidth', 1.0);
grid on;
xlabel('Bit index');
ylabel('20 ms sum');
title('Synthetic 20 ms Coherent Bit Sums');

subplot(2, 1, 2);
scatter(syn_transition_indices, mod(syn_transition_indices, 20), 16, 'filled');
grid on;
xlabel('Transition index / ms');
ylabel('mod 20');
title('Synthetic Prompt Sign Transition Positions');

fprintf('All bit synchronization and frame synchronization checks passed.\n');

function prompt_ip = synthesize_prompt_ip(bits, amplitude, sync_offset, noise_sigma, is_inverted)
    validateattributes(bits, {'numeric', 'logical'}, {'vector', 'nonempty'});
    validateattributes(amplitude, {'numeric'}, {'scalar', 'positive'});
    validateattributes(sync_offset, {'numeric'}, {'scalar', 'integer', '>=', 0, '<=', 19});
    validateattributes(noise_sigma, {'numeric'}, {'scalar', 'nonnegative'});

    bits = double(bits(:));
    nav_symbols = 1 - 2 * bits;

    if is_inverted
        nav_symbols = -nav_symbols;
    end

    prompt_ip = zeros(sync_offset + 20 * numel(nav_symbols), 1);
    prompt_ip(1:sync_offset) = amplitude * nav_symbols(1);

    for bit_index = 1:numel(nav_symbols)
        start_index = sync_offset + (bit_index - 1) * 20 + 1;
        stop_index = start_index + 19;
        prompt_ip(start_index:stop_index) = amplitude * nav_symbols(bit_index);
    end

    if noise_sigma > 0
        prompt_ip = prompt_ip + noise_sigma * randn(size(prompt_ip));
    end
end

function [best_ber, best_start, best_is_inverted] = align_with_truth(bits, truth_bits)
    bits = double(bits(:));
    truth_bits = double(truth_bits(:));
    num_bits = numel(bits);
    frame_length = numel(truth_bits);

    best_ber = inf;
    best_start = 1;
    best_is_inverted = false;

    for start_index = 1:frame_length
        truth_slice = build_truth_slice(truth_bits, start_index, num_bits, false);
        ber_normal = mean(xor(logical(bits), logical(truth_slice)));

        if ber_normal < best_ber
            best_ber = ber_normal;
            best_start = start_index;
            best_is_inverted = false;
        end

        truth_slice_inverted = build_truth_slice(truth_bits, start_index, num_bits, true);
        ber_inverted = mean(xor(logical(bits), logical(truth_slice_inverted)));

        if ber_inverted < best_ber
            best_ber = ber_inverted;
            best_start = start_index;
            best_is_inverted = true;
        end
    end
end

function truth_slice = build_truth_slice(truth_bits, start_index, slice_length, is_inverted)
    truth_bits = double(truth_bits(:));
    frame_length = numel(truth_bits);
    indices = mod((start_index - 1) + (0:(slice_length - 1)), frame_length) + 1;
    truth_slice = truth_bits(indices);

    if is_inverted
        truth_slice = 1 - truth_slice;
    end
end

function resolved_preamble = resolve_preamble_polarity(detected_preamble, is_inverted)
    detected_preamble = double(detected_preamble(:));
    if is_inverted
        resolved_preamble = 1 - detected_preamble;
    else
        resolved_preamble = detected_preamble;
    end
end
