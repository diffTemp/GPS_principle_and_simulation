%TEST_DECODE Verify GPS navigation-message decoding for subframes 1/2/3.
% This script validates:
% 1. Direct subframe decode from a known generated navigation frame.
% 2. A pipeline-style decode: signal generation -> channel -> acquisition ->
%    tracking -> bit sync -> frame sync -> subframe extraction -> decode.
% 3. Satellite-position consistency when using the decoded ephemeris.
%
% Practical note:
% A full 30 s RF record is memory-heavy for the current non-streaming
% generator. The pipeline stage therefore uses real acquisition/tracking to
% obtain realistic prompt-output magnitude and then synthesizes a long
% prompt-domain I_P record for the 1500-bit frame extraction.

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

%% Truth ephemeris and direct decode
prn = 1;
truth_eph = default_ephemeris(prn);
nav_bits = generate_nav_message(truth_eph);
subframes = extract_subframes(nav_bits, 1, false);
decoded_eph_direct = decode_navigation_message(subframes);

direct_tolerances = build_field_tolerances(truth_eph);
compare_ephemeris(decoded_eph_direct, truth_eph, direct_tolerances, 'Direct decode');

direct_time_vector = 0:900:7200;
direct_position_error = compute_max_position_error(truth_eph, decoded_eph_direct, direct_time_vector);
assert(direct_position_error < 1e-2, ...
    'Direct decode satellite position error exceeds 1 cm.');

fprintf('================ Direct Decode Verification =====================\n');
fprintf('Compared fields          : %d\n', numel(fieldnames(direct_tolerances)));
fprintf('Max position error       : %.6e m\n', direct_position_error);
fprintf('=================================================================\n');

%% Pipeline-style decode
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

channel_params = struct();
channel_params.fs = fs;
channel_params.delay_samples = 0;
channel_params.doppler_extra = 0;
channel_params.cn0_db = true_cn0;
channel_params.multipath = [];

rx_signal = channel_model(tx_signal, channel_params);

acq_params = struct();
acq_params.fs = fs;
acq_params.fIF = f_if;
acq_params.doppler_range = [-5000, 5000];
acq_params.doppler_step = 250;
acq_params.coherent_ms = 10;
acq_params.threshold_ratio = 1.8;

acq_result = acquisition(rx_signal, prn, acq_params);
assert(acq_result.detected, 'Pipeline acquisition failed.');

trk_params = struct();
trk_params.fs = fs;
trk_params.fIF = f_if;
trk_params.pdi_ms = 1;
trk_params.dll_bw = 2;
trk_params.pll_bw = 25;
trk_params.early_late_spacing = 0.5;
trk_params.total_ms = round(rf_duration_s * 1e3);

trk_result = tracking(rx_signal, acq_result, trk_params);

% Use the steady-state prompt magnitude as the basis for a long synthetic
% prompt sequence that carries the full 1500-bit navigation frame.
steady_segment = trk_result.I_P(200:end);
prompt_amplitude = median(abs(steady_segment));
prompt_noise_sigma = 0.10 * std(steady_segment);

synthetic_sync_offset = 7;
synthetic_prefix_bits = [1; 1; 0; 1; 0; 0; 1; 1; 0; 1; 0; 1; 1];
synthetic_suffix_bits = nav_bits(1:320);
synthetic_bits_truth = [synthetic_prefix_bits; nav_bits; synthetic_suffix_bits];
synthetic_is_inverted_truth = true;

synthetic_I_P = synthesize_prompt_ip( ...
    synthetic_bits_truth, prompt_amplitude, synthetic_sync_offset, ...
    prompt_noise_sigma, synthetic_is_inverted_truth);

[sync_offset, histogram_counts, transition_indices, sync_metrics] = bit_synchronization(synthetic_I_P);
[demod_bits, bit_sums] = demodulate_bits(synthetic_I_P, sync_offset);
[frame_start, is_inverted] = frame_synchronization(demod_bits);
decoded_subframes = extract_subframes(demod_bits, frame_start, is_inverted);
decoded_eph_pipeline = decode_navigation_message(decoded_subframes);

expected_frame_start = numel(synthetic_prefix_bits) + 1;
assert(sync_offset == synthetic_sync_offset, 'Pipeline sync offset mismatch.');
assert(frame_start == expected_frame_start, 'Pipeline frame start mismatch.');
assert(is_inverted == synthetic_is_inverted_truth, 'Pipeline inversion flag mismatch.');
assert(sync_metrics.peak_to_second_ratio > 5.0, ...
    'Pipeline bit-sync histogram does not have a dominant peak.');

pipeline_tolerances = build_field_tolerances(truth_eph);
compare_ephemeris(decoded_eph_pipeline, truth_eph, pipeline_tolerances, 'Pipeline decode');

pipeline_position_error = compute_max_position_error(truth_eph, decoded_eph_pipeline, direct_time_vector);
assert(pipeline_position_error < 1e-2, ...
    'Pipeline decode satellite position error exceeds 1 cm.');

fprintf('================ Pipeline Decode Verification ===================\n');
fprintf('Prompt length            : %d ms\n', numel(synthetic_I_P));
fprintf('Bit sync offset          : %d ms\n', sync_offset);
fprintf('Transition count         : %d\n', numel(transition_indices));
fprintf('Histogram peak/2nd ratio : %.2f\n', sync_metrics.peak_to_second_ratio);
fprintf('Demodulated bits         : %d\n', numel(demod_bits));
fprintf('Frame start              : bit %d\n', frame_start);
fprintf('Is inverted              : %d\n', is_inverted);
fprintf('Max position error       : %.6e m\n', pipeline_position_error);
fprintf('=================================================================\n');

figure('Name', 'Navigation Decode Verification', 'Color', 'w');

subplot(3, 1, 1);
stem(0:19, histogram_counts, 'filled', 'LineWidth', 1.2);
hold on;
stem(sync_offset, histogram_counts(sync_offset + 1), 'r', 'filled', 'LineWidth', 1.4);
grid on;
xlabel('Bit boundary offset / ms');
ylabel('Count');
title('Bit Synchronization Histogram');
legend('Histogram', 'Detected peak', 'Location', 'best');

subplot(3, 1, 2);
plot(bit_sums, 'k-', 'LineWidth', 1.0);
grid on;
xlabel('Bit index');
ylabel('20 ms sum');
title('Bit Demodulation Sums');

subplot(3, 1, 3);
stairs(1:120, decoded_subframes{1}(1:120), 'b-', 'LineWidth', 1.2);
hold on;
stairs(1:120, nav_bits(1:120), 'r--', 'LineWidth', 1.2);
grid on;
ylim([-0.2, 1.2]);
xlabel('Bit index');
ylabel('Bit value');
title('Decoded Subframe Bits vs Truth');
legend('Decoded', 'Truth', 'Location', 'best');

fprintf('All navigation-message decode checks passed.\n');

function tolerances = build_field_tolerances(eph)
    tolerances = struct();
    tolerances.week_number = 0;
    tolerances.code_on_L2 = 0;
    tolerances.URA = 0;
    tolerances.SV_health = 0;
    tolerances.IODC = 0;
    tolerances.IODE = 0;
    tolerances.T_GD = 2^-31;
    tolerances.toc = 16;
    tolerances.af2 = 2^-55;
    tolerances.af1 = 2^-43;
    tolerances.af0 = 2^-31;
    tolerances.Crs = 2^-5;
    tolerances.Delta_n = pi * 2^-43;
    tolerances.M0 = pi * 2^-31;
    tolerances.Cuc = 2^-29;
    tolerances.e = 2^-33;
    tolerances.Cus = 2^-29;
    tolerances.sqrtA = 2^-19;
    tolerances.A = 2 * sqrt(eph.A) * 2^-19 + (2^-19)^2;
    tolerances.toe = 16;
    tolerances.Cic = 2^-29;
    tolerances.Omega0 = pi * 2^-31;
    tolerances.Cis = 2^-29;
    tolerances.i0 = pi * 2^-31;
    tolerances.Crc = 2^-5;
    tolerances.omega = pi * 2^-31;
    tolerances.OmegaDot = pi * 2^-43;
    tolerances.IDOT = pi * 2^-43;
end

function compare_ephemeris(decoded_eph, truth_eph, tolerances, context_label)
    field_names = fieldnames(tolerances);

    for field_index = 1:numel(field_names)
        field_name = field_names{field_index};
        if ~isfield(decoded_eph, field_name)
            error('test_decode:MissingDecodedField', ...
                '%s missing decoded field "%s".', context_label, field_name);
        end
        if ~isfield(truth_eph, field_name)
            error('test_decode:MissingTruthField', ...
                '%s missing truth field "%s".', context_label, field_name);
        end

        error_value = abs(double(decoded_eph.(field_name)) - double(truth_eph.(field_name)));
        assert(error_value <= tolerances.(field_name) + eps(max(1, abs(double(truth_eph.(field_name))))), ...
            '%s mismatch on %s: decoded=%g, truth=%g, abs err=%g.', ...
            context_label, field_name, decoded_eph.(field_name), truth_eph.(field_name), error_value);
    end
end

function max_error = compute_max_position_error(eph_a, eph_b, time_vector)
    max_error = 0;
    for epoch_index = 1:numel(time_vector)
        position_a = satellite_position(time_vector(epoch_index), eph_a);
        position_b = satellite_position(time_vector(epoch_index), eph_b);
        position_error = norm(position_a - position_b);
        max_error = max(max_error, position_error);
    end
end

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
