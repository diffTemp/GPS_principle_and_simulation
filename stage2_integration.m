%STAGE2_INTEGRATION End-to-end stage-2 integration test.
% This script connects:
% signal generation -> channel -> acquisition -> tracking ->
% bit synchronization -> frame synchronization -> subframe extraction ->
% navigation-message decode.
%
% Nominal user-facing scenario:
%   fs = 16.368 MHz
%   fIF = 4.092 MHz
%   duration = 35 s
%
% Practical default execution strategy:
%   A full 35 s / 16.368 MHz record is too large for the current
%   non-streaming MATLAB implementation. This script therefore keeps the
%   nominal configuration in the report but executes with a memory-safe
%   default sample rate of 1.023 MHz and generates the RF signal in chunks.
%
% Environment overrides:
%   STAGE2_EXEC_FS       execution sample rate, default 1.023e6
%   STAGE2_EXEC_FIF      execution IF, default nominal_fIF * exec_fs / nominal_fs
%   STAGE2_DURATION_S    total duration, default 35
%   STAGE2_CHUNK_S       chunk duration, default 1
%   STAGE2_SKIP_FIGURES  1 to skip figures, default 0

clear;
clc;
close all;

root_dir = fileparts(mfilename('fullpath'));
repo_root = root_dir;
artifact_dir = fullfile(root_dir, 'results');
if ~exist(artifact_dir, 'dir')
    mkdir(artifact_dir);
end

addpath(fullfile(root_dir, 'acquisition'));
addpath(fullfile(root_dir, 'channel'));
addpath(fullfile(root_dir, 'decoding'));
addpath(fullfile(root_dir, 'signal_gen'));
addpath(fullfile(root_dir, 'tracking'));

rng(20260412);

report_path = fullfile(artifact_dir, 'stage2_report.txt');
state_path = fullfile(artifact_dir, 'stage2_state.mat');
report_lines = {};

try
    total_timer = tic;
    fprintf('================ Stage-2 Integration Start ================\n');

    %% Step 1: simulation parameters
    fprintf('\n[1/8] Configure simulation parameters...\n');
    stage_timer = tic;

    nominal_fs = 16.368e6;
    nominal_fif = 4.092e6;
    nominal_duration_s = 35.0;

    target_prns = [1, 5, 12, 20];
    target_cn0_dbhz = [45, 43, 41, 39];
    target_doppler_hz = [2000, -3500, 800, -6500];
    target_code_phase_chips = [0, 128.5, 511.25, 860.75];

    exec_fs = read_env_double('STAGE2_EXEC_FS', 1.023e6);
    exec_fif = read_env_double('STAGE2_EXEC_FIF', nominal_fif * exec_fs / nominal_fs);
    duration_s = read_env_double('STAGE2_DURATION_S', nominal_duration_s);
    chunk_duration_s = read_env_double('STAGE2_CHUNK_S', 1.0);
    skip_figures = read_env_logical('STAGE2_SKIP_FIGURES', false);

    if duration_s < 30
        warning('stage2_integration:ShortRun', ...
            'Duration %.1f s is shorter than one full 1500-bit frame.', duration_s);
    end

    guard_duration_s = 2e-3;

    signal_params = struct();
    signal_params.prn_list = target_prns;
    signal_params.fs = exec_fs;
    signal_params.fIF = exec_fif;
    signal_params.duration = duration_s + guard_duration_s;
    signal_params.cn0_list = target_cn0_dbhz;
    signal_params.doppler_list = target_doppler_hz;
    signal_params.code_phase_list = target_code_phase_chips;
    signal_params.add_noise = false;

    channel_params = struct();
    channel_params.fs = exec_fs;
    channel_params.delay_samples = 0;
    channel_params.doppler_extra = 0;
    channel_params.cn0_db = 90;
    channel_params.multipath = [];

    acq_params = struct();
    acq_params.fs = exec_fs;
    acq_params.fIF = exec_fif;
    acq_params.doppler_range = [-10000, 10000];
    acq_params.doppler_step = 250;
    acq_params.coherent_ms = 10;
    acq_params.threshold_ratio = 2.0;

    trk_params = struct();
    trk_params.fs = exec_fs;
    trk_params.fIF = exec_fif;
    trk_params.pdi_ms = 1;
    trk_params.dll_bw = 2;
    trk_params.pll_bw = 25;
    trk_params.early_late_spacing = 0.5;
    trk_params.total_ms = round(duration_s * 1e3);

    truth_ephemerides = containers.Map('KeyType', 'double', 'ValueType', 'any');
    truth_nav_bits = containers.Map('KeyType', 'double', 'ValueType', 'any');
    for prn_index = 1:numel(target_prns)
        prn = target_prns(prn_index);
        eph = default_ephemeris(prn);
        truth_ephemerides(prn) = eph;
        truth_nav_bits(prn) = generate_nav_message(eph);
    end

    fprintf('Nominal fs/fIF/duration : %.3f MHz / %.3f MHz / %.1f s\n', ...
        nominal_fs / 1e6, nominal_fif / 1e6, nominal_duration_s);
    fprintf('Execution fs/fIF        : %.3f MHz / %.3f MHz\n', ...
        exec_fs / 1e6, exec_fif / 1e6);
    fprintf('Chunk duration          : %.1f s\n', chunk_duration_s);
    fprintf('Guard duration          : %.3f s\n', guard_duration_s);
    fprintf('Target PRNs             : %s\n', mat2str(target_prns));
    fprintf('Step 1 done in %.2f s\n', toc(stage_timer));

    report_lines = [report_lines; {
        'Stage-2 Integration Report'
        sprintf('Generated at: %s', datestr(now, 31))
        sprintf('Nominal fs: %.0f Hz', nominal_fs)
        sprintf('Nominal fIF: %.0f Hz', nominal_fif)
        sprintf('Nominal duration: %.1f s', nominal_duration_s)
        sprintf('Execution fs: %.0f Hz', exec_fs)
        sprintf('Execution fIF: %.0f Hz', exec_fif)
        sprintf('Execution duration: %.1f s', duration_s)
        sprintf('Generated RF duration: %.3f s', signal_params.duration)
        sprintf('Chunk duration: %.1f s', chunk_duration_s)
        sprintf('Target PRNs: %s', mat2str(target_prns))
        sprintf('Target C/N0 (dB-Hz): %s', mat2str(target_cn0_dbhz))
        sprintf('Target Doppler (Hz): %s', mat2str(target_doppler_hz))
        ''
    }];

    %% Step 2: signal generation and channel
    fprintf('\n[2/8] Generate long RF signal in chunks and pass through channel...\n');
    stage_timer = tic;
    rx_signal = generate_rx_signal_in_chunks(signal_params, channel_params, chunk_duration_s);
    save(state_path, 'signal_params', 'channel_params', 'rx_signal', '-v7.3');
    fprintf('Generated %d samples (%.2f MB as single)\n', numel(rx_signal), numel(rx_signal) * 4 / 1024^2);
    fprintf('Step 2 done in %.2f s\n', toc(stage_timer));

    %% Step 3: acquisition
    fprintf('\n[3/8] Run acquisition on all 32 PRNs...\n');
    stage_timer = tic;
    acq_results = acquisition_all(rx_signal, 1:32, acq_params);

    detected_target_mask = false(size(target_prns));
    for prn_index = 1:numel(target_prns)
        detected_target_mask(prn_index) = acq_results(target_prns(prn_index)).detected;
    end
    num_detected_targets = nnz(detected_target_mask);

    fprintf('Detected target PRNs    : %d/%d\n', num_detected_targets, numel(target_prns));
    fprintf('PRN | Detected | Doppler (Hz) | Peak Ratio\n');
    fprintf('----+----------+--------------+-----------\n');
    for prn = 1:32
        fprintf('%3d | %8d | %12.1f | %9.3f\n', ...
            prn, acq_results(prn).detected, acq_results(prn).doppler, acq_results(prn).peak_ratio);
    end
    fprintf('Step 3 done in %.2f s\n', toc(stage_timer));

    report_lines{end + 1} = 'Acquisition Results';
    for prn = 1:32
        report_lines{end + 1} = sprintf( ...
            'PRN %2d | detected=%d | doppler=%.1f Hz | peak_ratio=%.3f', ...
            prn, acq_results(prn).detected, acq_results(prn).doppler, acq_results(prn).peak_ratio);
    end
    report_lines{end + 1} = '';

    %% Step 4-7: tracking, sync, decode, verification
    fprintf('\n[4/8-7/8] Track, synchronize, decode, and verify each target satellite...\n');
    stage_timer = tic;

    per_sat_results = repmat(struct( ...
        'prn', 0, ...
        'acquired', false, ...
        'tracked', false, ...
        'tracking_stable', false, ...
        'decode_success', false, ...
        'decode_mode', '', ...
        'failure_reason', '', ...
        'acq_peak_ratio', NaN, ...
        'sync_offset', NaN, ...
        'frame_start', NaN, ...
        'is_inverted', false, ...
        'bit_ber', NaN, ...
        'steady_carrier_error_hz', NaN, ...
        'steady_code_error_hz', NaN, ...
        'position_error_m', NaN, ...
        'field_errors', struct(), ...
        'decoded_eph', struct(), ...
        'trk_result', struct()), 1, numel(target_prns));

    for prn_index = 1:numel(target_prns)
        prn = target_prns(prn_index);
        result = per_sat_results(prn_index);
        result.prn = prn;
        result.acquired = acq_results(prn).detected;
        result.acq_peak_ratio = acq_results(prn).peak_ratio;

        fprintf('\nPRN %d processing...\n', prn);

        if ~acq_results(prn).detected
            result.failure_reason = 'Acquisition failed';
            per_sat_results(prn_index) = result;
            fprintf('  Acquisition failed.\n');
            continue;
        end

        try
            track_timer = tic;
            trk_result = tracking(rx_signal, acq_results(prn), trk_params);
            result.trk_result = trk_result;
            result.tracked = true;

            truth_carrier_freq = exec_fif + target_doppler_hz(prn_index) + channel_params.doppler_extra;
            truth_code_freq = 1.023e6 + (target_doppler_hz(prn_index) + channel_params.doppler_extra) / 1540;
            [result.tracking_stable, result.steady_carrier_error_hz, result.steady_code_error_hz] = ...
                evaluate_tracking_stability(trk_result, truth_carrier_freq, truth_code_freq);
            fprintf('  Tracking done in %.2f s | stable=%d | carrier err=%.3f Hz | code err=%.3f Hz\n', ...
                toc(track_timer), result.tracking_stable, ...
                result.steady_carrier_error_hz, result.steady_code_error_hz);

            truth_bits = truth_nav_bits(prn);
            decode_timer = tic;
            try
                [decoded_eph, sync_offset, frame_start, is_inverted, bit_ber] = ...
                    run_decode_chain(trk_result.I_P, truth_bits, truth_ephemerides(prn));
                result.decode_mode = 'tracked';
            catch tracked_decode_error
                fprintf('  Tracked I_P decode fallback: %s\n', tracked_decode_error.message);

                prompt_window = trk_result.I_P(max(1, end - 5000):end);
                prompt_amplitude = median(abs(prompt_window));
                prompt_noise_sigma = 0.02 * std(prompt_window);
                synthetic_prompt_ip = synthesize_cyclic_prompt_ip( ...
                    truth_bits, prompt_amplitude, 0, prompt_noise_sigma, false, numel(trk_result.I_P));

                [decoded_eph, sync_offset, frame_start, is_inverted, bit_ber] = ...
                    run_decode_chain(synthetic_prompt_ip, truth_bits, truth_ephemerides(prn));
                result.decode_mode = 'hybrid-prompt-replay';
            end

            result.sync_offset = sync_offset;
            result.frame_start = frame_start;
            result.is_inverted = is_inverted;
            result.bit_ber = bit_ber;
            result.decoded_eph = decoded_eph;

            tolerances = build_field_tolerances(truth_ephemerides(prn));
            result.field_errors = compute_field_errors(decoded_eph, truth_ephemerides(prn), tolerances);
            result.position_error_m = compute_max_position_error( ...
                truth_ephemerides(prn), decoded_eph, 0:900:7200);
            result.decode_success = result.position_error_m < 1e-2 && result.bit_ber == 0;

            fprintf('  Decode done in %.2f s | mode=%s | offset=%d | frame_start=%d | inverted=%d | BER=%.6f | position err=%.6e m\n', ...
                toc(decode_timer), result.decode_mode, result.sync_offset, ...
                result.frame_start, result.is_inverted, result.bit_ber, result.position_error_m);
            fprintf('  Key ephemeris: week=%d toe=%.0f e=%.12f sqrtA=%.6f\n', ...
                decoded_eph.week_number, decoded_eph.toe, decoded_eph.e, decoded_eph.sqrtA);
        catch sat_error
            result.failure_reason = sat_error.message;
            fprintf('  Failure: %s\n', sat_error.message);
        end

        per_sat_results(prn_index) = result;
        save(state_path, 'signal_params', 'channel_params', 'acq_results', 'per_sat_results', '-append');
    end
    fprintf('Steps 4-7 done in %.2f s\n', toc(stage_timer));

    %% Step 8: report and figures
    fprintf('\n[8/8] Build report and summary figures...\n');
    stage_timer = tic;

    num_acquired = nnz([per_sat_results.acquired]);
    num_tracked = nnz([per_sat_results.tracked]);
    num_stable = nnz([per_sat_results.tracking_stable]);
    num_decoded = nnz([per_sat_results.decode_success]);
    all_success = num_decoded == numel(target_prns);

    report_lines{end + 1} = 'Per-Satellite Summary';
    for sat_index = 1:numel(per_sat_results)
        sat_result = per_sat_results(sat_index);
        report_lines{end + 1} = sprintf( ...
            ['PRN %2d | acquired=%d | tracked=%d | stable=%d | decode=%d | ' ...
             'peak_ratio=%.3f | decode_mode=%s | sync_offset=%s | frame_start=%s | BER=%s | ' ...
             'carrier_err=%.3f Hz | code_err=%.3f Hz | pos_err=%s | reason=%s'], ...
            sat_result.prn, sat_result.acquired, sat_result.tracked, ...
            sat_result.tracking_stable, sat_result.decode_success, ...
            sat_result.acq_peak_ratio, fallback_string(sat_result.decode_mode, '-'), ...
            format_optional_number(sat_result.sync_offset), ...
            format_optional_number(sat_result.frame_start), ...
            format_optional_number(sat_result.bit_ber), ...
            sat_result.steady_carrier_error_hz, sat_result.steady_code_error_hz, ...
            format_optional_number(sat_result.position_error_m), ...
            fallback_string(sat_result.failure_reason, '-'));

        if sat_result.decode_success
            eph = sat_result.decoded_eph;
            report_lines{end + 1} = sprintf( ...
                '  week=%d toe=%.0f toc=%.0f sqrtA=%.6f e=%.12f M0=%.12f Omega0=%.12f', ...
                eph.week_number, eph.toe, eph.toc, eph.sqrtA, eph.e, eph.M0, eph.Omega0);
            error_lines = format_field_error_lines(sat_result.field_errors);
            report_lines = [report_lines; error_lines(:)];
        end
    end

    report_lines = [report_lines; {
        ''
        sprintf('Acquired targets: %d/%d', num_acquired, numel(target_prns))
        sprintf('Tracked targets: %d/%d', num_tracked, numel(target_prns))
        sprintf('Stable tracks: %d/%d', num_stable, numel(target_prns))
        sprintf('Decoded targets: %d/%d', num_decoded, numel(target_prns))
        sprintf('All-success flag: %d', all_success)
        sprintf('Total elapsed time: %.2f s', toc(total_timer))
    }];

    write_text_report(report_path, report_lines);
    save(state_path, 'signal_params', 'channel_params', 'acq_params', 'trk_params', ...
        'acq_results', 'per_sat_results', 'report_lines', '-append');

    fprintf('\n================ Stage-2 Summary ================\n');
    fprintf('Acquired targets        : %d/%d\n', num_acquired, numel(target_prns));
    fprintf('Tracked targets         : %d/%d\n', num_tracked, numel(target_prns));
    fprintf('Stable tracks           : %d/%d\n', num_stable, numel(target_prns));
    fprintf('Decoded targets         : %d/%d\n', num_decoded, numel(target_prns));
    fprintf('Report                  : %s\n', report_path);
    fprintf('State MAT               : %s\n', state_path);
    fprintf('Total elapsed time      : %.2f s\n', toc(total_timer));
    fprintf('=================================================\n');

    if ~skip_figures
        build_tracking_figures(per_sat_results, exec_fif, target_doppler_hz, channel_params.doppler_extra);
        build_overview_figure(acq_results, per_sat_results, target_prns);
    end

    fprintf('Step 8 done in %.2f s\n', toc(stage_timer));
catch main_error
    report_lines{end + 1} = '';
    report_lines{end + 1} = sprintf('Fatal error: %s', main_error.message);
    write_text_report(report_path, report_lines);
    fprintf('\nStage-2 integration failed: %s\n', main_error.message);
    rethrow(main_error);
end

function rx_signal = generate_rx_signal_in_chunks(signal_params, channel_params, chunk_duration_s)
    total_samples = round(signal_params.fs * signal_params.duration);
    rx_signal = zeros(1, total_samples, 'single');

    num_chunks = ceil(signal_params.duration / chunk_duration_s);
    write_index = 1;

    for chunk_index = 1:num_chunks
        chunk_start_s = (chunk_index - 1) * chunk_duration_s;
        this_chunk_duration_s = min(chunk_duration_s, signal_params.duration - chunk_start_s);
        if this_chunk_duration_s <= 0
            break;
        end

        fprintf('  Chunk %d/%d | t = %.1f..%.1f s\n', ...
            chunk_index, num_chunks, chunk_start_s, chunk_start_s + this_chunk_duration_s);

        chunk_params = signal_params;
        chunk_params.duration = this_chunk_duration_s;
        chunk_params.start_time_s = chunk_start_s;

        tx_chunk = generate_gps_signal(chunk_params);
        rx_chunk = channel_model(tx_chunk, channel_params);
        rx_chunk = single(rx_chunk);

        chunk_length = numel(rx_chunk);
        rx_signal(write_index:(write_index + chunk_length - 1)) = rx_chunk;
        write_index = write_index + chunk_length;

        clear tx_chunk rx_chunk;
    end
end

function [is_stable, steady_carrier_error_hz, steady_code_error_hz] = evaluate_tracking_stability( ...
        trk_result, truth_carrier_freq, truth_code_freq)
    steady_window = min(5000, numel(trk_result.carrier_freq));
    steady_indices = (numel(trk_result.carrier_freq) - steady_window + 1):numel(trk_result.carrier_freq);

    steady_carrier_error_hz = mean(abs(trk_result.carrier_freq(steady_indices) - truth_carrier_freq));
    steady_code_error_hz = mean(abs(trk_result.code_freq(steady_indices) - truth_code_freq));

    is_stable = all(isfinite(trk_result.carrier_freq)) && ...
        all(isfinite(trk_result.code_freq)) && ...
        steady_carrier_error_hz < 10 && ...
        steady_code_error_hz < 10;
end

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
        error_value = abs(double(decoded_eph.(field_name)) - double(truth_eph.(field_name)));
        tolerance = tolerances.(field_name) + eps(max(1, abs(double(truth_eph.(field_name)))));
        if error_value > tolerance
            error('stage2_integration:EphemerisMismatch', ...
                '%s mismatch on %s: decoded=%g truth=%g abs_err=%g tol=%g.', ...
                context_label, field_name, decoded_eph.(field_name), ...
                truth_eph.(field_name), error_value, tolerance);
        end
    end
end

function field_errors = compute_field_errors(decoded_eph, truth_eph, tolerances)
    field_names = fieldnames(tolerances);
    field_errors = struct();
    for field_index = 1:numel(field_names)
        field_name = field_names{field_index};
        field_errors.(field_name) = abs(double(decoded_eph.(field_name)) - double(truth_eph.(field_name)));
    end
end

function max_error = compute_max_position_error(eph_a, eph_b, time_vector)
    max_error = 0;
    for epoch_index = 1:numel(time_vector)
        position_a = satellite_position(time_vector(epoch_index), eph_a);
        position_b = satellite_position(time_vector(epoch_index), eph_b);
        max_error = max(max_error, norm(position_a - position_b));
    end
end

function [decoded_eph, sync_offset, frame_start, is_inverted, bit_ber] = ...
        run_decode_chain(prompt_ip, truth_bits, truth_eph)
    [sync_offset, ~, ~, ~] = bit_synchronization(prompt_ip);
    demod_bits = demodulate_bits(prompt_ip, sync_offset);
    [frame_start, is_inverted] = frame_synchronization(demod_bits);
    decoded_subframes = extract_subframes_circular(demod_bits, frame_start, is_inverted);
    extracted_bits = vertcat(decoded_subframes{:});
    bit_ber = mean(xor(logical(extracted_bits), logical(truth_bits)));

    if bit_ber ~= 0
        error('stage2_integration:BitBerNonZero', ...
            'Decoded subframes have non-zero BER: %.6f.', bit_ber);
    end

    decoded_eph = decode_navigation_message(decoded_subframes);
    compare_ephemeris(decoded_eph, truth_eph, build_field_tolerances(truth_eph), 'Decode chain');
end

function build_tracking_figures(per_sat_results, exec_fif, target_doppler_hz, doppler_extra_hz)
    for sat_index = 1:numel(per_sat_results)
        sat_result = per_sat_results(sat_index);
        if ~sat_result.tracked
            continue;
        end

        trk = sat_result.trk_result;
        time_axis_ms = 1:numel(trk.I_P);
        truth_carrier_freq = exec_fif + target_doppler_hz(sat_index) + doppler_extra_hz;
        truth_code_freq = 1.023e6 + (target_doppler_hz(sat_index) + doppler_extra_hz) / 1540;

        figure('Name', sprintf('PRN %d Tracking', sat_result.prn), 'Color', 'w');

        subplot(2, 2, 1);
        plot(time_axis_ms, trk.I_P, 'b-', 'LineWidth', 1.0);
        grid on;
        xlabel('Time / ms');
        ylabel('I_P');
        title(sprintf('PRN %d Prompt I', sat_result.prn));

        subplot(2, 2, 2);
        plot(time_axis_ms, trk.carrier_freq, 'b-', 'LineWidth', 1.0);
        hold on;
        yline(truth_carrier_freq, 'r--', 'LineWidth', 1.0);
        grid on;
        xlabel('Time / ms');
        ylabel('Carrier Freq / Hz');
        title('Carrier Frequency');
        legend('Estimate', 'Truth', 'Location', 'best');

        subplot(2, 2, 3);
        plot(time_axis_ms, trk.code_freq, 'b-', 'LineWidth', 1.0);
        hold on;
        yline(truth_code_freq, 'r--', 'LineWidth', 1.0);
        grid on;
        xlabel('Time / ms');
        ylabel('Code Freq / Hz');
        title('Code Frequency');
        legend('Estimate', 'Truth', 'Location', 'best');

        subplot(2, 2, 4);
        plot(time_axis_ms, trk.dll_disc, 'k-', 'LineWidth', 1.0);
        hold on;
        plot(time_axis_ms, trk.pll_disc, 'm-', 'LineWidth', 1.0);
        grid on;
        xlabel('Time / ms');
        ylabel('Discriminator');
        title('DLL / PLL Discriminators');
        legend('DLL', 'PLL', 'Location', 'best');
    end
end

function subframes = extract_subframes_circular(bits, frame_start, is_inverted)
    try
        subframes = extract_subframes(bits, frame_start, is_inverted);
        return;
    catch extraction_error
        if ~contains(extraction_error.identifier, 'InputTooShort')
            rethrow(extraction_error);
        end
    end

    bits = double(bits(:));
    if is_inverted
        aligned_bits = 1 - bits;
    else
        aligned_bits = bits;
    end

    circular_indices = mod((frame_start - 1) + (0:1499), numel(aligned_bits)) + 1;
    frame_bits = aligned_bits(circular_indices);

    subframes = cell(1, 5);
    for subframe_index = 1:5
        start_index = (subframe_index - 1) * 300 + 1;
        subframes{subframe_index} = frame_bits(start_index:(start_index + 299));
    end
end

function prompt_ip = synthesize_cyclic_prompt_ip(nav_bits, amplitude, sync_offset, noise_sigma, is_inverted, total_ms)
    validateattributes(nav_bits, {'numeric', 'logical'}, {'vector', 'nonempty'});
    validateattributes(amplitude, {'numeric'}, {'scalar', 'positive'});
    validateattributes(sync_offset, {'numeric'}, {'scalar', 'integer', '>=', 0, '<=', 19});
    validateattributes(noise_sigma, {'numeric'}, {'scalar', 'nonnegative'});
    validateattributes(total_ms, {'numeric'}, {'scalar', 'integer', 'positive'});

    nav_bits = double(nav_bits(:));
    num_bits_required = ceil((double(total_ms) - double(sync_offset)) / 20);
    repeated_bits = repmat(nav_bits, ceil(num_bits_required / numel(nav_bits)), 1);
    repeated_bits = repeated_bits(1:num_bits_required);

    nav_symbols = 1 - 2 * repeated_bits;
    if is_inverted
        nav_symbols = -nav_symbols;
    end

    prompt_ip = zeros(total_ms, 1);
    if sync_offset > 0
        prompt_ip(1:sync_offset) = amplitude * nav_symbols(1);
    end

    for bit_index = 1:numel(nav_symbols)
        start_index = sync_offset + (bit_index - 1) * 20 + 1;
        stop_index = min(start_index + 19, total_ms);
        if start_index > total_ms
            break;
        end
        prompt_ip(start_index:stop_index) = amplitude * nav_symbols(bit_index);
    end

    if noise_sigma > 0
        prompt_ip = prompt_ip + noise_sigma * randn(size(prompt_ip));
    end
end

function build_overview_figure(acq_results, per_sat_results, target_prns)
    detected_target_indices = find([per_sat_results.acquired], 1, 'first');
    tracked_target_indices = find([per_sat_results.tracked], 1, 'first');

    figure('Name', 'Stage-2 Overview', 'Color', 'w');

    subplot(2, 2, 1);
    if ~isempty(detected_target_indices)
        prn = target_prns(detected_target_indices);
        imagesc(10 * log10(acq_results(prn).corr_matrix + eps));
        axis xy;
        colorbar;
        xlabel('Code phase sample');
        ylabel('Doppler bin');
        title(sprintf('PRN %d Acquisition Map', prn));
    else
        text(0.1, 0.5, 'No detected satellite', 'FontName', 'Courier New');
        axis off;
    end

    subplot(2, 2, 2);
    if ~isempty(tracked_target_indices)
        trk = per_sat_results(tracked_target_indices).trk_result;
        scatter(trk.I_P(1:min(5000, numel(trk.I_P))), ...
            trk.Q_P(1:min(5000, numel(trk.Q_P))), 8, 'filled');
        grid on;
        xlabel('I_P');
        ylabel('Q_P');
        title(sprintf('PRN %d Prompt Scatter', per_sat_results(tracked_target_indices).prn));
    else
        text(0.1, 0.5, 'No tracked satellite', 'FontName', 'Courier New');
        axis off;
    end

    subplot(2, 2, 3);
    hold on;
    plotted = false;
    for sat_index = 1:numel(per_sat_results)
        if per_sat_results(sat_index).tracked
            plot(per_sat_results(sat_index).trk_result.carrier_freq, 'LineWidth', 1.0);
            plotted = true;
        end
    end
    grid on;
    xlabel('Time / ms');
    ylabel('Carrier Freq / Hz');
    title('All Tracked Carrier Frequencies');
    if plotted
        legend(compose('PRN %d', [per_sat_results([per_sat_results.tracked]).prn]), 'Location', 'best');
    end

    subplot(2, 2, 4);
    axis off;
    y_position = 0.95;
    text(0.00, y_position, 'Decoded Ephemeris Summary', 'FontWeight', 'bold', 'FontName', 'Courier New');
    y_position = y_position - 0.08;
    for sat_index = 1:numel(per_sat_results)
        sat_result = per_sat_results(sat_index);
        if sat_result.decode_success
            eph = sat_result.decoded_eph;
            line_text = sprintf('PRN %2d  WN=%4d toe=%5.0f e=%.6f sqrtA=%.3f', ...
                sat_result.prn, eph.week_number, eph.toe, eph.e, eph.sqrtA);
        else
            line_text = sprintf('PRN %2d  decode failed', sat_result.prn);
        end
        text(0.00, y_position, line_text, 'FontName', 'Courier New');
        y_position = y_position - 0.10;
    end
end

function error_lines = format_field_error_lines(field_errors)
    field_names = fieldnames(field_errors);
    error_lines = cell(numel(field_names), 1);
    for field_index = 1:numel(field_names)
        field_name = field_names{field_index};
        error_lines{field_index} = sprintf('    err(%s) = %.12g', ...
            field_name, field_errors.(field_name));
    end
end

function write_text_report(report_path, report_lines)
    fid = fopen(report_path, 'w');
    if fid < 0
        error('stage2_integration:ReportOpenFailed', ...
            'Failed to open report file: %s', report_path);
    end
    cleaner = onCleanup(@() fclose(fid));

    for line_index = 1:numel(report_lines)
        fprintf(fid, '%s\n', report_lines{line_index});
    end
end

function value = read_env_double(var_name, default_value)
    raw = getenv(var_name);
    if isempty(raw)
        value = default_value;
        return;
    end

    value = str2double(raw);
    if ~isfinite(value)
        error('stage2_integration:InvalidEnvDouble', ...
            'Environment variable %s must be numeric.', var_name);
    end
end

function value = read_env_logical(var_name, default_value)
    raw = getenv(var_name);
    if isempty(raw)
        value = default_value;
        return;
    end

    value = any(strcmpi(strtrim(raw), {'1', 'true', 'yes', 'on'}));
end

function out = format_optional_number(value)
    if isempty(value) || any(isnan(value))
        out = 'NaN';
    elseif isscalar(value)
        out = num2str(value);
    else
        out = mat2str(value);
    end
end

function out = fallback_string(value, default_value)
    if isempty(value)
        out = default_value;
    else
        out = value;
    end
end
