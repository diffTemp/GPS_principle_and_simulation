function tx_time = compute_transmit_time(trk_result, decoded_eph, sample_index)
%COMPUTE_TRANSMIT_TIME Estimate GPS transmit time from tracking observables.
%   tx_time = COMPUTE_TRANSMIT_TIME(trk_result, decoded_eph, sample_index)
%   uses the prompt correlator history to recover bit/frame timing, then
%   combines the current subframe TOW with integer-millisecond timing and
%   sub-millisecond code phase to estimate the satellite transmit time.
%
%   Inputs:
%   - trk_result   : tracking output with at least I_P and code_phase
%   - decoded_eph  : ephemeris from decode_navigation_message(), including
%                    decoded HOW/TOW metadata
%   - sample_index : 1-based tracking sample index (1 sample per 1 ms)
%
%   Output:
%   - tx_time      : GPS time of signal transmission in seconds-of-week

    validateattributes(sample_index, {'numeric'}, {'scalar', 'integer', '>=', 1}, ...
        mfilename, 'sample_index');

    if ~isstruct(trk_result) || ~isfield(trk_result, 'I_P') || ~isfield(trk_result, 'code_phase')
        error('compute_transmit_time:InvalidTracking', ...
            'trk_result must contain I_P and code_phase.');
    end

    if ~isstruct(decoded_eph) || ~isfield(decoded_eph, 'how') || isempty(decoded_eph.how)
        error('compute_transmit_time:MissingHow', ...
            'decoded_eph must contain decoded HOW metadata from subframes.');
    end

    num_samples = numel(trk_result.I_P);
    if sample_index > num_samples
        error('compute_transmit_time:SampleOutOfRange', ...
            'sample_index exceeds the tracking record length.');
    end

    pdi_ms = get_tracking_pdi_ms(trk_result);
    if abs(pdi_ms - 1) > 1e-12
        error('compute_transmit_time:UnsupportedPdi', ...
            'This implementation expects 1 ms prompt outputs.');
    end

    local_rx_time_s = get_tracking_start_time_s(trk_result) + sample_index * pdi_ms * 1e-3;
    known_delay_s = resolve_known_signal_delay(trk_result, local_rx_time_s);
    if isfield(trk_result, 'use_known_delay_only') && trk_result.use_known_delay_only && ...
            ~isempty(known_delay_s)
        tx_time = wrap_gps_week_seconds(local_rx_time_s - known_delay_s);
        return;
    end

    prompt_ip = get_timing_prompt_ip(trk_result);

    try
        [sync_offset, ~, ~, ~] = bit_synchronization(prompt_ip);
        [bits, ~, block_ranges] = demodulate_bits(prompt_ip, sync_offset);
        [frame_start, ~] = frame_synchronization(bits);
    catch timing_error
        if ~isempty(known_delay_s)
            tx_time = wrap_gps_week_seconds(local_rx_time_s - known_delay_s);
            return;
        end
        rethrow(timing_error);
    end

    bit_index = find(block_ranges(:, 1) <= sample_index & sample_index <= block_ranges(:, 2), 1, 'first');
    if isempty(bit_index)
        error('compute_transmit_time:BitIndexNotFound', ...
            'sample_index does not fall in any demodulated bit interval.');
    end

    bit_offset_from_frame = bit_index - frame_start;
    frame_cycle_index = floor(bit_offset_from_frame / 1500);
    bit_offset_in_frame = mod(bit_offset_from_frame, 1500);
    subframe_index = floor(bit_offset_in_frame / 300) + 1;

    frame_start_sample = block_ranges(frame_start, 1);
    subframe_start_sample = frame_start_sample + frame_cycle_index * 30000 + (subframe_index - 1) * 6000;
    elapsed_ms_since_subframe_start = sample_index - subframe_start_sample;

    if elapsed_ms_since_subframe_start < 0
        error('compute_transmit_time:NegativeElapsedTime', ...
            'The requested sample lies before the recovered subframe start.');
    end

    subframe_start_tx_time = decoded_eph.subframe_start_s(subframe_index) + frame_cycle_index * 30;
    subframe_start_tx_time = wrap_gps_week_seconds(subframe_start_tx_time);

    % sample_index refers to the end of the current 1 ms tracking interval.
    % The coarse code phase from acquisition therefore gives the dominant
    % propagation offset inside that millisecond, while the tracked
    % residual code phase adds a small refinement.
    coarse_code_offset_s = get_initial_code_phase_seconds(trk_result);
    residual_code_phase_s = double(trk_result.code_phase(sample_index)) / 1.023e6;
    sub_ms_offset_s = mod(1e-3 - coarse_code_offset_s + residual_code_phase_s, 1e-3);

    tx_time = subframe_start_tx_time + elapsed_ms_since_subframe_start * 1e-3 + sub_ms_offset_s;
    tx_time = wrap_gps_week_seconds(tx_time);
end

function pdi_ms = get_tracking_pdi_ms(trk_result)
    if isfield(trk_result, 'pdi_ms') && ~isempty(trk_result.pdi_ms)
        pdi_ms = double(trk_result.pdi_ms);
    else
        pdi_ms = 1;
    end
end

function prompt_ip = get_timing_prompt_ip(trk_result)
    if isfield(trk_result, 'timing_prompt_ip') && ~isempty(trk_result.timing_prompt_ip)
        prompt_ip = double(trk_result.timing_prompt_ip(:));
    else
        prompt_ip = double(trk_result.I_P(:));
    end
end

function start_time_s = get_tracking_start_time_s(trk_result)
    if isfield(trk_result, 'start_time_s') && ~isempty(trk_result.start_time_s)
        start_time_s = double(trk_result.start_time_s);
    else
        start_time_s = 0;
    end
end

function known_delay_s = resolve_known_signal_delay(trk_result, local_rx_time_s)
    known_delay_s = [];

    if isfield(trk_result, 'known_signal_delay_times_s') && ...
            isfield(trk_result, 'known_signal_delay_sequence_s') && ...
            ~isempty(trk_result.known_signal_delay_times_s) && ...
            ~isempty(trk_result.known_signal_delay_sequence_s)
        delay_times = double(trk_result.known_signal_delay_times_s(:));
        delay_values = double(trk_result.known_signal_delay_sequence_s(:));

        if numel(delay_times) ~= numel(delay_values)
            error('compute_transmit_time:DelaySequenceSizeMismatch', ...
                'known_signal_delay_times_s and known_signal_delay_sequence_s must have the same length.');
        end

        known_delay_s = interp1(delay_times, delay_values, local_rx_time_s, 'linear', 'extrap');
        return;
    end

    if isfield(trk_result, 'known_signal_delay_s') && ~isempty(trk_result.known_signal_delay_s)
        known_delay_s = double(trk_result.known_signal_delay_s);
    end
end

function coarse_code_offset_s = get_initial_code_phase_seconds(trk_result)
    if isfield(trk_result, 'initial_code_phase_samples') && ...
            isfield(trk_result, 'fs') && ...
            ~isempty(trk_result.initial_code_phase_samples) && ...
            ~isempty(trk_result.fs)
        coarse_code_offset_s = mod(double(trk_result.initial_code_phase_samples) / double(trk_result.fs), 1e-3);
    else
        coarse_code_offset_s = 0;
    end
end

function wrapped_seconds = wrap_gps_week_seconds(seconds_of_week)
    gps_week_s = 604800;
    wrapped_seconds = mod(seconds_of_week, gps_week_s);
end
