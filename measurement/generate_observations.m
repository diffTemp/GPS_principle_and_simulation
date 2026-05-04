function observations = generate_observations(all_trk_results, all_eph, rx_time)
%GENERATE_OBSERVATIONS Generate pseudorange observations for all satellites.
%   observations = GENERATE_OBSERVATIONS(all_trk_results, all_eph, rx_time)
%   computes pseudorange observables at one common receiver time.
%
%   Inputs:
%   - all_trk_results : struct array of tracking results
%   - all_eph         : struct array or cell array of decoded ephemerides
%   - rx_time         : common receiver time tag in GPS seconds
%
%   Output fields for each satellite:
%   - prn
%   - pseudorange
%   - tx_time
%   - dt_sv
%   - sat_pos
%   - sat_vel
%   - cn0
%   - elevation

    validateattributes(rx_time, {'numeric'}, {'scalar', 'real'}, mfilename, 'rx_time');

    trk_results = normalize_to_struct_array(all_trk_results, 'all_trk_results');
    eph_results = normalize_to_struct_array(all_eph, 'all_eph');

    if numel(trk_results) ~= numel(eph_results)
        error('generate_observations:LengthMismatch', ...
            'all_trk_results and all_eph must have the same length.');
    end

    observations = repmat(struct( ...
        'prn', 0, ...
        'pseudorange', NaN, ...
        'tx_time', NaN, ...
        'dt_sv', NaN, ...
        'sat_pos', nan(3, 1), ...
        'sat_vel', nan(3, 1), ...
        'cn0', NaN, ...
        'elevation', NaN), 1, numel(trk_results));

    for sat_index = 1:numel(trk_results)
        trk_result = trk_results(sat_index);
        eph = eph_results(sat_index);

        if ~isfield(trk_result, 'prn')
            error('generate_observations:MissingPrn', ...
                'Tracking result %d does not contain prn.', sat_index);
        end

        pdi_sec = get_tracking_pdi_sec(trk_result);
        rx_start_time_s = get_tracking_start_time_s(trk_result);
        sample_index = round((double(rx_time) - rx_start_time_s) / pdi_sec);

        if sample_index < 1 || sample_index > numel(trk_result.I_P)
            error('generate_observations:RxTimeOutOfRange', ...
                ['rx_time %.6f s maps to sample %d, outside the tracking ' ...
                 'record for PRN %d.'], rx_time, sample_index, trk_result.prn);
        end

        tx_time = compute_transmit_time(trk_result, eph, sample_index);
        dt_sv = satellite_clock_correction(tx_time, eph);
        corrected_tx_time = wrap_gps_week_seconds(tx_time + dt_sv);
        [sat_pos, sat_vel] = satellite_position(corrected_tx_time, eph);

        observations(sat_index).prn = trk_result.prn;
        observations(sat_index).pseudorange = compute_pseudorange(tx_time, rx_time, dt_sv);
        observations(sat_index).tx_time = tx_time;
        observations(sat_index).dt_sv = dt_sv;
        observations(sat_index).sat_pos = sat_pos;
        observations(sat_index).sat_vel = sat_vel;
        observations(sat_index).cn0 = estimate_cn0(trk_result, sample_index, pdi_sec);
        observations(sat_index).elevation = NaN;
    end
end

function struct_array = normalize_to_struct_array(values, input_name)
    if isstruct(values)
        struct_array = values;
        return;
    end

    if iscell(values)
        if isempty(values)
            struct_array = struct([]);
            return;
        end
        struct_array = [values{:}];
        if ~isstruct(struct_array)
            error('generate_observations:InvalidInput', ...
                '%s cell array must contain structs.', input_name);
        end
        return;
    end

    error('generate_observations:InvalidInput', ...
        '%s must be a struct array or cell array of structs.', input_name);
end

function pdi_sec = get_tracking_pdi_sec(trk_result)
    if isfield(trk_result, 'pdi_ms') && ~isempty(trk_result.pdi_ms)
        pdi_sec = double(trk_result.pdi_ms) * 1e-3;
    else
        pdi_sec = 1e-3;
    end
end

function start_time_s = get_tracking_start_time_s(trk_result)
    if isfield(trk_result, 'start_time_s') && ~isempty(trk_result.start_time_s)
        start_time_s = double(trk_result.start_time_s);
    else
        start_time_s = 0;
    end
end

function cn0_dbhz = estimate_cn0(trk_result, sample_index, pdi_sec)
    window_radius = min(100, floor((numel(trk_result.I_P) - 1) / 2));
    window_start = max(1, sample_index - window_radius);
    window_stop = min(numel(trk_result.I_P), sample_index + window_radius);

    i_prompt = double(trk_result.I_P(window_start:window_stop));
    q_prompt = double(trk_result.Q_P(window_start:window_stop));

    coherent_snr = mean(i_prompt .^ 2) / max(mean(q_prompt .^ 2), eps);
    cn0_dbhz = 10 * log10(max(coherent_snr / pdi_sec, eps));
end

function wrapped_seconds = wrap_gps_week_seconds(seconds_of_week)
    gps_week_s = 604800;
    wrapped_seconds = mod(seconds_of_week, gps_week_s);
end
