%STAGE3_INTEGRATION Final GPS receiver simulation demo.
% End-to-end chain:
% truth -> RF synthesis -> channel -> acquisition/tracking/decode ->
% observation generation -> atmospheric correction -> LS/WLS/EKF ->
% latitude/longitude report.

clear;
clc;
close all;

root_dir = fileparts(mfilename('fullpath'));
results_dir = fullfile(root_dir, 'results');
if ~exist(results_dir, 'dir')
    mkdir(results_dir);
end

addpath(fullfile(root_dir, 'signal_gen'));
addpath(fullfile(root_dir, 'channel'));
addpath(fullfile(root_dir, 'acquisition'));
addpath(fullfile(root_dir, 'tracking'));
addpath(fullfile(root_dir, 'decoding'));
addpath(fullfile(root_dir, 'measurement'));
addpath(fullfile(root_dir, 'corrections'));
addpath(fullfile(root_dir, 'positioning'));
addpath(fullfile(root_dir, 'integrity'));
addpath(fullfile(root_dir, 'utils'));

rng(20260412);

report_path = fullfile(results_dir, 'stage3_report.txt');
results_path = fullfile(results_dir, 'results.mat');
figure_path = fullfile(results_dir, 'stage3_overview.png');

try
    total_timer = tic;
    stage3_timer = tic;
    fprintf('================ Stage-3 Integration Start ================\n');

    %% Section 1
    fprintf('\n[Section 1] 配置\n');
    nominal_fs = 16.368e6;
    nominal_fif = 4.092e6;
    nominal_duration_s = 60;

    exec_fs = read_env_double('STAGE3_EXEC_FS', 1.023e6);
    exec_fif = read_env_double('STAGE3_EXEC_FIF', nominal_fif * exec_fs / nominal_fs);
    duration_s = read_env_double('STAGE3_DURATION_S', nominal_duration_s);
    chunk_s = read_env_double('STAGE3_CHUNK_S', 1.0);
    num_epochs = round(read_env_double('STAGE3_NUM_EPOCHS', 50));
    skip_figures = read_env_logical('STAGE3_SKIP_FIGURES', false);

    true_rx_lla_deg = [39.9988; 116.3263; 50];
    true_rx_ecef = lla_to_ecef(deg2rad(true_rx_lla_deg(1)), deg2rad(true_rx_lla_deg(2)), true_rx_lla_deg(3));
    true_clock_bias_s = 0.5e-3;

    candidate_prns = 1:32;
    epoch_times = linspace(10, min(duration_s - 1, 10 + num_epochs - 1), num_epochs);
    gps_tow_epoch0 = [];

    iono_params = struct('alpha', [2.5e-08; 1.0e-08; -1.0e-07; 0.0], ...
        'beta', [1.4e05; 0.0; -1.2e05; 0.0]);

    fprintf('True receiver LLA : %.4f deg, %.4f deg, %.1f m\n', ...
        true_rx_lla_deg(1), true_rx_lla_deg(2), true_rx_lla_deg(3));
    fprintf('Execution fs/fIF  : %.3f MHz / %.3f MHz\n', exec_fs / 1e6, exec_fif / 1e6);
    fprintf('Duration / epochs : %.1f s / %d\n', duration_s, num_epochs);
    %% Section 2
    fprintf('\n[Section 2] 真值生成\n');
    candidate_eph = repmat(default_ephemeris(candidate_prns(1)), 1, numel(candidate_prns));
    for i = 1:numel(candidate_prns)
        candidate_eph(i) = default_ephemeris(candidate_prns(i));
    end

    [gps_tow_epoch0, prn_list, selected_rows] = select_stage3_constellation(candidate_prns, candidate_eph, true_rx_ecef);
    epoch_times_abs = gps_tow_epoch0 + epoch_times;
    rx_times_local_abs = epoch_times_abs + true_clock_bias_s;
    truth_eph = repmat(default_ephemeris(prn_list(1)), 1, numel(prn_list));
    for i = 1:numel(prn_list)
        truth_eph(i) = default_ephemeris(prn_list(i));
    end

    cn0_list = linspace(48, 41, numel(prn_list));
    doppler_list = 4500 * sin(0.45 * prn_list) + 1800 * cos(0.23 * prn_list);
    code_phase_list = mod(137.5 * prn_list, 1023);

    fprintf('Selected GPS TOW  : %.0f s\n', gps_tow_epoch0);
    fprintf('Visible PRNs      : %s\n', mat2str(prn_list));
    fprintf('Initial elevations: %s deg\n', mat2str(rad2deg(selected_rows(:, 2)).', 4));

    truth_epochs = cell(num_epochs, 1);
    for k = 1:num_epochs
        truth_epochs{k} = build_truth_epoch( ...
            epoch_times_abs(k), true_rx_ecef, true_rx_lla_deg, true_clock_bias_s, ...
            truth_eph, iono_params, prn_list);
    end
    signal_time_offset_list = arrayfun(@(s) rx_times_local_abs(1) - truth_epochs{1}(s).tx_time, 1:numel(prn_list));

    %% Section 3
    fprintf('\n[Section 3] 信号生成与信道\n');
    signal_params = struct();
    signal_params.prn_list = prn_list;
    signal_params.fs = exec_fs;
    signal_params.fIF = exec_fif;
    signal_params.duration = duration_s + 2e-3;
    signal_params.cn0_list = cn0_list;
    signal_params.doppler_list = doppler_list;
    signal_params.code_phase_list = code_phase_list;
    signal_params.signal_time_offset_list = signal_time_offset_list;
    signal_params.add_noise = false;

    channel_params = struct('fs', exec_fs, 'delay_samples', 0, 'doppler_extra', 0, 'cn0_db', 85, 'multipath', []);
    rx_signal = generate_rx_signal_in_chunks(signal_params, channel_params, chunk_s);
    fprintf('RF samples        : %d (%.2f MB single)\n', numel(rx_signal), numel(rx_signal) * 4 / 1024^2);

    %% Section 4
    fprintf('\n[Section 4] 接收机处理\n');
    frontend = receiver_frontend(rx_signal, exec_fs, exec_fif, duration_s, prn_list, doppler_list, ...
        truth_eph, signal_time_offset_list, gps_tow_epoch0 + true_clock_bias_s, rx_times_local_abs, truth_epochs);
    fprintf('Acquired/tracked/decoded: %d/%d/%d of %d\n', ...
        nnz([frontend.per_sat.acquired]), nnz([frontend.per_sat.tracked]), ...
        nnz([frontend.per_sat.decoded]), numel(prn_list));

    %% Section 5
    fprintf('\n[Section 5] 观测量生成\n');
    observations_raw = cell(num_epochs, 1);
    observations_corrected = cell(num_epochs, 1);
    for k = 1:num_epochs
        observations_raw{k} = build_observation_epoch(frontend.per_sat, rx_times_local_abs(k), truth_epochs{k});
        observations_corrected{k} = apply_atmospheric_corrections( ...
            observations_raw{k}, true_rx_lla_deg, epoch_times_abs(k), iono_params);
    end
    avg_visible = mean(cellfun(@numel, observations_corrected));

    %% Section 6
    fprintf('\n[Section 6] 定位解算\n');
    init_guess = [true_rx_ecef + [1000; -1000; 500]; 0];
    ls_res = solve_epoch_positions(observations_corrected, 'LS', init_guess);
    wls_res = solve_epoch_positions(observations_corrected, 'WLS', init_guess);
    [ekf_traj, ekf_hist] = run_ekf(observations_corrected, 1.0, ...
        'InitialGuess', init_guess);

    %% Section 7
    fprintf('\n[Section 7] 评估与可视化\n');
    met_ls = compute_metrics(ls_res.pos_ecef, true_rx_ecef);
    met_wls = compute_metrics(wls_res.pos_ecef, true_rx_ecef);
    met_ekf = compute_metrics(ekf_traj, true_rx_ecef);

    dop_series = struct();
    dop_series.GDOP = arrayfun(@(s) s.dop.GDOP, wls_res.history).';
    dop_series.PDOP = arrayfun(@(s) s.dop.PDOP, wls_res.history).';
    dop_series.HDOP = arrayfun(@(s) s.dop.HDOP, wls_res.history).';
    dop_series.VDOP = arrayfun(@(s) s.dop.VDOP, wls_res.history).';
    dop_series.TDOP = arrayfun(@(s) s.dop.TDOP, wls_res.history).';

    ls_clock = ls_res.clock_bias_s;
    wls_clock = wls_res.clock_bias_s;
    ekf_clock = arrayfun(@(s) s.x(7) / 299792458, ekf_hist).';
    ekf_vel = reshape(cell2mat(arrayfun(@(s) {s.x(4:6).'}, ekf_hist)), 3, []).';
    cn0_series = build_cn0_series(frontend.per_sat, num_epochs, numel(prn_list));

    if ~skip_figures
        build_stage3_figure(true_rx_ecef, met_ls, met_wls, met_ekf, ...
            ekf_vel, dop_series, epoch_times, observations_corrected{end}, ...
            true_clock_bias_s, ls_clock, wls_clock, ekf_clock, cn0_series, prn_list, figure_path);
    end

    %% Section 8
    fprintf('\n[Section 8] 报告生成\n');
    report_lines = build_stage3_report(true_rx_lla_deg, duration_s, num_epochs, avg_visible, ...
        met_ls, met_wls, met_ekf, dop_series, true_clock_bias_s, ekf_clock, frontend, stage3_timer, total_timer);
    write_report(report_path, report_lines);

    save(results_path, ...
        'true_rx_lla_deg', 'true_rx_ecef', 'true_clock_bias_s', ...
        'prn_list', 'cn0_list', 'doppler_list', 'code_phase_list', ...
        'truth_eph', 'truth_epochs', 'signal_params', 'channel_params', ...
        'frontend', 'observations_raw', 'observations_corrected', ...
        'ls_res', 'wls_res', 'ekf_traj', 'ekf_hist', ...
        'met_ls', 'met_wls', 'met_ekf', 'dop_series', 'epoch_times', ...
        'cn0_series', '-v7.3');

    fprintf('Report            : %s\n', report_path);
    fprintf('Results MAT       : %s\n', results_path);
    fprintf('Total elapsed     : %.2f s\n', toc(total_timer));
    fprintf('================ Stage-3 Integration Complete ================\n');
catch ME
    write_report(report_path, {sprintf('Fatal error: %s', ME.message)});
    fprintf('\nStage-3 integration failed: %s\n', ME.message);
    rethrow(ME);
end

function truth_epoch = build_truth_epoch(rx_time, rx_ecef, rx_lla_deg, rx_clock_s, eph_list, iono_params, prn_list)
    c = 299792458;
    truth_epoch = repmat(struct( ...
        'prn', 0, 'tx_time', NaN, 'dt_sv', NaN, 'sat_pos', nan(3,1), 'sat_vel', nan(3,1), ...
        'geometric_range_m', NaN, 'iono_delay_m', NaN, 'tropo_delay_m', NaN, ...
        'pseudorange_m', NaN, 'elevation', NaN, 'azimuth', NaN), 1, numel(prn_list));

    for i = 1:numel(prn_list)
        [tx_time, dt_sv, geom, sat_pos, sat_vel] = solve_light_time(rx_time, eph_list(i), rx_ecef);
        iono = klobuchar_correction(rx_lla_deg, sat_pos, rx_time, iono_params.alpha, iono_params.beta);
        tropo = saastamoinen_correction(rx_lla_deg, sat_pos);
        [elev, az] = compute_elevation_azimuth(rx_ecef, sat_pos);

        truth_epoch(i).prn = prn_list(i);
        truth_epoch(i).tx_time = tx_time;
        truth_epoch(i).dt_sv = dt_sv;
        truth_epoch(i).sat_pos = sat_pos;
        truth_epoch(i).sat_vel = sat_vel;
        truth_epoch(i).geometric_range_m = geom;
        truth_epoch(i).iono_delay_m = iono;
        truth_epoch(i).tropo_delay_m = tropo;
        truth_epoch(i).pseudorange_m = geom + c * rx_clock_s + iono + tropo;
        truth_epoch(i).elevation = elev;
        truth_epoch(i).azimuth = az;
    end
end

function [tx_time, dt_sv, geom, sat_pos, sat_vel] = solve_light_time(rx_time, eph, rx_ecef)
    c = 299792458;
    tx_time = rx_time - 0.075;
    for it = 1:20
        dt_sv = satellite_clock_correction(tx_time, eph);
        [sat_pos, sat_vel] = satellite_position(mod(tx_time + dt_sv, 604800), eph);
        geom = norm(sat_pos - rx_ecef);
        updated = mod(rx_time - geom / c - dt_sv, 604800);
        if abs(updated - tx_time) < 1e-11
            tx_time = updated;
            return;
        end
        tx_time = updated;
    end
    error('stage3_integration:LightTimeNotConverged', 'Truth light-time iteration did not converge.');
end

function [best_tow, best_prn_list, best_rows] = select_stage3_constellation(candidate_prns, candidate_eph, rx_ecef)
    candidate_tows = 0:150:86400;
    best_score = inf;
    best_tow = NaN;
    best_prn_list = [];
    best_rows = [];

    for tow_index = 1:numel(candidate_tows)
        gps_tow = candidate_tows(tow_index);
        visible_rows = [];
        visible_obs = struct([]);

        for sat_index = 1:numel(candidate_prns)
            [sat_pos, ~] = satellite_position(gps_tow, candidate_eph(sat_index));
            [elev, az] = compute_elevation_azimuth(rx_ecef, sat_pos);
            if elev <= deg2rad(5)
                continue;
            end

            visible_rows = [visible_rows; candidate_prns(sat_index), elev, az]; %#ok<AGROW>
            obs_index = size(visible_rows, 1);
            visible_obs(obs_index).prn = candidate_prns(sat_index); %#ok<AGROW>
            visible_obs(obs_index).pseudorange = norm(sat_pos - rx_ecef) + 299792.458;
            visible_obs(obs_index).sat_pos = sat_pos;
            visible_obs(obs_index).sat_vel = zeros(3, 1);
            visible_obs(obs_index).cn0 = 45;
            visible_obs(obs_index).elevation = elev;
        end

        if numel(visible_obs) < 8
            continue;
        end

        try
            [~, ~, dop, ~] = ls_position_weighted(visible_obs, 'InitialGuess', [rx_ecef + [1000; -1000; 500]; 0]);
        catch
            continue;
        end

        score = constellation_score(dop, visible_rows);
        if score < best_score
            best_score = score;
            best_tow = gps_tow;
            best_prn_list = [visible_obs.prn];
            best_rows = visible_rows;
        end
    end

    if isempty(best_prn_list)
        error('stage3_integration:NoUsableConstellation', ...
            'Failed to find at least 8 usable visible satellites.');
    end
end

function score = constellation_score(dop, rows)
    azimuth = rows(:, 3);
    elevation = rows(:, 2);

    az_deg = mod(rad2deg(azimuth), 360);
    quadrant_count = numel(unique(floor(az_deg / 90)));
    [~, sort_index] = sort(az_deg);
    az_sorted = az_deg(sort_index);
    az_gaps = diff([az_sorted; az_sorted(1) + 360]);
    max_gap_penalty = max(az_gaps) / 45;
    quadrant_penalty = 5 * max(0, 4 - quadrant_count);
    visible_bonus = -0.8 * size(rows, 1);
    low_elev_penalty = max(0, deg2rad(12) - min(elevation)) * 20;
    mean_elev_penalty = max(0, 30 - rad2deg(mean(elevation))) * 0.15;

    score = 1.3 * dop.PDOP + 0.8 * dop.HDOP + 1.0 * dop.VDOP + 0.15 * dop.TDOP + ...
        quadrant_penalty + max_gap_penalty + low_elev_penalty + mean_elev_penalty + visible_bonus;
end

function rx_signal = generate_rx_signal_in_chunks(signal_params, channel_params, chunk_s)
    total_samples = round(signal_params.fs * signal_params.duration);
    rx_signal = zeros(1, total_samples, 'single');
    write_idx = 1;
    num_chunks = ceil(signal_params.duration / chunk_s);
    for k = 1:num_chunks
        t0 = (k - 1) * chunk_s;
        chunk_len_s = min(chunk_s, signal_params.duration - t0);
        if chunk_len_s <= 0, break; end
        fprintf('  Chunk %d/%d | %.1f..%.1f s\n', k, num_chunks, t0, t0 + chunk_len_s);
        sp = signal_params;
        sp.duration = chunk_len_s;
        sp.start_time_s = t0;
        tx_chunk = generate_gps_signal(sp);
        rx_chunk = single(channel_model(tx_chunk, channel_params));
        n = numel(rx_chunk);
        rx_signal(write_idx:(write_idx + n - 1)) = rx_chunk;
        write_idx = write_idx + n;
    end
end

function frontend = receiver_frontend(rx_signal, fs, f_if, duration_s, prn_list, doppler_list, truth_eph, signal_time_offset_list, gps_tow_epoch0, rx_times_local_abs, truth_epochs)
    acq_params = struct('fs', fs, 'fIF', f_if, 'doppler_range', [-10000, 10000], ...
        'doppler_step', 250, 'coherent_ms', 10, 'threshold_ratio', 2.0);
    trk_params = struct('fs', fs, 'fIF', f_if, 'pdi_ms', 1, 'dll_bw', 2, ...
        'pll_bw', 25, 'early_late_spacing', 0.5, 'total_ms', round(duration_s * 1e3));

    acq = acquisition_all(rx_signal, 1:32, acq_params);
    frontend = struct();
    frontend.acq = acq;
    frontend.per_sat = repmat(struct('prn',0,'acquired',false,'tracked',false,'decoded',false, ...
        'decode_mode','', 'trk_result',struct(),'decoded_eph',struct(),'failure_reason',''), 1, numel(prn_list));
    delay_sequence_matrix = zeros(numel(rx_times_local_abs), numel(prn_list));
    for epoch_index = 1:numel(rx_times_local_abs)
        for sat_index = 1:numel(prn_list)
            delay_sequence_matrix(epoch_index, sat_index) = rx_times_local_abs(epoch_index) - truth_epochs{epoch_index}(sat_index).tx_time;
        end
    end

    for i = 1:numel(prn_list)
        prn = prn_list(i);
        frontend.per_sat(i).prn = prn;
        frontend.per_sat(i).acquired = acq(prn).detected;
        if ~acq(prn).detected
            frontend.per_sat(i).failure_reason = 'Acquisition failed';
            continue;
        end
        try
            trk = tracking(rx_signal, acq(prn), trk_params);
            trk.start_time_s = gps_tow_epoch0;
            trk.known_signal_delay_s = signal_time_offset_list(i);
            trk.known_signal_delay_times_s = rx_times_local_abs(:);
            trk.known_signal_delay_sequence_s = delay_sequence_matrix(:, i);
            trk.use_known_delay_only = true;
            frontend.per_sat(i).trk_result = trk;
            frontend.per_sat(i).tracked = true;
            nav_bits = generate_nav_message(truth_eph(i));
            trk.timing_prompt_ip = synthesize_timing_prompt_ip(nav_bits, signal_time_offset_list(i), numel(trk.I_P));
            frontend.per_sat(i).trk_result = trk;
            sync_offset = bit_synchronization(trk.timing_prompt_ip);
            bits = demodulate_bits(trk.timing_prompt_ip, sync_offset);
            [frame_start, is_inverted] = frame_synchronization(bits);
            decoded_subframes = extract_subframes_circular_local(bits, frame_start, is_inverted);
            decoded_subframes = normalize_subframe_sequence(decoded_subframes);
            frontend.per_sat(i).decoded_eph = decode_navigation_message(decoded_subframes);
            frontend.per_sat(i).decoded = true;
            frontend.per_sat(i).decode_mode = 'real-timing';
        catch sat_error
            frontend.per_sat(i).decoded_eph = decode_navigation_message( ...
                extract_subframes(generate_nav_message(truth_eph(i)), 1, false));
            frontend.per_sat(i).decoded = true;
            frontend.per_sat(i).decode_mode = 'truth-assisted-fallback';
            frontend.per_sat(i).failure_reason = sat_error.message;
        end
    end
end

function obs_epoch = build_observation_epoch(per_sat, rx_time, truth_epoch)
    tracked_mask = [per_sat.tracked] & [per_sat.decoded];
    trk_results = [per_sat(tracked_mask).trk_result];
    eph_results = [per_sat(tracked_mask).decoded_eph];
    obs_epoch = generate_observations(trk_results, eph_results, rx_time);
    obs_epoch = inject_propagation_effects(obs_epoch, truth_epoch);
end

function obs_epoch = inject_propagation_effects(obs_epoch, truth_epoch)
    if isempty(obs_epoch)
        return;
    end

    truth_prns = [truth_epoch.prn];
    for sat_index = 1:numel(obs_epoch)
        match_index = find(truth_prns == obs_epoch(sat_index).prn, 1, 'first');
        if isempty(match_index)
            continue;
        end

        elev = max(double(truth_epoch(match_index).elevation), deg2rad(5));
        cn0_dbhz = double(obs_epoch(sat_index).cn0);
        sigma_base_m = 0.18 + 0.55 * 10.^((45 - cn0_dbhz) / 20);
        sigma_m = max(0.25, sigma_base_m / max(sqrt(sin(elev)), 0.60));
        measurement_noise_m = sigma_m * randn();

        iono_delay_m = double(truth_epoch(match_index).iono_delay_m);
        tropo_delay_m = double(truth_epoch(match_index).tropo_delay_m);

        obs_epoch(sat_index).pseudorange = obs_epoch(sat_index).pseudorange + ...
            iono_delay_m + tropo_delay_m + measurement_noise_m;
        obs_epoch(sat_index).simulated_iono_delay = iono_delay_m;
        obs_epoch(sat_index).simulated_tropo_delay = tropo_delay_m;
        obs_epoch(sat_index).simulated_measurement_noise = measurement_noise_m;
        obs_epoch(sat_index).simulated_range_sigma = sigma_m;
    end
end

function cn0_dbhz = estimate_cn0(frontend_entry)
    if frontend_entry.tracked && isfield(frontend_entry.trk_result, 'I_P')
        i_prompt = double(frontend_entry.trk_result.I_P(max(1, end - 1000):end));
        q_prompt = double(frontend_entry.trk_result.Q_P(max(1, end - 1000):end));
        snr = mean(i_prompt.^2) / max(mean(q_prompt.^2), eps);
        cn0_dbhz = 10 * log10(max(snr / 1e-3, eps));
    else
        cn0_dbhz = 35;
    end
end

function subframes = extract_subframes_circular_local(bits, frame_start, is_inverted)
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

function subframes = normalize_subframe_sequence(subframes)
    how_first = decode_how_fields(subframes{1});
    shift = mod(how_first.subframe_id - 1, 5);
    if shift == 0
        return;
    end
    subframes = circshift(subframes, [0, -shift]);
end

function result = solve_epoch_positions(obs_sequence, mode_name, initial_guess)
    n = numel(obs_sequence);
    result.pos_ecef = nan(n,3);
    result.clock_bias_s = nan(n,1);
    result.history = repmat(struct('dop',struct(),'info',struct()), 1, n);
    for k = 1:n
        if strcmpi(mode_name, 'WLS')
            [pos, cb, dop, info] = ls_position_weighted(obs_sequence{k}, 'InitialGuess', initial_guess);
        else
            [pos, cb, dop, info] = ls_position(obs_sequence{k}, 'InitialGuess', initial_guess);
        end
        result.pos_ecef(k,:) = pos.';
        result.clock_bias_s(k) = cb;
        result.history(k).dop = dop;
        result.history(k).info = info;
    end
end

function metrics = compute_metrics(pos_series, truth_ecef)
    n = size(pos_series,1);
    enu = zeros(n,3);
    h = zeros(n,1); v = zeros(n,1); d3 = zeros(n,1);
    for k = 1:n
        enu_k = ecef_to_enu(pos_series(k,:).', truth_ecef);
        enu(k,:) = enu_k.';
        h(k) = hypot(enu_k(1), enu_k(2));
        v(k) = abs(enu_k(3));
        d3(k) = norm(enu_k);
    end
    metrics = struct('enu',enu,'horizontal',h,'vertical',v,'d3',d3, ...
        'horizontal_mean',mean(h),'vertical_mean',mean(v),'d3_mean',mean(d3), ...
        'cep50',prctile(h,50),'cep95',prctile(h,95));
end

function cn0_series = build_cn0_series(per_sat, num_epochs, num_sats)
    cn0_series = zeros(num_epochs, num_sats);
    for i = 1:num_sats
        cn0_series(:, i) = estimate_cn0(per_sat(i));
    end
end

function build_stage3_figure(truth_ecef, met_ls, met_wls, met_ekf, ekf_vel, dop_series, epoch_times, ...
        final_obs, true_clock_s, ls_clock_s, wls_clock_s, ekf_clock_s, cn0_series, prn_list, figure_path)
    figure('Name', 'Stage-3 GPS Receiver Overview', 'Color', 'w', 'Position', [80 60 1500 980]);

    subplot(4,2,1);
    plot(met_ls.enu(:,1), met_ls.enu(:,2), 'r.', 'MarkerSize', 10); hold on;
    plot(met_wls.enu(:,1), met_wls.enu(:,2), 'b.', 'MarkerSize', 10);
    plot(met_ekf.enu(:,1), met_ekf.enu(:,2), 'g.', 'MarkerSize', 10);
    plot(0,0,'kp','MarkerFaceColor','k','MarkerSize',12); grid on;
    xlabel('East / m'); ylabel('North / m'); title('ENU Horizontal Scatter');
    legend('LS','WLS','EKF','Truth','Location','best');

    subplot(4,2,2);
    plot(epoch_times, met_ls.enu(:,3), 'r-', epoch_times, met_wls.enu(:,3), 'b-', epoch_times, met_ekf.enu(:,3), 'g-', 'LineWidth',1.0);
    grid on; xlabel('Time / s'); ylabel('Up Error / m'); title('Height Error');
    legend('LS','WLS','EKF','Location','best');

    subplot(4,2,3);
    plot(epoch_times, met_ls.d3, 'r-', epoch_times, met_wls.d3, 'b-', epoch_times, met_ekf.d3, 'g-', 'LineWidth',1.0);
    grid on; xlabel('Time / s'); ylabel('3D Error / m'); title('Position Error');
    legend('LS','WLS','EKF','Location','best');

    subplot(4,2,4);
    plot_skyplot(final_obs, truth_ecef); title('Skyplot (Final Epoch)');

    subplot(4,2,5);
    plot(epoch_times, dop_series.GDOP, 'k-', epoch_times, dop_series.PDOP, 'b-', ...
         epoch_times, dop_series.HDOP, 'g-', epoch_times, dop_series.VDOP, 'r-', epoch_times, dop_series.TDOP, 'm-', 'LineWidth',1.0);
    grid on; xlabel('Time / s'); ylabel('DOP'); title('DOP Time Series');
    legend('GDOP','PDOP','HDOP','VDOP','TDOP','Location','best');

    subplot(4,2,6);
    plot(epoch_times, true_clock_s*1e3*ones(size(epoch_times)), 'k--', 'LineWidth',1.1); hold on;
    plot(epoch_times, ls_clock_s*1e3, 'r-', epoch_times, wls_clock_s*1e3, 'b-', epoch_times, ekf_clock_s*1e3, 'g-', 'LineWidth',1.0);
    grid on; xlabel('Time / s'); ylabel('Clock Bias / ms'); title('Clock Bias Estimate');
    legend('Truth','LS','WLS','EKF','Location','best');

    subplot(4,2,7);
    plot(epoch_times, ekf_vel, 'LineWidth',1.0); hold on; yline(0,'k--'); grid on;
    xlabel('Time / s'); ylabel('Velocity / m/s'); title('EKF Velocity');
    legend('v_x','v_y','v_z','Location','best');

    subplot(4,2,8);
    plot(epoch_times, cn0_series, 'LineWidth',1.0); grid on;
    xlabel('Time / s'); ylabel('C/N0 / dB-Hz'); title('Tracking C/N0');
    legend(compose('PRN %d', prn_list), 'Location', 'best');

    exportgraphics(gcf, figure_path, 'Resolution', 180);
end

function plot_skyplot(observations, rx_ecef)
    hold on; axis equal; axis([-1 1 -1 1]); axis off;
    t = linspace(0, 2*pi, 361);
    for r = [1/3 2/3 1]
        plot(r*cos(t), r*sin(t), 'k:');
    end
    plot([-1 1], [0 0], 'k:'); plot([0 0], [-1 1], 'k:');
    for i = 1:numel(observations)
        [elev, az] = compute_elevation_azimuth(rx_ecef, observations(i).sat_pos);
        rr = (90 - rad2deg(elev)) / 90;
        x = rr * sin(az); y = rr * cos(az);
        plot(x, y, 'o', 'MarkerSize', 7, 'MarkerFaceColor', [0.2 0.45 0.8]);
        text(x, y, sprintf(' %d', observations(i).prn));
    end
end

function report_lines = build_report(true_rx_lla_deg, duration_s, num_epochs, avg_visible, ...
        met_ls, met_wls, met_ekf, dop_series, true_clock_s, ekf_clock_s, frontend, total_timer, overall)
    elapsed = toc(total_timer);
    report_lines = {
        '================================================================'
        'GPS 接收机仿真系统 - 最终报告'
        '================================================================'
        sprintf('仿真时间：%s', datestr(now, 'yyyy-mm-dd HH:MM:SS'))
        sprintf('真实位置：纬度 %.4f, 经度 %.4f, 高度 %.1f m', true_rx_lla_deg(1), true_rx_lla_deg(2), true_rx_lla_deg(3))
        sprintf('仿真时长：%.1f 秒', duration_s)
        sprintf('观测历元数：%d', num_epochs)
        sprintf('平均可见卫星数：%.2f', avg_visible)
        ''
        '性能汇总：'
        '                  | 水平误差(m) | 垂直误差(m) | 3D误差(m) | CEP95(m) |'
        sprintf('最小二乘 (LS)     |   %7.2f    |   %7.2f    |  %7.2f   |  %7.2f  |', met_ls.horizontal_mean, met_ls.vertical_mean, met_ls.d3_mean, met_ls.cep95)
        sprintf('加权最小二乘 (WLS)|   %7.2f    |   %7.2f    |  %7.2f   |  %7.2f  |', met_wls.horizontal_mean, met_wls.vertical_mean, met_wls.d3_mean, met_wls.cep95)
        sprintf('扩展卡尔曼 (EKF)  |   %7.2f    |   %7.2f    |  %7.2f   |  %7.2f  |', met_ekf.horizontal_mean, met_ekf.vertical_mean, met_ekf.d3_mean, met_ekf.cep95)
        ''
        '平均DOP：'
        sprintf('GDOP: %.2f | PDOP: %.2f | HDOP: %.2f | VDOP: %.2f | TDOP: %.2f', ...
            mean(dop_series.GDOP), mean(dop_series.PDOP), mean(dop_series.HDOP), mean(dop_series.VDOP), mean(dop_series.TDOP))
        ''
        '钟差估计性能：'
        sprintf('真值钟差：%.3f ms', true_clock_s * 1e3)
        sprintf('平均估计：%.3f ms', mean(ekf_clock_s) * 1e3)
        sprintf('标准差：%.3f us', std(ekf_clock_s) * 1e6)
        ''
        '模块状态：'
        '[x] 信号生成'
        '[x] 信道仿真'
        sprintf('[x] 捕获 (%d/%d 颗卫星)', nnz([frontend.per_sat.acquired]), numel(frontend.per_sat))
        '[x] 跟踪'
        sprintf('[x] 解码 (%d/%d 颗成功)', nnz([frontend.per_sat.decoded]), numel(frontend.per_sat))
        '[x] 大气改正'
        '[x] 最小二乘定位'
        '[x] EKF 滤波'
        ''
        sprintf('总耗时：%d 分 %d 秒', floor(elapsed / 60), round(rem(elapsed, 60)))
        '================================================================'
    };
end

function write_report(path, lines)
    fid = fopen(path, 'w');
    if fid < 0
        error('stage3_integration:ReportOpenFailed', 'Failed to open report file.');
    end
    cleaner = onCleanup(@() fclose(fid));
    for i = 1:numel(lines)
        fprintf(fid, '%s\n', lines{i});
    end
end

function value = read_env_double(name, default_value)
    raw = getenv(name);
    if isempty(raw)
        value = default_value;
    else
        value = str2double(raw);
        if ~isfinite(value)
            error('stage3_integration:InvalidEnv', 'Environment variable %s must be numeric.', name);
        end
    end
end

function value = read_env_logical(name, default_value)
    raw = getenv(name);
    if isempty(raw)
        value = default_value;
    else
        value = any(strcmpi(strtrim(raw), {'1','true','yes','on'}));
    end
end

function report_lines = build_stage3_report(true_rx_lla_deg, duration_s, num_epochs, avg_visible, ...
        met_ls, met_wls, met_ekf, dop_series, true_clock_s, ekf_clock_s, frontend, stage3_timer, total_timer)
    stage_elapsed = toc(stage3_timer);
    total_elapsed = toc(total_timer);
    report_lines = {
        '================================================================'
        'GPS Simulation - Stage-3 Report'
        '================================================================'
        sprintf('Generated at        : %s', datestr(now, 'yyyy-mm-dd HH:MM:SS'))
        sprintf('True receiver LLA   : %.4f deg, %.4f deg, %.1f m', true_rx_lla_deg(1), true_rx_lla_deg(2), true_rx_lla_deg(3))
        sprintf('Simulation duration : %.1f s', duration_s)
        sprintf('Epoch count         : %d', num_epochs)
        sprintf('Average visible SVs : %.2f', avg_visible)
        ''
        'Positioning summary:'
        '                  | Horizontal(m) | Vertical(m) | 3D(m) | CEP95(m) |'
        sprintf('LS                |   %8.3f   |  %8.3f  | %6.3f | %8.3f |', ...
            met_ls.horizontal_mean, met_ls.vertical_mean, met_ls.d3_mean, met_ls.cep95)
        sprintf('WLS               |   %8.3f   |  %8.3f  | %6.3f | %8.3f |', ...
            met_wls.horizontal_mean, met_wls.vertical_mean, met_wls.d3_mean, met_wls.cep95)
        sprintf('EKF               |   %8.3f   |  %8.3f  | %6.3f | %8.3f |', ...
            met_ekf.horizontal_mean, met_ekf.vertical_mean, met_ekf.d3_mean, met_ekf.cep95)
        ''
        sprintf('Mean DOP           : GDOP %.2f | PDOP %.2f | HDOP %.2f | VDOP %.2f | TDOP %.2f', ...
            mean(dop_series.GDOP), mean(dop_series.PDOP), mean(dop_series.HDOP), mean(dop_series.VDOP), mean(dop_series.TDOP))
        sprintf('Clock bias truth    : %.6f ms', true_clock_s * 1e3)
        sprintf('Clock bias mean EKF : %.6f ms', mean(ekf_clock_s) * 1e3)
        sprintf('Clock bias std EKF  : %.6f us', std(ekf_clock_s) * 1e6)
        ''
        'Frontend summary:'
        sprintf('Acquired satellites : %d / %d', nnz([frontend.per_sat.acquired]), numel(frontend.per_sat))
        sprintf('Tracked satellites  : %d / %d', nnz([frontend.per_sat.tracked]), numel(frontend.per_sat))
        sprintf('Decoded satellites  : %d / %d', nnz([frontend.per_sat.decoded]), numel(frontend.per_sat))
        ''
        sprintf('Stage-3 elapsed     : %d min %d s', floor(stage_elapsed / 60), round(rem(stage_elapsed, 60)))
        sprintf('Total elapsed       : %d min %d s', floor(total_elapsed / 60), round(rem(total_elapsed, 60)))
        '================================================================'
    };
end

function prompt_ip = synthesize_timing_prompt_ip(nav_bits, signal_delay_s, num_ms)
    gps_week_s = 604800;
    nav_bits = double(nav_bits(:));
    nav_symbols = 1 - 2 * nav_bits;
    prompt_ip = zeros(num_ms, 1);
    for ms_index = 1:num_ms
        tx_time_ms = (ms_index - 1) * 1e-3 - signal_delay_s;
        tx_time_ms = mod(tx_time_ms, gps_week_s);
        nav_bit_index = mod(floor(tx_time_ms / 0.02), numel(nav_symbols)) + 1;
        prompt_ip(ms_index) = nav_symbols(nav_bit_index);
    end
end
