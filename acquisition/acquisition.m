function acq_result = acquisition(rx_signal, prn, params)
%ACQUISITION 基于PCPS的GPS L1 C/A信号捕获
%   acq_result = ACQUISITION(rx_signal, prn, params)
%   对指定PRN执行并行码相位搜索（PCPS），估计码相位与多普勒。
%
%   输入：
%   rx_signal - 接收中频实信号
%   prn       - 待搜索PRN号
%   params.fs              - 采样率，单位Hz
%   params.fIF             - 中频频率，单位Hz
%   params.doppler_range   - 搜索范围[min, max]，单位Hz，默认[-10000, 10000]
%   params.doppler_step    - 多普勒步长，单位Hz，默认500
%   params.coherent_ms     - 相干积分时长，单位ms，默认1
%   params.threshold_ratio - 峰值比门限，默认1.5
%
%   输出：
%   acq_result.detected    - 是否检出
%   acq_result.prn         - PRN号
%   acq_result.code_phase  - 码相位，单位采样点
%   acq_result.doppler     - 捕获多普勒，单位Hz
%   acq_result.peak_ratio  - 峰值/次峰值
%   acq_result.corr_matrix - 二维相关功率矩阵

    params = apply_default_params(params);
    validate_inputs(rx_signal, prn, params);

    fs = double(params.fs);
    f_if = double(params.fIF);
    coherent_ms = double(params.coherent_ms);
    samples_per_code = round(fs * 1e-3);
    num_ms_blocks = round(coherent_ms);
    num_samples = samples_per_code * num_ms_blocks;

    rx_segment = double(rx_signal(1:num_samples));
    rx_segment = make_analytic_signal(rx_segment);
    block_time = (0:(samples_per_code - 1)) / fs;
    doppler_bins = params.doppler_range(1):params.doppler_step:params.doppler_range(2);

    % 本地C/A码按1 ms展开，多毫秒时做非相干积累
    local_ca = generate_local_ca(prn, fs, samples_per_code);
    ca_freq_conj = conj(fft(local_ca));

    corr_matrix = zeros(numel(doppler_bins), samples_per_code);

    for doppler_index = 1:numel(doppler_bins)
        doppler_hz = doppler_bins(doppler_index);
        accumulated_power = zeros(1, samples_per_code);

        for block_index = 1:num_ms_blocks
            sample_start = (block_index - 1) * samples_per_code + 1;
            sample_end = block_index * samples_per_code;
            rx_block = rx_segment(sample_start:sample_end);

            % 本地载波下变频到复基带
            carrier = exp(-1j * 2 * pi * (f_if + doppler_hz) * block_time);
            baseband = rx_block .* carrier;

            % PCPS：频域乘法等价于时域循环相关
            bb_freq = fft(baseband);
            corr_freq = bb_freq .* ca_freq_conj;
            corr_time = ifft(corr_freq);
            accumulated_power = accumulated_power + abs(corr_time) .^ 2;
        end

        corr_matrix(doppler_index, :) = accumulated_power;
    end

    [peak_value, linear_index] = max(corr_matrix(:));
    [best_doppler_index, best_code_index] = ind2sub(size(corr_matrix), linear_index);
    best_row = corr_matrix(best_doppler_index, :);

    exclusion_samples = max(1, round(fs / 1.023e6));
    second_peak = find_secondary_peak(best_row, best_code_index, exclusion_samples);
    peak_ratio = peak_value / max(second_peak, eps);

    code_phase_samples = best_code_index - 1;

    acq_result = struct();
    acq_result.detected = peak_ratio > params.threshold_ratio;
    acq_result.prn = prn;
    acq_result.code_phase = code_phase_samples;
    acq_result.doppler = doppler_bins(best_doppler_index);
    acq_result.peak_ratio = peak_ratio;
    acq_result.corr_matrix = corr_matrix;
end

function analytic_signal = make_analytic_signal(real_signal)
    num_samples = numel(real_signal);
    signal_spectrum = fft(real_signal);
    analytic_filter = zeros(1, num_samples);

    if mod(num_samples, 2) == 0
        analytic_filter(1) = 1;
        analytic_filter(num_samples / 2 + 1) = 1;
        analytic_filter(2:(num_samples / 2)) = 2;
    else
        analytic_filter(1) = 1;
        analytic_filter(2:((num_samples + 1) / 2)) = 2;
    end

    analytic_signal = ifft(signal_spectrum .* analytic_filter);
end

function params = apply_default_params(params)
    if ~isfield(params, 'doppler_range') || isempty(params.doppler_range)
        params.doppler_range = [-10000, 10000];
    end

    if ~isfield(params, 'doppler_step') || isempty(params.doppler_step)
        params.doppler_step = 500;
    end

    if ~isfield(params, 'coherent_ms') || isempty(params.coherent_ms)
        params.coherent_ms = 1;
    end

    if ~isfield(params, 'threshold_ratio') || isempty(params.threshold_ratio)
        params.threshold_ratio = 1.5;
    end
end

function validate_inputs(rx_signal, prn, params)
    required_fields = {'fs', 'fIF'};

    for field_index = 1:numel(required_fields)
        field_name = required_fields{field_index};
        if ~isfield(params, field_name)
            error('acquisition:MissingField', '参数中缺少字段 "%s"。', field_name);
        end
    end

    if ~isvector(rx_signal) || isempty(rx_signal)
        error('acquisition:InvalidSignal', 'rx_signal 必须是非空向量。');
    end

    if ~isscalar(prn) || prn ~= floor(prn) || prn < 1 || prn > 32
        error('acquisition:InvalidPrn', 'PRN必须是1到32之间的整数。');
    end

    if ~isscalar(params.fs) || params.fs <= 0
        error('acquisition:InvalidFs', '采样率fs必须为正数。');
    end

    if ~isscalar(params.fIF)
        error('acquisition:InvalidFif', '中频fIF必须为标量。');
    end

    if abs(params.coherent_ms - round(params.coherent_ms)) > 1e-12 || params.coherent_ms <= 0
        error('acquisition:InvalidCoherentMs', 'coherent_ms必须为正整数毫秒数。');
    end

    required_samples = round(params.fs * params.coherent_ms * 1e-3);
    if numel(rx_signal) < required_samples
        error('acquisition:SignalTooShort', '输入信号长度不足以支持所需相干积分时长。');
    end
end

function local_ca = generate_local_ca(prn, fs, num_samples)
    ca_code = generate_ca_code(prn);
    sample_times = (0:(num_samples - 1)) / fs;
    chip_indices = mod(floor(sample_times * 1.023e6), 1023) + 1;
    local_ca = double(ca_code(chip_indices));
end

function second_peak = find_secondary_peak(corr_row, peak_index, exclusion_samples)
    num_points = numel(corr_row);
    mask = true(1, num_points);

    exclusion_indices = mod((peak_index - 1 - exclusion_samples):(peak_index - 1 + exclusion_samples), num_points) + 1;
    mask(exclusion_indices) = false;

    second_peak = max(corr_row(mask));
end
