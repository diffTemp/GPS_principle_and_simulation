function acquisition_result = coarse_acquisition(rx_signal, prn, fs, f_if, doppler_bins)
%COARSE_ACQUISITION GPS L1 C/A信号1 ms粗捕获
%   acquisition_result = COARSE_ACQUISITION(rx_signal, prn, fs, f_if, doppler_bins)
%   对给定PRN执行多普勒-码相位二维搜索，返回相关功率图和峰值参数。
%
%   输入：
%   rx_signal     - 接收信号，建议长度为1 ms
%   prn           - 待捕获PRN
%   fs            - 采样率，单位Hz
%   f_if          - 中频频率，单位Hz
%   doppler_bins  - 多普勒搜索网格，单位Hz
%
%   输出结构体字段：
%   .correlation_map      - 大小为 [num_doppler, num_samples] 的相关功率图
%   .doppler_bins         - 搜索的多普勒频率数组
%   .code_phase_samples   - 最优码相位，单位采样点
%   .doppler_hz           - 最优多普勒，单位Hz
%   .peak_value           - 最大相关峰值
%   .peak_to_mean_ratio   - 峰均比

    rx_signal = double(rx_signal(:)).';
    num_samples = numel(rx_signal);
    time_vector = (0:(num_samples - 1)) / fs;

    local_code = generate_local_code(prn, fs, num_samples);
    local_code_fft = conj(fft(local_code));

    doppler_bins = double(doppler_bins(:)).';
    correlation_map = zeros(numel(doppler_bins), num_samples);

    for bin_index = 1:numel(doppler_bins)
        doppler_hz = doppler_bins(bin_index);

        % 下变频到复基带，移除候选载波频率
        baseband_signal = rx_signal .* exp(-1j * 2 * pi * (f_if + doppler_hz) * time_vector);

        % 采用FFT实现循环相关
        correlation = ifft(fft(baseband_signal) .* local_code_fft);
        correlation_map(bin_index, :) = abs(correlation) .^ 2;
    end

    [peak_value, linear_index] = max(correlation_map(:));
    [best_bin_index, best_code_index] = ind2sub(size(correlation_map), linear_index);

    acquisition_result = struct();
    acquisition_result.correlation_map = correlation_map;
    acquisition_result.doppler_bins = doppler_bins;
    acquisition_result.code_phase_samples = best_code_index - 1;
    acquisition_result.doppler_hz = doppler_bins(best_bin_index);
    acquisition_result.peak_value = peak_value;
    acquisition_result.peak_to_mean_ratio = peak_value / mean(correlation_map(:));
end

function local_code = generate_local_code(prn, fs, num_samples)
    duration_ms = 1e3 * num_samples / fs;
    local_code = generate_ca_code_sampled(prn, fs, duration_ms);
    local_code = local_code(1:num_samples);
    local_code = double(local_code(:)).';
end
