%TEST_CHANNEL GPS简化信道模型验证脚本
% 验证内容：
% 1. 生成单颗卫星的1 ms无噪声中频信号
% 2. 施加延迟、多普勒、噪声
% 3. 对接收信号下变频并与本地码做循环相关，验证码相位偏移
% 4. 加入一条多径后重复相关，观察相关峰变化

clear;
clc;
close all;
rng(20260412);

current_dir = fileparts(mfilename('fullpath'));
addpath(current_dir);
addpath(fullfile(current_dir, '..', 'signal_gen'));

% 1. 生成1 ms单颗卫星无噪声信号
signal_params = struct();
signal_params.prn_list = 1;
signal_params.fs = 16.368e6;
signal_params.fIF = 4.092e6;
signal_params.duration = 1e-3;
signal_params.cn0_list = 45;
signal_params.doppler_list = 0;
signal_params.code_phase_list = 0;
signal_params.add_noise = false;

tx_signal = generate_gps_signal(signal_params);

% 2. 无多径信道
channel_params = struct();
channel_params.fs = signal_params.fs;
channel_params.delay_samples = 500.3;
channel_params.doppler_extra = 500;
channel_params.cn0_db = 80;
channel_params.multipath = [];

rx_signal = channel_model(tx_signal, channel_params);

num_samples = numel(rx_signal);
time_vector = (0:(num_samples - 1)) / signal_params.fs;
local_code = generate_ca_code_sampled(1, signal_params.fs, 1);
local_code = local_code(1:num_samples);

% 3. 下变频到基带并做循环相关
rx_baseband = rx_signal .* exp(-1j * 2 * pi * (signal_params.fIF + channel_params.doppler_extra) * time_vector);
correlation_profile = ifft(fft(rx_baseband) .* conj(fft(local_code)));
correlation_magnitude = abs(correlation_profile) .^ 2;
[peak_value_clean, peak_index_clean] = max(correlation_magnitude);
estimated_delay_clean = peak_index_clean - 1;

assert(abs(estimated_delay_clean - round(channel_params.delay_samples)) <= 3, ...
    '无多径情况下捕获到的码相位与设定延迟不一致。');

% 4. 加入一条多径后重复验证
channel_params_mp = channel_params;
channel_params_mp.multipath = struct( ...
    'delay_samples', 3, ...
    'attenuation_db', -6, ...
    'phase_rad', 0);

rx_signal_multipath = channel_model(tx_signal, channel_params_mp);
rx_baseband_multipath = rx_signal_multipath .* ...
    exp(-1j * 2 * pi * (signal_params.fIF + channel_params_mp.doppler_extra) * time_vector);
correlation_profile_multipath = ifft(fft(rx_baseband_multipath) .* conj(fft(local_code)));
correlation_magnitude_multipath = abs(correlation_profile_multipath) .^ 2;
[peak_value_mp, peak_index_mp] = max(correlation_magnitude_multipath);
estimated_delay_mp = peak_index_mp - 1;

% 绘图
figure('Name', 'GPS信道模型验证 / Channel Validation', 'Color', 'w');

subplot(2, 2, 1);
plot(0:999, tx_signal(1:1000), 'b-');
grid on;
xlabel('采样点 / Sample Index');
ylabel('幅值 / Amplitude');
title('发射端前1000点波形 / TX Signal');

subplot(2, 2, 2);
plot(0:(num_samples - 1), correlation_magnitude, 'b-', 'LineWidth', 1.2);
grid on;
xlabel('码相位 / Code Phase (samples)');
ylabel('相关功率 / Correlation Power');
title('无多径相关峰 / Correlation without Multipath');

subplot(2, 2, 3);
plot(0:(num_samples - 1), correlation_magnitude_multipath, 'r-', 'LineWidth', 1.2);
grid on;
xlabel('码相位 / Code Phase (samples)');
ylabel('相关功率 / Correlation Power');
title('有多径相关峰 / Correlation with Multipath');

subplot(2, 2, 4);
hold on;
plot(0:(num_samples - 1), correlation_magnitude / max(correlation_magnitude), 'b-', 'LineWidth', 1.0);
plot(0:(num_samples - 1), correlation_magnitude_multipath / max(correlation_magnitude_multipath), ...
    'r-', 'LineWidth', 1.0);
grid on;
xlabel('码相位 / Code Phase (samples)');
ylabel('归一化相关功率 / Normalized Correlation');
title('多径导致的相关峰变形 / Peak Distortion by Multipath');
legend('无多径', '一条多径');

fprintf('无多径：设定延迟 = %.1f samples，估计延迟 = %d samples，峰值 = %.3e\n', ...
    channel_params.delay_samples, estimated_delay_clean, peak_value_clean);
fprintf('有多径：主峰估计 = %d samples，峰值 = %.3e\n', estimated_delay_mp, peak_value_mp);
