%TEST_SIGNAL_GEN GPS L1 C/A中频信号合成验证脚本
% 验证内容：
% 1. 生成两颗卫星的1 ms中频信号
% 2. 绘制前1000点时域波形
% 3. 绘制FFT频谱，观察中频附近的扩频带宽
% 4. 加噪后重新生成，比较频谱
% 5. 粗略验证理论C/N0与实际单星功率的一致性

clear;
clc;
close all;

params = struct();
params.prn_list = [1, 5];
params.fs = 16.368e6;
params.fIF = 4.092e6;
params.duration = 1e-3;
params.cn0_list = [45, 42];
params.doppler_list = [1000, -2000];
params.code_phase_list = [0, 511.5];
params.add_noise = false;

signal_noiseless = generate_gps_signal(params);

expected_length = round(params.fs * params.duration);
assert(length(signal_noiseless) == expected_length, '生成信号长度与fs*duration不一致。');

% 频谱计算
nfft = 2 ^ nextpow2(length(signal_noiseless));
[freq_axis_mhz, spectrum_noiseless_db] = compute_spectrum_db(signal_noiseless, params.fs, nfft);

% 加噪声后重新生成
params.add_noise = true;
signal_noisy = generate_gps_signal(params);
[~, spectrum_noisy_db] = compute_spectrum_db(signal_noisy, params.fs, nfft);

% 理论与实际单星功率粗略验证
noise_density = 10^(-204 / 10);
num_satellites = numel(params.prn_list);
theoretical_cn0_db = zeros(1, num_satellites);
measured_cn0_db = zeros(1, num_satellites);
theoretical_power = zeros(1, num_satellites);
measured_power = zeros(1, num_satellites);

for sat_index = 1:num_satellites
    single_params = params;
    single_params.prn_list = params.prn_list(sat_index);
    single_params.cn0_list = params.cn0_list(sat_index);
    single_params.doppler_list = params.doppler_list(sat_index);
    single_params.code_phase_list = params.code_phase_list(sat_index);
    single_params.add_noise = false;

    single_signal = generate_gps_signal(single_params);
    measured_power(sat_index) = mean(single_signal .^ 2);
    theoretical_power(sat_index) = 10^(params.cn0_list(sat_index) / 10) * noise_density;

    theoretical_cn0_db(sat_index) = 10 * log10(theoretical_power(sat_index) / noise_density);
    measured_cn0_db(sat_index) = 10 * log10(measured_power(sat_index) / noise_density);
end

% 绘图展示
figure('Name', 'GPS L1 C/A中频信号合成验证', 'Color', 'w');

subplot(2, 2, 1);
plot(0:999, signal_noiseless(1:1000), 'b-');
grid on;
xlabel('采样点');
ylabel('幅值');
title('前1000个采样点时域波形');

subplot(2, 2, 2);
plot(freq_axis_mhz, spectrum_noiseless_db, 'b-', 'LineWidth', 1.0);
grid on;
xlabel('频率 / MHz');
ylabel('幅度 / dB');
title('无噪声中频信号频谱');
xlim([(params.fIF - 2e6) / 1e6, (params.fIF + 2e6) / 1e6]);

subplot(2, 2, 3);
plot(freq_axis_mhz, spectrum_noiseless_db, 'b-', 'LineWidth', 1.0);
hold on;
plot(freq_axis_mhz, spectrum_noisy_db, 'r-', 'LineWidth', 1.0);
grid on;
xlabel('频率 / MHz');
ylabel('幅度 / dB');
title('加噪前后频谱对比');
legend('无噪声', '有噪声');
xlim([(params.fIF - 2e6) / 1e6, (params.fIF + 2e6) / 1e6]);

subplot(2, 2, 4);
bar(1:num_satellites, [theoretical_cn0_db(:), measured_cn0_db(:)]);
grid on;
xlabel('卫星序号');
ylabel('C/N0 / dB-Hz');
title('理论与实际C/N0粗略对比');
legend('理论', '实际');

fprintf('生成信号长度: %d，期望长度: %d\n', length(signal_noiseless), expected_length);

for sat_index = 1:num_satellites
    fprintf(['PRN %d: 理论功率 = %.3e W, 实测功率 = %.3e W, ', ...
        '理论C/N0 = %.2f dB-Hz, 实测C/N0 = %.2f dB-Hz\n'], ...
        params.prn_list(sat_index), theoretical_power(sat_index), measured_power(sat_index), ...
        theoretical_cn0_db(sat_index), measured_cn0_db(sat_index));
end

fprintf('加噪后频谱已生成，可观察扩频信号被噪声底淹没的效果。\n');

function [freq_axis_mhz, spectrum_db] = compute_spectrum_db(signal, fs, nfft)
    spectrum = fftshift(fft(signal, nfft));
    spectrum_db = 20 * log10(abs(spectrum) + eps);
    freq_axis = (-nfft / 2:(nfft / 2 - 1)) * fs / nfft;
    freq_axis_mhz = freq_axis / 1e6;
end
