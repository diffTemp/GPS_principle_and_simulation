%STAGE1_INTEGRATION GPS第一阶段总集成测试
% 运行本脚本可查看：
% 1. 单颗卫星C/A码
% 2. 发射端合成信号频谱
% 3. 信道后接收信号频谱
% 4. 目标卫星的粗捕获二维图
% 5. 各卫星设定参数与捕获参数对比报告

clear;
clc;
close all;

current_dir = fileparts(mfilename('fullpath'));
addpath(current_dir);
addpath(fullfile(current_dir, '..', 'signal_gen'));

% 第一阶段场景参数
signal_params = struct();
signal_params.prn_list = [1, 5, 12, 20];
signal_params.fs = 16.368e6;
signal_params.fIF = 4.092e6;
signal_params.duration = 1e-3;
signal_params.cn0_list = [45, 43, 45, 46];
signal_params.doppler_list = [1000, -2000, 1500, -500];
signal_params.code_phase_list = [0, 511.5, 230.25, 800.75];
signal_params.add_noise = false;

channel_params = struct();
channel_params.fs = signal_params.fs;
channel_params.delay_samples = 350.4;
channel_params.doppler_extra = 250;
channel_params.cn0_db = 55;
channel_params.multipath = [];

% 1. 发射端信号生成
tx_signal = generate_gps_signal(signal_params);

% 2. 经过统一信道
rx_signal = channel_model(tx_signal, channel_params);

% 3. 频谱
nfft = 2 ^ nextpow2(numel(tx_signal) * 4);
[freq_axis_hz, tx_spectrum_db] = compute_spectrum_db(tx_signal, signal_params.fs, nfft);
[~, rx_spectrum_db] = compute_spectrum_db(rx_signal, signal_params.fs, nfft);

% 4. 单颗卫星C/A码展示
ca_code_prn1 = generate_ca_code(1);

% 5. 对每颗卫星做粗捕获
doppler_search_bins = -4000:250:4000;
num_satellites = numel(signal_params.prn_list);
acquisition_results = cell(1, num_satellites);

for sat_index = 1:num_satellites
    acquisition_results{sat_index} = coarse_acquisition( ...
        rx_signal, signal_params.prn_list(sat_index), signal_params.fs, signal_params.fIF, doppler_search_bins);
end

target_satellite_index = 1;
target_result = acquisition_results{target_satellite_index};

% 绘图
figure('Name', 'GPS Stage-1 Integration / 第一阶段总集成', 'Color', 'w');

subplot(2, 2, 1);
stairs(0:99, ca_code_prn1(1:100), 'LineWidth', 1.2);
grid on;
xlabel('码片索引 / Chip Index');
ylabel('幅值 / Amplitude');
title('PRN 1 C/A码前100码片 / First 100 Chips');

subplot(2, 2, 2);
plot(freq_axis_hz / 1e6, tx_spectrum_db, 'b-', 'LineWidth', 1.0);
grid on;
xlabel('频率 / MHz');
ylabel('幅度 / dB');
title('发射端频谱 / TX Spectrum');
xlim([(signal_params.fIF - 2e6) / 1e6, (signal_params.fIF + 2e6) / 1e6]);

subplot(2, 2, 3);
plot(freq_axis_hz / 1e6, rx_spectrum_db, 'r-', 'LineWidth', 1.0);
grid on;
xlabel('频率 / MHz');
ylabel('幅度 / dB');
title('信道后频谱 / RX Spectrum');
xlim([(signal_params.fIF - 2e6) / 1e6, (signal_params.fIF + 2e6) / 1e6]);

subplot(2, 2, 4);
imagesc(0:(numel(rx_signal) - 1), target_result.doppler_bins, 10 * log10(target_result.correlation_map + eps));
axis xy;
colorbar;
xlabel('码相位 / Code Phase (samples)');
ylabel('多普勒 / Doppler (Hz)');
title(sprintf('PRN %d 粗捕获二维图 / Acquisition Map', signal_params.prn_list(target_satellite_index)));

% 打印结果报告
fprintf('================ Stage-1 Integration Report ================\n');
fprintf('统一信道延迟: %.1f samples, 统一附加多普勒: %.1f Hz, 信道目标C/N0: %.1f dB-Hz\n', ...
    channel_params.delay_samples, channel_params.doppler_extra, channel_params.cn0_db);
fprintf('\n');
fprintf('PRN | Set Doppler(Hz) | Captured Doppler(Hz) | Set Code Phase(samples) | Captured Code Phase(samples) | Peak/Mean\n');
fprintf('----+-----------------+----------------------+--------------------------+-----------------------------+---------\n');

for sat_index = 1:num_satellites
    prn = signal_params.prn_list(sat_index);
    expected_doppler = signal_params.doppler_list(sat_index) + channel_params.doppler_extra;
    expected_code_phase = mod( ...
        channel_params.delay_samples - signal_params.code_phase_list(sat_index) * signal_params.fs / 1.023e6, ...
        numel(rx_signal));

    result = acquisition_results{sat_index};

    fprintf('%3d | %15.1f | %20.1f | %24.1f | %27d | %7.2f\n', ...
        prn, expected_doppler, result.doppler_hz, expected_code_phase, ...
        result.code_phase_samples, result.peak_to_mean_ratio);
end

fprintf('============================================================\n');
