%TEST_ACQUISITION GPS L1 C/A信号PCPS捕获测试
% 本脚本完成以下验证：
% 1. 生成4颗卫星的10 ms测试信号
% 2. 对全部32颗PRN执行捕获
% 3. 验证存在卫星是否被正确检出
% 4. 对PRN 1的二维相关结果做3D可视化
% 5. 对未发射PRN 15验证 detected = false

clear;
clc;
close all;
rng(20260412);

current_dir = fileparts(mfilename('fullpath'));
addpath(current_dir);
addpath(fullfile(current_dir, '..', 'signal_gen'));
addpath(fullfile(current_dir, '..', 'channel'));

% 测试场景参数
present_prn_list = [1, 5, 12, 20];
true_cn0_list = [45, 42, 40, 38];
true_doppler_list = [1500, -3000, 500, -7500];
true_code_phase_samples = [0, 5000, 10000, 8000];

fs = 16.368e6;
f_if = 4.092e6;
duration = 10e-3;
samples_per_chip = fs / 1.023e6;
true_code_phase_chips = true_code_phase_samples / samples_per_chip;

signal_params = struct();
signal_params.prn_list = present_prn_list;
signal_params.fs = fs;
signal_params.fIF = f_if;
signal_params.duration = duration;
signal_params.cn0_list = true_cn0_list;
signal_params.doppler_list = true_doppler_list;
signal_params.code_phase_list = true_code_phase_chips;
signal_params.add_noise = false;

tx_signal = generate_gps_signal(signal_params);

% 信道不加多径，只保留通道接口
channel_params = struct();
channel_params.fs = fs;
channel_params.delay_samples = 0;
channel_params.doppler_extra = 0;
channel_params.cn0_db = 100;
channel_params.multipath = [];

rx_signal = channel_model(tx_signal, channel_params);

% 捕获参数
acq_params = struct();
acq_params.fs = fs;
acq_params.fIF = f_if;
acq_params.doppler_range = [-10000, 10000];
acq_params.doppler_step = 500;
% 为了稳定检出弱星，这里对10个1 ms相关结果做非相干累加
acq_params.coherent_ms = 10;
acq_params.threshold_ratio = 3.0;

all_prn_list = 1:32;
acq_results = acquisition_all(rx_signal, all_prn_list, acq_params);

% 结果整理
truth_present = false(1, 32);
truth_present(present_prn_list) = true;
detected_flags = [acq_results.detected];

code_phase_tolerance = 0.5 * samples_per_chip;
captured_truth_code_phase = mod(-true_code_phase_samples, round(fs * 1e-3));

fprintf('PRN | 检出 | 真实多普勒(Hz) | 捕获多普勒(Hz) | 真实码相位(samples) | 捕获码相位(samples) | 峰值比\n');
fprintf('----+------+----------------+----------------+---------------------+---------------------+--------\n');

for prn = all_prn_list
    result = acq_results(prn);

    if truth_present(prn)
        present_index = find(present_prn_list == prn, 1, 'first');
        true_doppler = true_doppler_list(present_index);
        % 循环相关输出的是“本地码需要平移的采样点数”
        true_code_phase = captured_truth_code_phase(present_index);
    else
        true_doppler = NaN;
        true_code_phase = NaN;
    end

    fprintf('%3d | %4d | %14.0f | %14.0f | %19.0f | %19.0f | %6.2f\n', ...
        prn, result.detected, true_doppler, result.doppler, true_code_phase, ...
        result.code_phase, result.peak_ratio);
end

% 存在卫星必须检出且参数误差满足要求
for sat_index = 1:numel(present_prn_list)
    prn = present_prn_list(sat_index);
    result = acq_results(prn);

    assert(result.detected, '存在卫星 PRN %d 未被正确检出。', prn);
    assert(abs(result.doppler - true_doppler_list(sat_index)) <= acq_params.doppler_step, ...
        'PRN %d 的捕获多普勒误差超出搜索步长。', prn);
    assert(abs(result.code_phase - captured_truth_code_phase(sat_index)) <= code_phase_tolerance, ...
        'PRN %d 的捕获码相位误差超过0.5个码片。', prn);
end

% 非存在卫星默认不应检出
unexpected_detected = find(detected_flags & ~truth_present);
assert(isempty(unexpected_detected), '存在未发射PRN被误检出。');

% 指定未发射PRN 15应明确未检出
assert(~acq_results(15).detected, '未发射的PRN 15 不应被检出。');

% 对PRN 1做3D相关峰可视化
prn1_result = acq_results(1);
code_axis = 0:(size(prn1_result.corr_matrix, 2) - 1);
doppler_axis = acq_params.doppler_range(1):acq_params.doppler_step:acq_params.doppler_range(2);

figure('Name', 'GPS捕获结果 / Acquisition Result', 'Color', 'w');

subplot(1, 2, 1);
imagesc(code_axis, doppler_axis, 10 * log10(prn1_result.corr_matrix + eps));
axis xy;
colorbar;
xlabel('码相位 / Code Phase (samples)');
ylabel('多普勒 / Doppler (Hz)');
title('PRN 1 二维相关图 / 2D Correlation Map');

subplot(1, 2, 2);
surf(code_axis, doppler_axis, 10 * log10(prn1_result.corr_matrix + eps), 'EdgeColor', 'none');
view(45, 45);
grid on;
xlabel('码相位 / Code Phase (samples)');
ylabel('多普勒 / Doppler (Hz)');
zlabel('相关功率 / Correlation Power (dB)');
title('PRN 1 三维捕获峰 / 3D Acquisition Peak');
