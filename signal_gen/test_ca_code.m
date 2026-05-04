%TEST_CA_CODE GPS L1 C/A码生成与相关特性验证脚本
% 本脚本完成以下验证：
% 1. 绘制PRN=1前50个码片波形
% 2. 绘制PRN=1的归一化循环自相关
% 3. 绘制PRN=1与PRN=2的归一化循环互相关
% 4. 检查按16.368 MHz采样1 ms后的序列长度

clear;
clc;
close all;

prn_1 = 1;
prn_2 = 2;
code_length = 1023;

% 生成两个PRN的C/A码
ca_code_prn1 = generate_ca_code(prn_1);
ca_code_prn2 = generate_ca_code(prn_2);

%% 验证1：绘制PRN=1前50个码片波形
chips_to_plot = 50;
chip_axis = 0:(chips_to_plot - 1);

%% 验证2：计算PRN=1归一化循环自相关
% 对于实值序列，循环相关可通过FFT高效计算
auto_corr = real(ifft(fft(ca_code_prn1) .* conj(fft(ca_code_prn1)))) / code_length;
auto_corr_nonzero = auto_corr(2:end);

% Gold码理论上的非零移位三值
gold_levels = [-65, -1, 63] / code_length;
observed_levels = unique(round(auto_corr_nonzero * code_length));

% 自相关主峰应为1
assert(abs(auto_corr(1) - 1) < 1e-12, 'PRN=1自相关在0偏移处不等于1。');

%% 验证3：计算PRN=1与PRN=2归一化循环互相关
cross_corr = real(ifft(fft(ca_code_prn1) .* conj(fft(ca_code_prn2)))) / code_length;
cross_corr_peak = max(abs(cross_corr));

% 互相关峰值应显著小于自相关主峰
assert(cross_corr_peak < 0.1, 'PRN=1与PRN=2互相关峰值异常偏大。');

%% 验证4：生成采样后的C/A码并检查长度
fs = 16.368e6;
num_ms = 1;
sampled_code = generate_ca_code_sampled(prn_1, fs, num_ms);
expected_num_samples = round(fs * num_ms * 1e-3);

assert(length(sampled_code) == expected_num_samples, '采样后C/A码长度不正确。');

%% 绘图展示
figure('Name', 'GPS L1 C/A码验证', 'Color', 'w');

subplot(3, 1, 1);
stairs(chip_axis, ca_code_prn1(1:chips_to_plot), 'LineWidth', 1.2);
grid on;
xlim([0, chips_to_plot - 1]);
ylim([-1.5, 1.5]);
xlabel('码片索引');
ylabel('幅值');
title('PRN 1 C/A码前50个码片');

subplot(3, 1, 2);
stem(0:(code_length - 1), auto_corr, 'filled', 'MarkerSize', 2);
grid on;
xlim([0, code_length - 1]);
xlabel('循环移位');
ylabel('归一化自相关');
title('PRN 1 C/A码归一化循环自相关');

subplot(3, 1, 3);
stem(0:(code_length - 1), cross_corr, 'filled', 'MarkerSize', 2);
grid on;
xlim([0, code_length - 1]);
xlabel('循环移位');
ylabel('归一化互相关');
title('PRN 1 与 PRN 2 C/A码归一化循环互相关');

%% 输出验证结果
fprintf('PRN 1自相关0偏移峰值: %.6f\n', auto_corr(1));
fprintf('PRN 1非零移位自相关观测值(乘以1023后取整): ');
fprintf('%d ', observed_levels);
fprintf('\n');
fprintf('理论Gold码三值(乘以1023): -65, -1, 63\n');
fprintf('理论Gold码三值(归一化): %.6f, %.6f, %.6f\n', gold_levels(1), gold_levels(2), gold_levels(3));
fprintf('PRN 1与PRN 2互相关峰值: %.6f\n', cross_corr_peak);
fprintf('采样后C/A码长度: %d，期望长度: %d\n', length(sampled_code), expected_num_samples);
