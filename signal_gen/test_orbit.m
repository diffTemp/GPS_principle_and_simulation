%TEST_ORBIT GPS导航电文生成与卫星轨道计算验证脚本
% 本脚本验证：
% 1. 半天内卫星ECEF轨迹计算
% 2. 卫星到地心距离量级是否接近GPS轨道半径
% 3. 简化导航电文长度、前导码和子帧ID是否正确

clear;
clc;
close all;

% 1. 获取测试星历
eph = default_ephemeris(1);

% 2. 计算半天内每60秒一个采样点的卫星位置
time_vector = 0:60:43200;
num_epochs = numel(time_vector);
positions_ecef = zeros(3, num_epochs);

for epoch_index = 1:num_epochs
    positions_ecef(:, epoch_index) = satellite_position(time_vector(epoch_index), eph);
end

% 4. 验证到地心距离
radius_vector = sqrt(sum(positions_ecef .^ 2, 1));
mean_radius = mean(radius_vector);

assert(abs(mean_radius - 26560e3) < 5e5, '卫星平均轨道半径未接近26560 km。');

% 5. 生成导航电文并检查结构
nav_bits = generate_nav_message(eph);

assert(isa(nav_bits, 'double') && isvector(nav_bits), '导航电文输出必须是double向量。');
assert(length(nav_bits) == 1500, '导航电文长度必须为1500位。');

expected_preamble = [1; 0; 0; 0; 1; 0; 1; 1];

for subframe_id = 1:5
    subframe_start = (subframe_id - 1) * 300 + 1;

    % 检查每个子帧开头的TLM前导码
    preamble_bits = nav_bits(subframe_start:(subframe_start + 7));
    assert(isequal(preamble_bits, expected_preamble), '子帧%d前导码错误。', subframe_id);

    % HOW中的子帧ID位于第2个字的数据位20~22
    how_id_start = subframe_start + 30 + 19;
    subframe_id_bits = nav_bits(how_id_start:(how_id_start + 2)).';
    decoded_subframe_id = subframe_id_bits * [4; 2; 1];
    assert(decoded_subframe_id == subframe_id, '子帧%d的HOW子帧ID错误。', subframe_id);
end

% 3. 绘制轨迹
figure('Name', 'GPS卫星轨道验证', 'Color', 'w');

subplot(1, 2, 1);
plot3(positions_ecef(1, :), positions_ecef(2, :), positions_ecef(3, :), 'b-', 'LineWidth', 1.5);
grid on;
axis equal;
xlabel('X / m');
ylabel('Y / m');
zlabel('Z / m');
title('GPS卫星ECEF三维轨迹');

subplot(1, 2, 2);
plot(time_vector / 3600, radius_vector / 1e3, 'r-', 'LineWidth', 1.5);
grid on;
xlabel('时间 / h');
ylabel('地心距离 / km');
title('卫星地心距离随时间变化');

fprintf('平均轨道半径: %.3f km\n', mean_radius / 1e3);
fprintf('导航电文长度: %d bit\n', length(nav_bits));
fprintf('5个子帧的前导码和HOW子帧ID检查通过。\n');
