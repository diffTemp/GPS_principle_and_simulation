function ca_code = generate_ca_code(prn)
%GENERATE_CA_CODE 生成指定PRN号的GPS L1 C/A码
%   ca_code = GENERATE_CA_CODE(prn) 返回长度为1023的C/A码序列，
%   输出为 +1/-1 形式，便于后续直接进行BPSK调制。

    % 输入检查
    if ~isscalar(prn) || prn ~= floor(prn) || prn < 1 || prn > 32
        error('generate_ca_code:InvalidPrn', 'PRN编号必须是1到32之间的整数。');
    end

    % 标准GPS ICD中PRN 1~32对应的G2抽头位置
    g2_tap_table = [
        2,  6;
        3,  7;
        4,  8;
        5,  9;
        1,  9;
        2, 10;
        1,  8;
        2,  9;
        3, 10;
        2,  3;
        3,  4;
        5,  6;
        6,  7;
        7,  8;
        8,  9;
        9, 10;
        1,  4;
        2,  5;
        3,  6;
        4,  7;
        5,  8;
        6,  9;
        1,  3;
        4,  6;
        5,  7;
        6,  8;
        7,  9;
        8, 10;
        1,  6;
        2,  7;
        3,  8;
        4,  9
    ];

    selected_taps = g2_tap_table(prn, :);

    % G1、G2寄存器均初始化为全1
    g1_register = ones(1, 10);
    g2_register = ones(1, 10);

    % 先以0/1形式生成，再统一映射为+1/-1
    ca_code_binary = zeros(1, 1023);

    for chip_index = 1:1023
        % 当前时刻G1输出取第10级
        g1_output = g1_register(10);

        % G2根据当前PRN选取两个抽头异或后输出
        g2_output = xor(g2_register(selected_taps(1)), g2_register(selected_taps(2)));

        % Gold码输出为G1与G2输出异或
        ca_code_binary(chip_index) = xor(g1_output, g2_output);

        % 按给定反馈多项式更新G1:
        % 1 + x^3 + x^10 -> 反馈抽头为第3级和第10级
        g1_feedback = xor(g1_register(3), g1_register(10));

        % 按给定反馈多项式更新G2:
        % 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10
        g2_feedback = xor(g2_register(2), g2_register(3));
        g2_feedback = xor(g2_feedback, g2_register(6));
        g2_feedback = xor(g2_feedback, g2_register(8));
        g2_feedback = xor(g2_feedback, g2_register(9));
        g2_feedback = xor(g2_feedback, g2_register(10));

        % 寄存器右移，新的反馈比特移入第1级
        g1_register = [g1_feedback, g1_register(1:9)];
        g2_register = [g2_feedback, g2_register(1:9)];
    end

    % 将0/1映射为+1/-1：0 -> +1, 1 -> -1
    ca_code = 1 - 2 * ca_code_binary;
end
