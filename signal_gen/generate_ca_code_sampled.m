function sampled_code = generate_ca_code_sampled(prn, fs, num_ms)
%GENERATE_CA_CODE_SAMPLED 按给定采样率生成GPS L1 C/A码采样序列
%   sampled_code = GENERATE_CA_CODE_SAMPLED(prn, fs, num_ms)
%   返回按采样率fs采样、持续num_ms毫秒的C/A码，输出为 +1/-1。

    % 输入检查
    if ~isscalar(fs) || ~isreal(fs) || fs <= 0
        error('generate_ca_code_sampled:InvalidFs', '采样率fs必须是正实数。');
    end

    if ~isscalar(num_ms) || ~isreal(num_ms) || num_ms <= 0
        error('generate_ca_code_sampled:InvalidDuration', 'num_ms必须是正实数。');
    end

    % 先生成一个完整的1023码片C/A码周期
    ca_code = generate_ca_code(prn);

    chip_rate = 1.023e6;
    num_samples = round(fs * num_ms * 1e-3);

    % 建立每个采样点的时刻，并映射到对应码片索引
    sample_indices = 0:(num_samples - 1);
    sample_times = sample_indices / fs;
    chip_indices = mod(floor(sample_times * chip_rate), 1023) + 1;

    sampled_code = ca_code(chip_indices);
end
