function rx_signal = channel_model(tx_signal, channel_params)
%CHANNEL_MODEL GPS信号传播信道简化模型
%   rx_signal = CHANNEL_MODEL(tx_signal, channel_params)
%   对输入的基带或中频实信号施加传播延迟、附加多普勒、多径和噪声。
%
%   输入：
%   tx_signal - 发射端信号，实数向量
%   channel_params.fs             - 采样率，单位Hz
%   channel_params.delay_samples  - 主径传播延迟，单位采样点，可为非整数
%   channel_params.doppler_extra  - 附加多普勒频移，单位Hz
%   channel_params.cn0_db         - 目标载噪比，单位dB-Hz
%   channel_params.multipath      - 多径结构体数组，可为空。每个元素包含：
%       .delay_samples            - 相对主径的额外延迟，单位采样点
%       .attenuation_db           - 相对主径的衰减，单位dB
%       .phase_rad                - 附加相位，单位rad
%
%   输出：
%   rx_signal - 经信道后接收信号，实数向量
%
%   说明：
%   1. 主径和多径先做分数延迟，再叠加附加多普勒；
%   2. 多普勒采用复指数乘法，再取实部输出；
%   3. 噪声按目标C/N0反推，基于当前无噪声接收信号平均功率设置。

    validate_channel_params(channel_params);

    tx_signal = double(tx_signal(:)).';
    fs = double(channel_params.fs);
    doppler_extra = double(channel_params.doppler_extra);
    target_cn0_db = double(channel_params.cn0_db);

    num_samples = numel(tx_signal);
    time_vector = (0:(num_samples - 1)) / fs;

    % 主径
    delayed_main = fractional_delay_signal(tx_signal, channel_params.delay_samples);
    analytic_main = make_analytic_signal(delayed_main);
    rx_complex = analytic_main .* exp(1j * 2 * pi * doppler_extra * time_vector);

    % 多径
    multipath = channel_params.multipath;
    for path_index = 1:numel(multipath)
        total_delay = channel_params.delay_samples + multipath(path_index).delay_samples;
        attenuation_linear = 10^(multipath(path_index).attenuation_db / 20);
        delayed_path = fractional_delay_signal(tx_signal, total_delay);
        analytic_path = make_analytic_signal(delayed_path);
        path_phase = 2 * pi * doppler_extra * time_vector + multipath(path_index).phase_rad;
        rx_complex = rx_complex + attenuation_linear * analytic_path .* exp(1j * path_phase);
    end

    rx_clean = real(rx_complex);

    % 由目标C/N0反推出噪声谱密度：
    % C/N0 = C / N0，故 N0 = C / (C/N0)
    signal_power = mean(rx_clean .^ 2);
    cn0_linear = 10^(target_cn0_db / 10);
    noise_density = signal_power / cn0_linear;

    % 实采样白噪声方差 sigma^2 = N0 * fs / 2
    noise_variance = noise_density * fs / 2;
    noise = sqrt(noise_variance) * randn(1, num_samples);

    rx_signal = rx_clean + noise;
end

function analytic_signal = make_analytic_signal(real_signal)
    real_signal = double(real_signal(:)).';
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

function validate_channel_params(channel_params)
    required_fields = {'fs', 'delay_samples', 'doppler_extra', 'cn0_db', 'multipath'};

    for field_index = 1:numel(required_fields)
        field_name = required_fields{field_index};
        if ~isfield(channel_params, field_name)
            error('channel_model:MissingField', '信道参数缺少字段 "%s"。', field_name);
        end
    end

    if ~isscalar(channel_params.fs) || channel_params.fs <= 0
        error('channel_model:InvalidFs', '采样率fs必须为正数。');
    end

    if ~isscalar(channel_params.delay_samples)
        error('channel_model:InvalidDelay', 'delay_samples必须为标量。');
    end

    if ~isscalar(channel_params.doppler_extra)
        error('channel_model:InvalidDoppler', 'doppler_extra必须为标量。');
    end

    if ~isscalar(channel_params.cn0_db)
        error('channel_model:InvalidCn0', 'cn0_db必须为标量。');
    end

    if isempty(channel_params.multipath)
        return;
    end

    for path_index = 1:numel(channel_params.multipath)
        path_params = channel_params.multipath(path_index);
        if ~isfield(path_params, 'delay_samples') || ...
                ~isfield(path_params, 'attenuation_db') || ...
                ~isfield(path_params, 'phase_rad')
            error('channel_model:InvalidMultipath', ...
                'multipath(%d) 缺少 delay_samples / attenuation_db / phase_rad 字段。', path_index);
        end
    end
end
