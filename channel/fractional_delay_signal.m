function delayed_signal = fractional_delay_signal(input_signal, delay_samples)
%FRACTIONAL_DELAY_SIGNAL 对输入信号施加分数采样点延迟
%   delayed_signal = FRACTIONAL_DELAY_SIGNAL(input_signal, delay_samples)
%   使用窗化sinc分数延迟滤波器实现，适合中频实信号。
%
%   输入：
%   input_signal   - 1xN 或 Nx1 信号
%   delay_samples  - 延迟量，单位采样点，可为非整数
%
%   输出：
%   delayed_signal - 与输入同长度的延迟信号

    input_was_column = iscolumn(input_signal);
    input_signal = double(input_signal(:)).';

    integer_delay = floor(delay_samples);
    fractional_delay = delay_samples - integer_delay;

    if abs(fractional_delay) < 1e-12
        filtered_signal = input_signal;
    else
        % 使用有限长窗化sinc逼近理想分数延迟滤波器
        filter_half_length = 20;
        tap_index = -filter_half_length:filter_half_length;
        window = hamming(numel(tap_index)).';
        fractional_filter = sinc(tap_index - fractional_delay) .* window;
        fractional_filter = fractional_filter / sum(fractional_filter);
        filtered_signal = conv(input_signal, fractional_filter, 'same');
    end

    num_samples = numel(filtered_signal);

    if integer_delay >= 0
        if integer_delay >= num_samples
            delayed_signal = zeros(1, num_samples);
        else
            delayed_signal = [zeros(1, integer_delay), filtered_signal(1:(num_samples - integer_delay))];
        end
    else
        advance_samples = min(-integer_delay, num_samples);
        delayed_signal = [filtered_signal((advance_samples + 1):end), zeros(1, advance_samples)];
    end

    if input_was_column
        delayed_signal = delayed_signal(:);
    end
end
