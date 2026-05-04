function [bit_sync_offset, histogram_counts, transition_indices, metrics] = bit_synchronization(I_P)
%BIT_SYNCHRONIZATION Estimate the 20 ms GPS navigation-bit boundary.
%   bit_sync_offset = BIT_SYNCHRONIZATION(I_P) estimates the bit boundary
%   offset from 1 ms prompt correlator outputs I_P. The returned offset is
%   in the range 0..19 ms. If the offset is k, each data bit starts at
%   I_P(k+1), I_P(k+21), I_P(k+41), ...
%
%   [bit_sync_offset, histogram_counts, transition_indices, metrics] also
%   returns the 20-bin transition histogram, the detected sign-transition
%   indices, and a few quality metrics for validation.
%
%   Physical meaning:
%   When the navigation bit flips sign, the prompt correlator output also
%   flips sign. Those flip instants recur every 20 ms, so their positions
%   modulo 20 form a histogram with a dominant peak at the true bit edge.

    validateattributes(I_P, {'numeric'}, {'vector', 'real', 'nonempty'}, ...
        mfilename, 'I_P');

    I_P = double(I_P(:).');
    if numel(I_P) < 500
        error('bit_synchronization:InputTooShort', ...
            'I_P must contain at least 500 ms of prompt outputs.');
    end

    prompt_sign = sanitize_prompt_sign(I_P);
    transition_indices = find(diff(prompt_sign) ~= 0);

    if isempty(transition_indices)
        error('bit_synchronization:NoTransition', ...
            'No prompt sign transitions were found in I_P.');
    end

    transition_bins = mod(transition_indices, 20);
    histogram_counts = accumarray(transition_bins(:) + 1, 1, [20, 1]).';

    [peak_count, peak_index] = max(histogram_counts);
    bit_sync_offset = peak_index - 1;

    sorted_counts = sort(histogram_counts, 'descend');
    if numel(sorted_counts) >= 2
        second_peak_count = sorted_counts(2);
    else
        second_peak_count = 0;
    end

    metrics = struct();
    metrics.peak_count = peak_count;
    metrics.second_peak_count = second_peak_count;
    if second_peak_count == 0
        metrics.peak_to_second_ratio = inf;
    else
        metrics.peak_to_second_ratio = peak_count / second_peak_count;
    end
    metrics.num_transitions = numel(transition_indices);
end

function prompt_sign = sanitize_prompt_sign(I_P)
    prompt_sign = sign(I_P);
    first_nonzero_index = find(prompt_sign ~= 0, 1, 'first');

    if isempty(first_nonzero_index)
        error('bit_synchronization:AllZero', ...
            'I_P is all zeros, so bit synchronization cannot be performed.');
    end

    prompt_sign(1:first_nonzero_index) = prompt_sign(first_nonzero_index);

    for sample_index = (first_nonzero_index + 1):numel(prompt_sign)
        if prompt_sign(sample_index) == 0
            prompt_sign(sample_index) = prompt_sign(sample_index - 1);
        end
    end
end
