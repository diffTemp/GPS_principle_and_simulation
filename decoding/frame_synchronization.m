function [frame_start, is_inverted, matched_preamble] = frame_synchronization(bits)
%FRAME_SYNCHRONIZATION Search GPS subframe preamble in demodulated bits.
%   [frame_start, is_inverted] = FRAME_SYNCHRONIZATION(bits) searches the
%   demodulated navigation-bit stream for the GPS TLM preamble 10001011.
%   A candidate is accepted only if another preamble with the same polarity
%   appears 300 bits later, which matches the subframe spacing.
%
%   If the Costas loop resolves to the opposite carrier phase, the whole
%   bit stream is inverted. In that case the function detects the inverted
%   preamble and returns is_inverted = true.

    validateattributes(bits, {'numeric', 'logical'}, {'vector', 'nonempty'}, ...
        mfilename, 'bits');

    bits = double(bits(:).');
    if any(bits ~= 0 & bits ~= 1)
        error('frame_synchronization:InvalidBits', ...
            'bits must be a binary 0/1 vector.');
    end

    if numel(bits) < 308
        error('frame_synchronization:InputTooShort', ...
            'At least 308 bits are required to verify a 300-bit spacing.');
    end

    preamble = [1 0 0 0 1 0 1 1];
    inverted_preamble = 1 - preamble;

    frame_start = [];
    is_inverted = false;
    matched_preamble = [];

    max_start = numel(bits) - 307;
    for candidate_index = 1:max_start
        first_window = bits(candidate_index:(candidate_index + 7));
        second_window = bits((candidate_index + 300):(candidate_index + 307));

        if isequal(first_window, preamble) && isequal(second_window, preamble)
            frame_start = candidate_index;
            is_inverted = false;
            matched_preamble = first_window(:);
            return;
        end

        if isequal(first_window, inverted_preamble) && isequal(second_window, inverted_preamble)
            frame_start = candidate_index;
            is_inverted = true;
            matched_preamble = first_window(:);
            return;
        end
    end

    error('frame_synchronization:NotFound', ...
        'No valid subframe preamble pair separated by 300 bits was found.');
end
