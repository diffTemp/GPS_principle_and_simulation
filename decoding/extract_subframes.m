function subframes = extract_subframes(bits, frame_start, is_inverted)
%EXTRACT_SUBFRAMES Extract five consecutive 300-bit GPS subframes.
%   subframes = EXTRACT_SUBFRAMES(bits, frame_start, is_inverted) extracts
%   five consecutive GPS subframes beginning at frame_start.
%
%   If is_inverted is true, the whole bit stream is inverted first to
%   resolve the 180-degree Costas ambiguity.

    validateattributes(bits, {'numeric', 'logical'}, {'vector', 'nonempty'}, ...
        mfilename, 'bits');
    validateattributes(frame_start, {'numeric'}, {'scalar', 'integer', '>=', 1}, ...
        mfilename, 'frame_start');
    validateattributes(is_inverted, {'numeric', 'logical'}, {'scalar'}, ...
        mfilename, 'is_inverted');

    bits = double(bits(:));
    if any(bits ~= 0 & bits ~= 1)
        error('extract_subframes:InvalidBits', ...
            'bits must be a binary 0/1 vector.');
    end

    if is_inverted
        aligned_bits = 1 - bits;
    else
        aligned_bits = bits;
    end

    required_stop = frame_start + 1500 - 1;
    if required_stop > numel(aligned_bits)
        error('extract_subframes:InputTooShort', ...
            'At least 1500 aligned bits are required after frame_start.');
    end

    subframes = cell(1, 5);
    for subframe_index = 1:5
        start_index = frame_start + (subframe_index - 1) * 300;
        stop_index = start_index + 299;
        subframes{subframe_index} = aligned_bits(start_index:stop_index);
    end
end
