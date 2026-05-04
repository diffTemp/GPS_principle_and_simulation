function how = decode_how_fields(subframe_bits)
%DECODE_HOW_FIELDS Decode the simplified HOW fields from one 300-bit subframe.
%   how = DECODE_HOW_FIELDS(subframe_bits) returns the TOW count and
%   subframe ID from word 2 of the subframe.
%
%   This workspace stores:
%   - TOW count in bits 31-47 (17 bits)
%   - subframe ID in bits 50-52 (3 bits)
%
%   The TOW count follows the ICD-style convention used in this workspace:
%   it refers to the start of the next subframe and is quantized in 6 s.

    validateattributes(subframe_bits, {'numeric', 'logical'}, {'vector', 'numel', 300}, ...
        mfilename, 'subframe_bits');

    subframe_bits = double(subframe_bits(:));
    if any(subframe_bits ~= 0 & subframe_bits ~= 1)
        error('decode_how_fields:InvalidBits', ...
            'subframe_bits must contain only 0 or 1.');
    end

    how = struct();
    how.tow_count = bits_to_unsigned(subframe_bits(31:47), 1);
    how.tow_next_subframe_s = how.tow_count * 6;
    how.subframe_id = bits_to_unsigned(subframe_bits(50:52), 1);
    how.subframe_start_s = wrap_gps_week_seconds(how.tow_next_subframe_s - 6);
end

function wrapped_seconds = wrap_gps_week_seconds(seconds_of_week)
    gps_week_s = 604800;
    wrapped_seconds = mod(seconds_of_week, gps_week_s);
end
