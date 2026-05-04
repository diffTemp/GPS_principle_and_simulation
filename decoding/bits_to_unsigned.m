function val = bits_to_unsigned(bits, scale)
%BITS_TO_UNSIGNED Convert MSB-first bits to a scaled unsigned value.
%   val = BITS_TO_UNSIGNED(bits, scale) interprets the input 0/1 vector as
%   an unsigned integer and multiplies the result by scale.

    validateattributes(bits, {'numeric', 'logical'}, {'vector', 'nonempty'}, ...
        mfilename, 'bits');
    validateattributes(scale, {'numeric'}, {'scalar', 'real', 'nonnegative'}, ...
        mfilename, 'scale');

    bits = double(bits(:).');
    if any(bits ~= 0 & bits ~= 1)
        error('bits_to_unsigned:InvalidBits', 'bits must contain only 0 or 1.');
    end

    bit_width = numel(bits);
    integer_value = sum(bits .* 2 .^ ((bit_width - 1):-1:0));
    val = double(integer_value) * double(scale);
end
