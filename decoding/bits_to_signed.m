function val = bits_to_signed(bits, scale)
%BITS_TO_SIGNED Convert MSB-first two's-complement bits to a scaled value.
%   val = BITS_TO_SIGNED(bits, scale) interprets the input 0/1 vector as a
%   signed two's-complement integer and multiplies the result by scale.

    validateattributes(bits, {'numeric', 'logical'}, {'vector', 'nonempty'}, ...
        mfilename, 'bits');
    validateattributes(scale, {'numeric'}, {'scalar', 'real'}, ...
        mfilename, 'scale');

    bits = double(bits(:).');
    if any(bits ~= 0 & bits ~= 1)
        error('bits_to_signed:InvalidBits', 'bits must contain only 0 or 1.');
    end

    bit_width = numel(bits);
    integer_value = sum(bits .* 2 .^ ((bit_width - 1):-1:0));
    if bits(1) == 1
        integer_value = integer_value - 2^bit_width;
    end

    val = double(integer_value) * double(scale);
end
