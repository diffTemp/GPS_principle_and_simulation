function eph_part1 = decode_subframe2(subframe_bits)
%DECODE_SUBFRAME2 Decode GPS navigation subframe 2 ephemeris fields.
%   eph_part1 = DECODE_SUBFRAME2(subframe_bits) extracts the first half of
%   the ephemeris from a 300-bit subframe 2.
%
%   ICD-GPS-200 Table 20-II bit map used here:
%   IODE        : bits 61-68      (8 bits, unsigned)
%   C_rs        : bits 69-84      (16 bits, signed, scale 2^-5)
%   Delta_n     : bits 91-106     (16 bits, signed, scale 2^-43, semicircle/s)
%   M_0         : bits 107-114 + 121-144   (32 bits, signed, scale 2^-31, semicircle)
%   C_uc        : bits 151-166    (16 bits, signed, scale 2^-29)
%   e           : bits 167-174 + 181-204   (32 bits, unsigned, scale 2^-33)
%   C_us        : bits 211-226    (16 bits, signed, scale 2^-29)
%   sqrtA       : bits 227-234 + 241-264   (32 bits, unsigned, scale 2^-19)
%   t_oe        : bits 271-286    (16 bits, unsigned, scale 2^4)

    subframe_bits = validate_subframe_bits(subframe_bits, mfilename);

    m0_bits = [subframe_bits(107:114); subframe_bits(121:144)];
    e_bits = [subframe_bits(167:174); subframe_bits(181:204)];
    sqrt_a_bits = [subframe_bits(227:234); subframe_bits(241:264)];

    eph_part1 = struct();
    eph_part1.IODE = bits_to_unsigned(subframe_bits(61:68), 1);
    eph_part1.C_rs = bits_to_signed(subframe_bits(69:84), 2^-5);
    eph_part1.Crs = eph_part1.C_rs;
    eph_part1.Delta_n = bits_to_signed(subframe_bits(91:106), 2^-43) * pi;
    eph_part1.M_0 = bits_to_signed(m0_bits, 2^-31) * pi;
    eph_part1.M0 = eph_part1.M_0;
    eph_part1.C_uc = bits_to_signed(subframe_bits(151:166), 2^-29);
    eph_part1.Cuc = eph_part1.C_uc;
    eph_part1.e = bits_to_unsigned(e_bits, 2^-33);
    eph_part1.C_us = bits_to_signed(subframe_bits(211:226), 2^-29);
    eph_part1.Cus = eph_part1.C_us;
    eph_part1.sqrtA = bits_to_unsigned(sqrt_a_bits, 2^-19);
    eph_part1.A = eph_part1.sqrtA ^ 2;
    eph_part1.t_oe = bits_to_unsigned(subframe_bits(271:286), 2^4);
    eph_part1.toe = eph_part1.t_oe;
end

function subframe_bits = validate_subframe_bits(subframe_bits, caller_name)
    validateattributes(subframe_bits, {'numeric', 'logical'}, {'vector', 'numel', 300}, ...
        caller_name, 'subframe_bits');

    subframe_bits = double(subframe_bits(:));
    if any(subframe_bits ~= 0 & subframe_bits ~= 1)
        error('%s:InvalidBits', caller_name, ...
            'subframe_bits must contain only 0 or 1.');
    end
end
