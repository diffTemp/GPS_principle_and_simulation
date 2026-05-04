function eph_part2 = decode_subframe3(subframe_bits)
%DECODE_SUBFRAME3 Decode GPS navigation subframe 3 ephemeris fields.
%   eph_part2 = DECODE_SUBFRAME3(subframe_bits) extracts the second half of
%   the ephemeris from a 300-bit subframe 3.
%
%   ICD-GPS-200 Table 20-II bit map used here:
%   C_ic        : bits 61-76      (16 bits, signed, scale 2^-29)
%   Omega_0     : bits 77-84 + 91-114   (32 bits, signed, scale 2^-31, semicircle)
%   C_is        : bits 121-136    (16 bits, signed, scale 2^-29)
%   i_0         : bits 137-144 + 151-174 (32 bits, signed, scale 2^-31, semicircle)
%   C_rc        : bits 181-196    (16 bits, signed, scale 2^-5)
%   omega       : bits 197-204 + 211-234 (32 bits, signed, scale 2^-31, semicircle)
%   OmegaDot    : bits 241-264    (24 bits, signed, scale 2^-43, semicircle/s)
%   IODE        : bits 271-278    (8 bits, unsigned)
%   IDOT        : bits 279-292    (14 bits, signed, scale 2^-43, semicircle/s)

    subframe_bits = validate_subframe_bits(subframe_bits, mfilename);

    omega0_bits = [subframe_bits(77:84); subframe_bits(91:114)];
    i0_bits = [subframe_bits(137:144); subframe_bits(151:174)];
    omega_bits = [subframe_bits(197:204); subframe_bits(211:234)];

    eph_part2 = struct();
    eph_part2.C_ic = bits_to_signed(subframe_bits(61:76), 2^-29);
    eph_part2.Cic = eph_part2.C_ic;
    eph_part2.Omega_0 = bits_to_signed(omega0_bits, 2^-31) * pi;
    eph_part2.Omega0 = eph_part2.Omega_0;
    eph_part2.C_is = bits_to_signed(subframe_bits(121:136), 2^-29);
    eph_part2.Cis = eph_part2.C_is;
    eph_part2.i_0 = bits_to_signed(i0_bits, 2^-31) * pi;
    eph_part2.i0 = eph_part2.i_0;
    eph_part2.C_rc = bits_to_signed(subframe_bits(181:196), 2^-5);
    eph_part2.Crc = eph_part2.C_rc;
    eph_part2.omega = bits_to_signed(omega_bits, 2^-31) * pi;
    eph_part2.OmegaDot = bits_to_signed(subframe_bits(241:264), 2^-43) * pi;
    eph_part2.IODE = bits_to_unsigned(subframe_bits(271:278), 1);
    eph_part2.IDOT = bits_to_signed(subframe_bits(279:292), 2^-43) * pi;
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
