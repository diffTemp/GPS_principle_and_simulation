function clk_params = decode_subframe1(subframe_bits)
%DECODE_SUBFRAME1 Decode GPS navigation subframe 1 clock parameters.
%   clk_params = DECODE_SUBFRAME1(subframe_bits) extracts the major clock
%   and SV-status fields from a 300-bit subframe 1.
%
%   ICD-GPS-200 Table 20-I bit map used here:
%   week_number : bits 61-70      (10 bits, unsigned)
%   code_on_L2  : bits 71-72      (2 bits, unsigned)
%   URA         : bits 73-76      (4 bits, unsigned)
%   SV_health   : bits 77-82      (6 bits, unsigned)
%   IODC        : bits 83-84 + 211-218   (10 bits, unsigned)
%   T_GD        : bits 197-204    (8 bits, signed, scale 2^-31)
%   t_oc        : bits 219-234    (16 bits, unsigned, scale 2^4)
%   a_f2        : bits 241-248    (8 bits, signed, scale 2^-55)
%   a_f1        : bits 249-264    (16 bits, signed, scale 2^-43)
%   a_f0        : bits 271-292    (22 bits, signed, scale 2^-31)

    subframe_bits = validate_subframe_bits(subframe_bits, mfilename);

    iodc_bits = [subframe_bits(83:84); subframe_bits(211:218)];

    clk_params = struct();
    clk_params.week_number = bits_to_unsigned(subframe_bits(61:70), 1);
    clk_params.code_on_L2 = bits_to_unsigned(subframe_bits(71:72), 1);
    clk_params.URA = bits_to_unsigned(subframe_bits(73:76), 1);
    clk_params.SV_health = bits_to_unsigned(subframe_bits(77:82), 1);
    clk_params.IODC = bits_to_unsigned(iodc_bits, 1);
    clk_params.T_GD = bits_to_signed(subframe_bits(197:204), 2^-31);
    clk_params.t_oc = bits_to_unsigned(subframe_bits(219:234), 2^4);
    clk_params.toc = clk_params.t_oc;
    clk_params.a_f2 = bits_to_signed(subframe_bits(241:248), 2^-55);
    clk_params.a_f1 = bits_to_signed(subframe_bits(249:264), 2^-43);
    clk_params.a_f0 = bits_to_signed(subframe_bits(271:292), 2^-31);
    clk_params.af2 = clk_params.a_f2;
    clk_params.af1 = clk_params.a_f1;
    clk_params.af0 = clk_params.a_f0;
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
