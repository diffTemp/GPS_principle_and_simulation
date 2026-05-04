function nav_bits = generate_nav_message(ephemeris_struct)
%GENERATE_NAV_MESSAGE Generate a simplified GPS navigation frame.
%   nav_bits = GENERATE_NAV_MESSAGE(ephemeris_struct) returns a 1500x1
%   binary column vector with 5 subframes x 300 bits. Each word keeps the
%   GPS 30-bit structure, but the last 6 bits are left as zeros instead of
%   true parity for this workspace.
%
%   Subframes 1/2/3 place the major fields at the ICD-GPS-200 broadcast
%   positions, so the decoder can extract them by absolute bit location.

    required_fields = {
        'week_number', 'code_on_L2', 'URA', 'SV_health', 'IODC', ...
        'T_GD', 'toc', 'af0', 'af1', 'af2', 'IODE', ...
        'Crs', 'Delta_n', 'M0', 'Cuc', 'e', 'Cus', 'A', 'toe', ...
        'Cic', 'Omega0', 'Cis', 'i0', 'Crc', 'omega', 'OmegaDot', 'IDOT'
    };

    for field_index = 1:numel(required_fields)
        field_name = required_fields{field_index};
        if ~isfield(ephemeris_struct, field_name)
            error('generate_nav_message:MissingField', ...
                'Ephemeris is missing field "%s".', field_name);
        end
    end

    nav_bits = zeros(1500, 1);

    subframe1_bits = build_subframe_shell(1, ephemeris_struct.toe);
    subframe2_bits = build_subframe_shell(2, ephemeris_struct.toe);
    subframe3_bits = build_subframe_shell(3, ephemeris_struct.toe);
    subframe4_bits = build_subframe_shell(4, ephemeris_struct.toe);
    subframe5_bits = build_subframe_shell(5, ephemeris_struct.toe);

    % Subframe 1 field map (absolute bit positions within the 300-bit subframe)
    % week_number : bits 61-70
    % code_on_L2  : bits 71-72
    % URA         : bits 73-76
    % SV_health   : bits 77-82
    % IODC        : bits 83-84 and 211-218
    % T_GD        : bits 197-204
    % t_oc        : bits 219-234
    % a_f2        : bits 241-248
    % a_f1        : bits 249-264
    % a_f0        : bits 271-292
    subframe1_bits = write_bits(subframe1_bits, 61:70, ...
        encode_unsigned(ephemeris_struct.week_number, 1, 10));
    subframe1_bits = write_bits(subframe1_bits, 71:72, ...
        encode_unsigned(ephemeris_struct.code_on_L2, 1, 2));
    subframe1_bits = write_bits(subframe1_bits, 73:76, ...
        encode_unsigned(ephemeris_struct.URA, 1, 4));
    subframe1_bits = write_bits(subframe1_bits, 77:82, ...
        encode_unsigned(ephemeris_struct.SV_health, 1, 6));

    iodc_bits = encode_unsigned(ephemeris_struct.IODC, 1, 10);
    subframe1_bits = write_bits(subframe1_bits, 83:84, iodc_bits(1:2));
    subframe1_bits = write_bits(subframe1_bits, 211:218, iodc_bits(3:10));

    subframe1_bits = write_bits(subframe1_bits, 197:204, ...
        encode_signed(ephemeris_struct.T_GD, 2^-31, 8));
    subframe1_bits = write_bits(subframe1_bits, 219:234, ...
        encode_unsigned(ephemeris_struct.toc, 2^4, 16));
    subframe1_bits = write_bits(subframe1_bits, 241:248, ...
        encode_signed(ephemeris_struct.af2, 2^-55, 8));
    subframe1_bits = write_bits(subframe1_bits, 249:264, ...
        encode_signed(ephemeris_struct.af1, 2^-43, 16));
    subframe1_bits = write_bits(subframe1_bits, 271:292, ...
        encode_signed(ephemeris_struct.af0, 2^-31, 22));

    % Subframe 2 field map (ICD-GPS-200 Table 20-II)
    % IODE        : bits 61-68
    % C_rs        : bits 69-84
    % Delta_n     : bits 91-106
    % M_0         : bits 107-114 and 121-144
    % C_uc        : bits 151-166
    % e           : bits 167-174 and 181-204
    % C_us        : bits 211-226
    % sqrtA       : bits 227-234 and 241-264
    % t_oe        : bits 271-286
    subframe2_bits = write_bits(subframe2_bits, 61:68, ...
        encode_unsigned(ephemeris_struct.IODE, 1, 8));
    subframe2_bits = write_bits(subframe2_bits, 69:84, ...
        encode_signed(ephemeris_struct.Crs, 2^-5, 16));
    subframe2_bits = write_bits(subframe2_bits, 91:106, ...
        encode_signed(ephemeris_struct.Delta_n, pi * 2^-43, 16));

    m0_bits = encode_signed(ephemeris_struct.M0, pi * 2^-31, 32);
    subframe2_bits = write_bits(subframe2_bits, 107:114, m0_bits(1:8));
    subframe2_bits = write_bits(subframe2_bits, 121:144, m0_bits(9:32));

    subframe2_bits = write_bits(subframe2_bits, 151:166, ...
        encode_signed(ephemeris_struct.Cuc, 2^-29, 16));

    e_bits = encode_unsigned(ephemeris_struct.e, 2^-33, 32);
    subframe2_bits = write_bits(subframe2_bits, 167:174, e_bits(1:8));
    subframe2_bits = write_bits(subframe2_bits, 181:204, e_bits(9:32));

    subframe2_bits = write_bits(subframe2_bits, 211:226, ...
        encode_signed(ephemeris_struct.Cus, 2^-29, 16));

    sqrt_a = sqrt(ephemeris_struct.A);
    sqrt_a_bits = encode_unsigned(sqrt_a, 2^-19, 32);
    subframe2_bits = write_bits(subframe2_bits, 227:234, sqrt_a_bits(1:8));
    subframe2_bits = write_bits(subframe2_bits, 241:264, sqrt_a_bits(9:32));

    subframe2_bits = write_bits(subframe2_bits, 271:286, ...
        encode_unsigned(ephemeris_struct.toe, 2^4, 16));

    % Subframe 3 field map (ICD-GPS-200 Table 20-II)
    % C_ic        : bits 61-76
    % Omega_0     : bits 77-84 and 91-114
    % C_is        : bits 121-136
    % i_0         : bits 137-144 and 151-174
    % C_rc        : bits 181-196
    % omega       : bits 197-204 and 211-234
    % OmegaDot    : bits 241-264
    % IODE        : bits 271-278
    % IDOT        : bits 279-292
    subframe3_bits = write_bits(subframe3_bits, 61:76, ...
        encode_signed(ephemeris_struct.Cic, 2^-29, 16));

    omega0_bits = encode_signed(ephemeris_struct.Omega0, pi * 2^-31, 32);
    subframe3_bits = write_bits(subframe3_bits, 77:84, omega0_bits(1:8));
    subframe3_bits = write_bits(subframe3_bits, 91:114, omega0_bits(9:32));

    subframe3_bits = write_bits(subframe3_bits, 121:136, ...
        encode_signed(ephemeris_struct.Cis, 2^-29, 16));

    i0_bits = encode_signed(ephemeris_struct.i0, pi * 2^-31, 32);
    subframe3_bits = write_bits(subframe3_bits, 137:144, i0_bits(1:8));
    subframe3_bits = write_bits(subframe3_bits, 151:174, i0_bits(9:32));

    subframe3_bits = write_bits(subframe3_bits, 181:196, ...
        encode_signed(ephemeris_struct.Crc, 2^-5, 16));

    omega_bits = encode_signed(ephemeris_struct.omega, pi * 2^-31, 32);
    subframe3_bits = write_bits(subframe3_bits, 197:204, omega_bits(1:8));
    subframe3_bits = write_bits(subframe3_bits, 211:234, omega_bits(9:32));

    subframe3_bits = write_bits(subframe3_bits, 241:264, ...
        encode_signed(ephemeris_struct.OmegaDot, pi * 2^-43, 24));
    subframe3_bits = write_bits(subframe3_bits, 271:278, ...
        encode_unsigned(ephemeris_struct.IODE, 1, 8));
    subframe3_bits = write_bits(subframe3_bits, 279:292, ...
        encode_signed(ephemeris_struct.IDOT, pi * 2^-43, 14));

    nav_bits(1:300) = subframe1_bits;
    nav_bits(301:600) = subframe2_bits;
    nav_bits(601:900) = subframe3_bits;
    nav_bits(901:1200) = subframe4_bits;
    nav_bits(1201:1500) = subframe5_bits;
    nav_bits = double(nav_bits);
end

function subframe_bits = build_subframe_shell(subframe_id, toe_seconds)
    subframe_bits = zeros(300, 1);

    % Word 1: TLM preamble 10001011 + zeros.
    tlm_data = zeros(24, 1);
    tlm_data(1:8) = [1; 0; 0; 0; 1; 0; 1; 1];
    subframe_bits(1:30) = [tlm_data; zeros(6, 1)];

    % Word 2: HOW with TOW count of the next subframe start and subframe ID.
    how_data = zeros(24, 1);
    tow_count = mod(floor(toe_seconds / 6) + subframe_id, 2^17);
    how_data(1:17) = encode_unsigned(tow_count, 1, 17);
    how_data(20:22) = encode_unsigned(subframe_id, 1, 3);
    subframe_bits(31:60) = [how_data; zeros(6, 1)];
end

function subframe_bits = write_bits(subframe_bits, positions, bit_values)
    bit_values = double(bit_values(:));
    if numel(positions) ~= numel(bit_values)
        error('generate_nav_message:LengthMismatch', ...
            'Bit-value length does not match destination positions.');
    end
    subframe_bits(positions) = bit_values;
end

function bits = encode_unsigned(value, lsb_scale, bit_width)
    if value < 0
        error('generate_nav_message:UnsignedNegative', ...
            'Unsigned field cannot be negative.');
    end

    quantized_value = round(value / lsb_scale);
    quantized_value = min(max(quantized_value, 0), 2^bit_width - 1);
    bits = integer_to_bits(quantized_value, bit_width);
end

function bits = encode_signed(value, lsb_scale, bit_width)
    min_value = -2^(bit_width - 1);
    max_value = 2^(bit_width - 1) - 1;

    quantized_value = round(value / lsb_scale);
    quantized_value = min(max(quantized_value, min_value), max_value);

    if quantized_value < 0
        quantized_value = quantized_value + 2^bit_width;
    end

    bits = integer_to_bits(quantized_value, bit_width);
end

function bits = integer_to_bits(integer_value, bit_width)
    bits = zeros(bit_width, 1);
    uint_value = uint64(integer_value);

    for bit_index = 1:bit_width
        shift_amount = bit_width - bit_index;
        bits(bit_index) = bitget(uint_value, shift_amount + 1);
    end
end
