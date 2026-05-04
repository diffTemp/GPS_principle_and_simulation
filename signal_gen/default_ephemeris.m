function eph = default_ephemeris(prn)
%DEFAULT_EPHEMERIS Return a quantized test GPS broadcast ephemeris.
%   The defaults are aligned to the ICD-GPS-200 broadcast scale factors so
%   generate_nav_message() and the new decoder can round-trip the fields
%   exactly in tests.

    if ~isscalar(prn) || prn ~= floor(prn) || prn < 1 || prn > 32
        error('default_ephemeris:InvalidPrn', ...
            'PRN must be an integer in the range 1..32.');
    end

    eph = struct();
    eph.prn = prn;

    % The navigation message only carries the truncated 10-bit week number.
    eph.full_week_number = 2300;
    eph.week_number = mod(eph.full_week_number, 1024);

    % Subframe 1 control/status fields.
    eph.code_on_L2 = 1;
    eph.URA = 0;
    eph.SV_health = 0;
    eph.IODC = 85;
    eph.IODE = 85;

    % Clock reference epochs. Both are quantized in 16 s units.
    eph.toe = 0;
    eph.toc = 0;

    % SV clock parameters.
    eph.T_GD = quantize_signed(-2.3e-8, 2^-31);
    eph.af0 = quantize_signed(2.30e-4, 2^-31);
    eph.af1 = quantize_signed(-4.50e-12, 2^-43);
    eph.af2 = quantize_signed(0.0, 2^-55);

    % Orbit parameters.
    % Use a GPS-like 6-plane / 32-satellite layout. The 32 PRNs are mapped
    % onto 36 Walker slots, leaving a few empty slots but improving sky
    % coverage at a fixed receiver location compared with the denser 8x4 map.
    plane_count = 6;
    sats_per_plane = 6;
    walker_index = prn - 1;
    plane_id = floor(walker_index / sats_per_plane);
    slot_id = mod(walker_index, sats_per_plane);
    phase_fraction = slot_id / sats_per_plane + plane_id / (plane_count * sats_per_plane);

    eph.sqrtA = quantize_unsigned(5153.65, 2^-19);
    eph.A = eph.sqrtA ^ 2;

    eph.Crs = quantize_signed(120.0, 2^-5);
    eph.Delta_n = quantize_signed(4.50e-9, pi * 2^-43);
    eph.M0 = quantize_signed(wrap_to_pi(2 * pi * phase_fraction), pi * 2^-31);
    eph.Cuc = quantize_signed(2.20e-6, 2^-29);
    eph.e = quantize_unsigned(0.0050, 2^-33);
    eph.Cus = quantize_signed(-3.10e-6, 2^-29);

    eph.Cic = quantize_signed(1.20e-7, 2^-29);
    eph.Omega0 = quantize_signed(wrap_to_pi(2 * pi * plane_id / plane_count), pi * 2^-31);
    eph.Cis = quantize_signed(-1.10e-7, 2^-29);
    eph.i0 = quantize_signed(deg2rad(55), pi * 2^-31);
    eph.Crc = quantize_signed(250.0, 2^-5);
    eph.omega = quantize_signed(0.0, pi * 2^-31);
    eph.OmegaDot = quantize_signed(-8.00e-9, pi * 2^-43);
    eph.IDOT = quantize_signed(1.00e-10, pi * 2^-43);
    eph.toe = 0;
    eph.toc = eph.toe;
end

function quantized_value = quantize_signed(value, lsb_scale)
    quantized_value = round(value / lsb_scale) * lsb_scale;
end

function quantized_value = quantize_unsigned(value, lsb_scale)
    quantized_value = round(max(value, 0) / lsb_scale) * lsb_scale;
end

function angle_wrapped = wrap_to_pi(angle_rad)
    angle_wrapped = mod(angle_rad + pi, 2 * pi) - pi;
end
