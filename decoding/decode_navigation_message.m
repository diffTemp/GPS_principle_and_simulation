function eph = decode_navigation_message(subframes)
%DECODE_NAVIGATION_MESSAGE Decode GPS subframes 1/2/3 into ephemeris.
%   eph = DECODE_NAVIGATION_MESSAGE(subframes) decodes the first three GPS
%   navigation subframes and merges them into one ephemeris structure that
%   is compatible with satellite_position().
%
%   subframes should be a cell array whose first three elements are 300-bit
%   subframes extracted by extract_subframes().

    if ~iscell(subframes) || numel(subframes) < 3
        error('decode_navigation_message:InvalidInput', ...
            'subframes must be a cell array with at least three elements.');
    end

    clk_params = decode_subframe1(subframes{1});
    eph_part1 = decode_subframe2(subframes{2});
    eph_part2 = decode_subframe3(subframes{3});
    how_fields = cellfun(@decode_how_fields, subframes(1:min(5, numel(subframes))), ...
        'UniformOutput', false);

    if eph_part1.IODE ~= eph_part2.IODE
        error('decode_navigation_message:InconsistentIODE', ...
            'Subframe 2/3 IODE mismatch: %d vs %d.', ...
            eph_part1.IODE, eph_part2.IODE);
    end

    eph = struct();
    eph.week_number = clk_params.week_number;
    eph.code_on_L2 = clk_params.code_on_L2;
    eph.URA = clk_params.URA;
    eph.SV_health = clk_params.SV_health;
    eph.IODC = clk_params.IODC;
    eph.IODE = eph_part1.IODE;

    eph.T_GD = clk_params.T_GD;
    eph.toc = clk_params.toc;
    eph.af2 = clk_params.af2;
    eph.af1 = clk_params.af1;
    eph.af0 = clk_params.af0;

    eph.Crs = eph_part1.Crs;
    eph.Delta_n = eph_part1.Delta_n;
    eph.M0 = eph_part1.M0;
    eph.Cuc = eph_part1.Cuc;
    eph.e = eph_part1.e;
    eph.Cus = eph_part1.Cus;
    eph.sqrtA = eph_part1.sqrtA;
    eph.A = eph_part1.A;
    eph.toe = eph_part1.toe;

    eph.Cic = eph_part2.Cic;
    eph.Omega0 = eph_part2.Omega0;
    eph.Cis = eph_part2.Cis;
    eph.i0 = eph_part2.i0;
    eph.Crc = eph_part2.Crc;
    eph.omega = eph_part2.omega;
    eph.OmegaDot = eph_part2.OmegaDot;
    eph.IDOT = eph_part2.IDOT;

    eph.how = how_fields;
    eph.subframe_ids = cellfun(@(entry) entry.subframe_id, how_fields);
    eph.subframe_tow_counts = cellfun(@(entry) entry.tow_count, how_fields);
    eph.subframe_tow_next_s = cellfun(@(entry) entry.tow_next_subframe_s, how_fields);
    eph.subframe_start_s = cellfun(@(entry) entry.subframe_start_s, how_fields);
    eph.tow = eph.subframe_start_s(1);
end
