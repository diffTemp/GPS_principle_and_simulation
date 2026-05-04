function [bits, bit_sums, block_ranges] = demodulate_bits(I_P, sync_offset)
%DEMODULATE_BITS Demodulate GPS navigation bits from 1 ms prompt outputs.
%   bits = DEMODULATE_BITS(I_P, sync_offset) groups prompt correlator
%   outputs into 20 ms blocks starting at sync_offset and decides the bit
%   by the sign of the 20 ms coherent sum.
%
%   Mapping convention:
%   positive sum -> bit 0
%   negative sum -> bit 1
%
%   This matches the signal generator in this workspace:
%   navigation symbol = 1 - 2 * nav_bit.
%
%   [bits, bit_sums, block_ranges] also returns each 20 ms sum and the
%   corresponding inclusive sample ranges in the original I_P sequence.

    validateattributes(I_P, {'numeric'}, {'vector', 'real', 'nonempty'}, ...
        mfilename, 'I_P');
    validateattributes(sync_offset, {'numeric'}, ...
        {'scalar', 'integer', '>=', 0, '<=', 19}, mfilename, 'sync_offset');

    I_P = double(I_P(:).');
    start_index = double(sync_offset) + 1;
    num_bits = floor((numel(I_P) - double(sync_offset)) / 20);

    if num_bits < 1
        error('demodulate_bits:InputTooShort', ...
            'I_P is too short to demodulate any complete 20 ms bit.');
    end

    bits = zeros(num_bits, 1);
    bit_sums = zeros(num_bits, 1);
    block_ranges = zeros(num_bits, 2);

    for bit_index = 1:num_bits
        block_start = start_index + (bit_index - 1) * 20;
        block_stop = block_start + 19;
        block_sum = sum(I_P(block_start:block_stop));

        bit_sums(bit_index) = block_sum;
        bits(bit_index) = double(block_sum < 0);
        block_ranges(bit_index, :) = [block_start, block_stop];
    end
end
