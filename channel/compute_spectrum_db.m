function [freq_axis_hz, spectrum_db] = compute_spectrum_db(signal, fs, nfft)
%COMPUTE_SPECTRUM_DB 计算并返回信号频谱的dB表示
%   [freq_axis_hz, spectrum_db] = COMPUTE_SPECTRUM_DB(signal, fs, nfft)

    signal = double(signal(:)).';

    if nargin < 3 || isempty(nfft)
        nfft = 2 ^ nextpow2(numel(signal));
    end

    spectrum = fftshift(fft(signal, nfft));
    spectrum_db = 20 * log10(abs(spectrum) + eps);
    freq_axis_hz = (-nfft / 2:(nfft / 2 - 1)) * fs / nfft;
end
