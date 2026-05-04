function [tau1, tau2] = loop_filter_coef(bw, zeta, k)
%LOOP_FILTER_COEF Compute second-order loop filter coefficients
%   [tau1, tau2] = LOOP_FILTER_COEF(bw, zeta, k)

    if ~isscalar(bw) || ~isreal(bw) || bw <= 0
        error('loop_filter_coef:InvalidBandwidth', 'bw must be positive.');
    end

    if ~isscalar(zeta) || ~isreal(zeta) || zeta <= 0
        error('loop_filter_coef:InvalidZeta', 'zeta must be positive.');
    end

    if ~isscalar(k) || ~isreal(k) || k <= 0
        error('loop_filter_coef:InvalidGain', 'k must be positive.');
    end

    wn = bw * 8 * zeta / (4 * zeta ^ 2 + 1);
    tau1 = k / (wn ^ 2);
    tau2 = 2 * zeta / wn;
end
