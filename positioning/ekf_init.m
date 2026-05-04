function ekf = ekf_init(initial_pos, initial_clock, P0, varargin)
%EKF_INIT Initialize an 8-state GPS PVT extended Kalman filter.
%   State definition:
%   x = [px, py, pz, vx, vy, vz, c*dt, c*dt_dot]'
%   where position is in meters, velocity in m/s, clock bias in meters,
%   and clock drift in m/s.

    parser = inputParser();
    parser.addParameter('InitialVelocity', zeros(3, 1), @(x) isnumeric(x) && numel(x) == 3);
    parser.addParameter('InitialClockDrift', 0, @(x) isnumeric(x) && isscalar(x));
    parser.addParameter('Sa', 1.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Sf', 36.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Sg', 0.01, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('RBase', 5.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.parse(varargin{:});

    validateattributes(initial_pos, {'numeric'}, {'vector', 'numel', 3, 'real'}, ...
        mfilename, 'initial_pos');
    validateattributes(initial_clock, {'numeric'}, {'scalar', 'real'}, ...
        mfilename, 'initial_clock');
    validateattributes(P0, {'numeric'}, {'size', [8, 8], 'real'}, mfilename, 'P0');

    ekf = struct();
    ekf.x = zeros(8, 1);
    ekf.x(1:3) = double(initial_pos(:));
    ekf.x(4:6) = double(parser.Results.InitialVelocity(:));
    ekf.x(7) = double(initial_clock);
    ekf.x(8) = double(parser.Results.InitialClockDrift);

    ekf.P = double(P0);
    ekf.Sa = double(parser.Results.Sa);
    ekf.Sf = double(parser.Results.Sf);
    ekf.Sg = double(parser.Results.Sg);
    ekf.R_base = double(parser.Results.RBase);
    ekf.last_dt = NaN;
    ekf.last_predict_F = [];
    ekf.last_predict_Q = [];
    ekf.last_innovation = [];
    ekf.last_S = [];
    ekf.last_K = [];
    ekf.last_H = [];
    ekf.last_updated = false;
    ekf.last_num_sats = 0;
end
