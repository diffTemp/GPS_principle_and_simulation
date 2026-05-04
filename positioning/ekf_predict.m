function ekf = ekf_predict(ekf, dt)
%EKF_PREDICT EKF prediction step for the 8-state GPS PVT model.

    validateattributes(dt, {'numeric'}, {'scalar', 'real', 'positive'}, mfilename, 'dt');

    F = eye(8);
    F(1:3, 4:6) = dt * eye(3);
    F(7, 8) = dt;

    Q = zeros(8, 8);
    q_pv = ekf.Sa * [
        (dt^3 / 3) * eye(3), (dt^2 / 2) * eye(3);
        (dt^2 / 2) * eye(3), dt * eye(3)
    ];
    q_clk = [
        ekf.Sf * dt + ekf.Sg * dt^3 / 3, ekf.Sg * dt^2 / 2;
        ekf.Sg * dt^2 / 2, ekf.Sg * dt
    ];

    Q(1:6, 1:6) = q_pv;
    Q(7:8, 7:8) = q_clk;

    ekf.x = F * ekf.x;
    ekf.P = F * ekf.P * F.' + Q;
    ekf.P = 0.5 * (ekf.P + ekf.P.');

    ekf.last_dt = dt;
    ekf.last_predict_F = F;
    ekf.last_predict_Q = Q;
    ekf.last_updated = false;
end
