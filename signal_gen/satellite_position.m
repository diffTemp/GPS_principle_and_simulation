function [pos_ecef, vel_ecef] = satellite_position(t, eph)
%SATELLITE_POSITION 根据广播星历计算GPS卫星ECEF位置和速度
%   [pos_ecef, vel_ecef] = SATELLITE_POSITION(t, eph)
%   输入:
%       t   - GPS时间，单位秒
%       eph - 星历结构体，字段定义见default_ephemeris.m
%   输出:
%       pos_ecef - 3x1 ECEF坐标，单位m
%       vel_ecef - 3x1 ECEF速度，单位m/s

    validate_ephemeris(eph);

    pos_ecef = satellite_position_only(t, eph);

    % 速度采用中心差分近似，时间步长为1 ms
    delta_t = 1e-3;
    pos_forward = satellite_position_only(t + delta_t, eph);
    pos_backward = satellite_position_only(t - delta_t, eph);
    vel_ecef = (pos_forward - pos_backward) / (2 * delta_t);
end

function pos_ecef = satellite_position_only(t, eph)
    % 来源：ICD-GPS-200 Table 20-IV，GPS标准引力常数和地球自转角速度
    mu = 3.986005e14;
    omega_e = 7.2921151467e-5;

    % 1. 计算规化时间tk，并处理周翻转
    tk = t - eph.toe;
    if tk > 302400
        tk = tk - 604800;
    elseif tk < -302400
        tk = tk + 604800;
    end

    % 2. 计算改正后的平均角速度
    % 来源：ICD-GPS-200 Table 20-IV
    semi_major_axis = eph.A;
    n0 = sqrt(mu / semi_major_axis^3);
    n = n0 + eph.Delta_n;

    % 3. 平近点角
    Mk = eph.M0 + n * tk;

    % 4. 牛顿迭代求解开普勒方程 E - e*sin(E) = M
    Ek = solve_kepler(Mk, eph.e);

    % 5. 真近点角
    nu_k = atan2(sqrt(1 - eph.e^2) * sin(Ek), cos(Ek) - eph.e);

    % 6. 升交角距
    phi_k = nu_k + eph.omega;

    % 7. 二阶调和改正
    delta_u = eph.Cus * sin(2 * phi_k) + eph.Cuc * cos(2 * phi_k);
    delta_r = eph.Crs * sin(2 * phi_k) + eph.Crc * cos(2 * phi_k);
    delta_i = eph.Cis * sin(2 * phi_k) + eph.Cic * cos(2 * phi_k);

    % 8. 改正后的轨道参数
    u_k = phi_k + delta_u;
    r_k = semi_major_axis * (1 - eph.e * cos(Ek)) + delta_r;
    i_k = eph.i0 + delta_i + eph.IDOT * tk;

    % 9. 轨道平面坐标
    x_orbital = r_k * cos(u_k);
    y_orbital = r_k * sin(u_k);

    % 10. 改正后的升交点经度
    omega_k = eph.Omega0 + (eph.OmegaDot - omega_e) * tk - omega_e * eph.toe;

    % 11. 从轨道平面转换到ECEF坐标系
    pos_ecef = zeros(3, 1);
    pos_ecef(1) = x_orbital * cos(omega_k) - y_orbital * cos(i_k) * sin(omega_k);
    pos_ecef(2) = x_orbital * sin(omega_k) + y_orbital * cos(i_k) * cos(omega_k);
    pos_ecef(3) = y_orbital * sin(i_k);
end

function eccentric_anomaly = solve_kepler(mean_anomaly, eccentricity)
    eccentric_anomaly = mean_anomaly;

    for iteration = 1:50
        residual = eccentric_anomaly - eccentricity * sin(eccentric_anomaly) - mean_anomaly;
        derivative = 1 - eccentricity * cos(eccentric_anomaly);
        correction = residual / derivative;
        eccentric_anomaly = eccentric_anomaly - correction;

        if abs(correction) < 1e-12
            return;
        end
    end

    error('satellite_position:KeplerNotConverged', '开普勒方程未在规定迭代次数内收敛。');
end

function validate_ephemeris(eph)
    required_fields = {
        'toe', 'A', 'Delta_n', 'M0', 'e', 'omega', ...
        'Cus', 'Cuc', 'Crs', 'Crc', 'Cis', 'Cic', ...
        'i0', 'IDOT', 'Omega0', 'OmegaDot'
    };

    for field_index = 1:numel(required_fields)
        if ~isfield(eph, required_fields{field_index})
            error('satellite_position:MissingField', ...
                '星历结构体缺少字段 "%s"。', required_fields{field_index});
        end
    end
end
