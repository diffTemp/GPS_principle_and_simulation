function signal = generate_gps_signal(params)
%GENERATE_GPS_SIGNAL Generate a real-valued GPS L1 C/A IF signal.
%   signal = GENERATE_GPS_SIGNAL(params) synthesizes one or more GPS L1 C/A
%   IF signals using BPSK(1) modulation.
%
%   Supported params fields:
%   params.prn_list        - satellite PRN list
%   params.fs              - sample rate in Hz
%   params.fIF             - IF frequency in Hz
%   params.duration        - signal duration in seconds
%   params.cn0_list        - per-satellite C/N0 in dB-Hz
%   params.doppler_list    - per-satellite Doppler in Hz
%   params.code_phase_list - per-satellite initial code phase in chips
%   params.add_noise       - whether to add white Gaussian noise
%   params.start_time_s    - optional time offset in seconds, used when a
%                            long signal is generated in chunks
%   params.signal_time_offset_list - optional per-satellite propagation
%                            delay in seconds. The signal observed at
%                            receiver time t is generated from transmitter
%                            time (t - offset).

    params = apply_default_params(params);
    validate_params(params);

    fs = double(params.fs);
    f_if = double(params.fIF);
    duration = double(params.duration);
    start_time_s = double(params.start_time_s);
    prn_list = double(params.prn_list(:)).';
    cn0_list = double(params.cn0_list(:)).';
    doppler_list = double(params.doppler_list(:)).';
    code_phase_list = double(params.code_phase_list(:)).';
    signal_time_offset_list = double(params.signal_time_offset_list(:)).';

    num_samples = round(fs * duration);
    sample_index = 0:(num_samples - 1);
    time_vector = start_time_s + sample_index / fs;

    signal = zeros(1, num_samples);

    % Thermal-noise density approximation in W/Hz.
    noise_density = 10^(-204 / 10);

    for sat_index = 1:numel(prn_list)
        prn = prn_list(sat_index);
        doppler_hz = doppler_list(sat_index);
        code_phase_chips = code_phase_list(sat_index);
        cn0_db_hz = cn0_list(sat_index);
        signal_time_offset_s = signal_time_offset_list(sat_index);

        eph = default_ephemeris(prn);
        nav_bits = generate_nav_message(eph);
        ca_code = generate_ca_code(prn);
        tx_time_vector = time_vector - signal_time_offset_s;

        nav_symbols = 1 - 2 * nav_bits(:).';
        nav_bit_indices = mod(floor(tx_time_vector * 50), numel(nav_symbols)) + 1;
        data_sequence = nav_symbols(nav_bit_indices);

        code_rate = 1.023e6 + doppler_hz / 1540;
        code_phase = code_phase_chips + tx_time_vector * code_rate;
        code_chip_indices = mod(floor(code_phase), 1023) + 1;
        code_sequence = ca_code(code_chip_indices);

        baseband_sequence = data_sequence .* code_sequence;

        cn0_linear = 10^(cn0_db_hz / 10);
        signal_power = cn0_linear * noise_density;
        carrier_amplitude = sqrt(2 * signal_power);

        carrier = cos(2 * pi * (f_if + doppler_hz) * time_vector);
        sat_signal = carrier_amplitude * baseband_sequence .* carrier;
        signal = signal + sat_signal;
    end

    if params.add_noise
        noise_variance = noise_density * fs / 2;
        noise = sqrt(noise_variance) * randn(1, num_samples);
        signal = signal + noise;
    end
end

function params = apply_default_params(params)
    if ~isfield(params, 'fs') || isempty(params.fs)
        params.fs = 16.368e6;
    end

    if ~isfield(params, 'fIF') || isempty(params.fIF)
        params.fIF = 4.092e6;
    end

    if ~isfield(params, 'duration') || isempty(params.duration)
        params.duration = 1e-3;
    end

    if ~isfield(params, 'add_noise') || isempty(params.add_noise)
        params.add_noise = false;
    end

    if ~isfield(params, 'start_time_s') || isempty(params.start_time_s)
        params.start_time_s = 0;
    end

    if ~isfield(params, 'signal_time_offset_list') || isempty(params.signal_time_offset_list)
        params.signal_time_offset_list = zeros(size(params.prn_list));
    end
end

function validate_params(params)
    required_fields = {'prn_list', 'cn0_list', 'doppler_list', 'code_phase_list'};

    for field_index = 1:numel(required_fields)
        field_name = required_fields{field_index};
        if ~isfield(params, field_name)
            error('generate_gps_signal:MissingField', ...
                'Missing parameter field "%s".', field_name);
        end
    end

    num_satellites = numel(params.prn_list);
    if num_satellites == 0
        error('generate_gps_signal:EmptyPrnList', 'prn_list cannot be empty.');
    end

    if numel(params.cn0_list) ~= num_satellites || ...
            numel(params.doppler_list) ~= num_satellites || ...
            numel(params.code_phase_list) ~= num_satellites || ...
            numel(params.signal_time_offset_list) ~= num_satellites
        error('generate_gps_signal:LengthMismatch', ...
            ['cn0_list, doppler_list, code_phase_list, and ' ...
             'signal_time_offset_list must match prn_list.']);
    end

    if ~isscalar(params.fs) || params.fs <= 0
        error('generate_gps_signal:InvalidFs', 'fs must be positive.');
    end

    if ~isscalar(params.fIF) || ~isreal(params.fIF)
        error('generate_gps_signal:InvalidFif', 'fIF must be a real scalar.');
    end

    if ~isscalar(params.duration) || params.duration <= 0
        error('generate_gps_signal:InvalidDuration', 'duration must be positive.');
    end

    if ~isscalar(params.start_time_s) || ~isreal(params.start_time_s)
        error('generate_gps_signal:InvalidStartTime', ...
            'start_time_s must be a real scalar.');
    end
end
