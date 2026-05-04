function trk_result = tracking(rx_signal, acq_result, params)
%TRACKING GPS L1 C/A signal tracking with DLL and Costas PLL
%   trk_result = TRACKING(rx_signal, acq_result, params)
%   rx_signal  : received IF real-valued signal
%   acq_result : acquisition result containing prn, code_phase, doppler
%   params     : tracking parameter struct

    params = apply_default_params(params);
    validate_inputs(rx_signal, acq_result, params);

    fs = double(params.fs);
    f_if = double(params.fIF);
    pdi_ms = double(params.pdi_ms);
    total_ms = double(params.total_ms);
    pdi_sec = pdi_ms * 1e-3;

    chip_rate = 1.023e6;
    samples_per_chip = fs / chip_rate;
    num_updates = round(total_ms / pdi_ms);

    rx_signal = double(rx_signal(:)).';
    ca_code = double(generate_ca_code(acq_result.prn));

    zeta = 0.7;
    loop_gain = 1;
    [dll_tau1, dll_tau2] = loop_filter_coef(params.dll_bw, zeta, loop_gain);
    [pll_tau1, pll_tau2] = loop_filter_coef(params.pll_bw, zeta, loop_gain);

    code_freq_basis = chip_rate + double(acq_result.doppler) / 1540;
    carrier_freq_basis = f_if + double(acq_result.doppler);

    code_freq = code_freq_basis;
    carrier_freq = carrier_freq_basis;
    code_nco = 0;
    carrier_nco = 0;

    % In this workspace, acquisition.code_phase is the sample index of the
    % detected code start within the first 1 ms block. Tracking therefore
    % starts reading from that point, and the residual local code phase is 0.
    coarse_code_phase_samples = double(acq_result.code_phase);
    rem_code_phase = mod((coarse_code_phase_samples - floor(coarse_code_phase_samples)) / samples_per_chip, 1023);
    carrier_phase = 0;
    sample_pointer = floor(coarse_code_phase_samples) + 1;

    prev_dll_disc = 0;
    prev_pll_error = 0;

    trk_result = struct();
    trk_result.I_E = zeros(1, num_updates);
    trk_result.I_P = zeros(1, num_updates);
    trk_result.I_L = zeros(1, num_updates);
    trk_result.Q_E = zeros(1, num_updates);
    trk_result.Q_P = zeros(1, num_updates);
    trk_result.Q_L = zeros(1, num_updates);
    trk_result.code_phase = zeros(1, num_updates);
    trk_result.carrier_freq = zeros(1, num_updates);
    trk_result.carrier_phase = zeros(1, num_updates);
    trk_result.dll_disc = zeros(1, num_updates);
    trk_result.pll_disc = zeros(1, num_updates);
    trk_result.code_freq = zeros(1, num_updates);
    trk_result.prn = acq_result.prn;
    trk_result.fs = fs;
    trk_result.fIF = f_if;
    trk_result.pdi_ms = pdi_ms;
    trk_result.start_time_s = 0;
    trk_result.initial_code_phase_samples = coarse_code_phase_samples;

    for update_index = 1:num_updates
        accumulated_i = zeros(3, 1);
        accumulated_q = zeros(3, 1);

        for ms_index = 1:round(pdi_ms)
            %#ok<NASGU>
            chips_to_code_end = 1023 - rem_code_phase;
            blksize = ceil(chips_to_code_end / (code_freq / fs));

            if sample_pointer + blksize - 1 > numel(rx_signal)
                error('tracking:SignalTooShort', ...
                    'Input signal is too short to finish %d ms of tracking.', total_ms);
            end

            rx_block = rx_signal(sample_pointer:(sample_pointer + blksize - 1));
            sample_index = 0:(blksize - 1);
            code_phase_vector = rem_code_phase + sample_index * (code_freq / fs);

            % Generate Early / Prompt / Late local code replicas.
            code_matrix = ca_code(generate_code_indices(code_phase_vector, params.early_late_spacing));

            % Generate a continuous local carrier using the saved start phase.
            carrier = exp(-1j * (2 * pi * carrier_freq * sample_index / fs + carrier_phase));
            i_carrier = real(carrier(:));
            q_carrier = imag(carrier(:));

            % Vectorized 6-channel correlation for one update block.
            despread_matrix = code_matrix .* repmat(rx_block, 3, 1);
            accumulated_i = accumulated_i + despread_matrix * i_carrier;
            accumulated_q = accumulated_q + despread_matrix * q_carrier;

            rem_code_phase = mod(rem_code_phase + blksize * code_freq / fs - 1023, 1023);
            carrier_phase = mod(carrier_phase + 2 * pi * carrier_freq * blksize / fs, 2 * pi);
            sample_pointer = sample_pointer + blksize;
        end

        i_values = accumulated_i.';
        q_values = accumulated_q.';

        early_mag = hypot(i_values(1), q_values(1));
        late_mag = hypot(i_values(3), q_values(3));
        magnitude_sum = early_mag + late_mag;

        if magnitude_sum <= eps
            dll_disc = 0;
        else
            dll_disc = (early_mag - late_mag) / magnitude_sum;
        end

        pll_disc = compute_costas_discriminator(i_values(2), q_values(2));
        pll_error = pll_disc / (2 * pi);

        % Code loop uses negative feedback around the nominal code frequency.
        code_nco = code_nco ...
            + (dll_tau2 / dll_tau1) * (dll_disc - prev_dll_disc) ...
            + dll_disc * (pdi_sec / dll_tau1);

        % Carrier loop uses positive feedback around the acquisition carrier.
        carrier_nco = carrier_nco ...
            + (pll_tau2 / pll_tau1) * (pll_error - prev_pll_error) ...
            + pll_error * (pdi_sec / pll_tau1);

        code_freq = code_freq_basis - code_nco;
        carrier_freq = carrier_freq_basis + carrier_nco;

        prev_dll_disc = dll_disc;
        prev_pll_error = pll_error;

        trk_result.I_E(update_index) = i_values(1);
        trk_result.I_P(update_index) = i_values(2);
        trk_result.I_L(update_index) = i_values(3);
        trk_result.Q_E(update_index) = q_values(1);
        trk_result.Q_P(update_index) = q_values(2);
        trk_result.Q_L(update_index) = q_values(3);
        trk_result.code_phase(update_index) = rem_code_phase;
        trk_result.carrier_freq(update_index) = carrier_freq;
        trk_result.carrier_phase(update_index) = carrier_phase;
        trk_result.dll_disc(update_index) = dll_disc;
        trk_result.pll_disc(update_index) = pll_disc;
        trk_result.code_freq(update_index) = code_freq;
    end
end

function params = apply_default_params(params)
    if ~isfield(params, 'pdi_ms') || isempty(params.pdi_ms)
        params.pdi_ms = 1;
    end

    if ~isfield(params, 'dll_bw') || isempty(params.dll_bw)
        params.dll_bw = 2;
    end

    if ~isfield(params, 'pll_bw') || isempty(params.pll_bw)
        params.pll_bw = 25;
    end

    if ~isfield(params, 'early_late_spacing') || isempty(params.early_late_spacing)
        params.early_late_spacing = 0.5;
    end

    if ~isfield(params, 'total_ms') || isempty(params.total_ms)
        error('tracking:MissingTotalMs', 'params.total_ms is required.');
    end
end

function validate_inputs(rx_signal, acq_result, params)
    required_fields = {'fs', 'fIF', 'pdi_ms', 'dll_bw', 'pll_bw', 'early_late_spacing', 'total_ms'};

    for field_index = 1:numel(required_fields)
        field_name = required_fields{field_index};
        if ~isfield(params, field_name)
            error('tracking:MissingField', 'Missing field "%s" in params.', field_name);
        end
    end

    if ~isvector(rx_signal) || isempty(rx_signal)
        error('tracking:InvalidSignal', 'rx_signal must be a non-empty vector.');
    end

    if ~isstruct(acq_result) || ~isfield(acq_result, 'prn') || ...
            ~isfield(acq_result, 'code_phase') || ~isfield(acq_result, 'doppler')
        error('tracking:InvalidAcquisition', ...
            'acq_result must contain prn, code_phase, and doppler.');
    end

    if isfield(acq_result, 'detected') && ~acq_result.detected
        error('tracking:UndetectedSignal', ...
            'The requested satellite was not detected during acquisition.');
    end

    if ~isscalar(acq_result.prn) || acq_result.prn < 1 || acq_result.prn > 32
        error('tracking:InvalidPrn', 'acq_result.prn must be in the range 1..32.');
    end

    if ~isscalar(params.fs) || params.fs <= 0
        error('tracking:InvalidFs', 'params.fs must be positive.');
    end

    if ~isscalar(params.fIF) || ~isreal(params.fIF)
        error('tracking:InvalidFif', 'params.fIF must be a real scalar.');
    end

    if ~isscalar(params.pdi_ms) || params.pdi_ms <= 0 || abs(params.pdi_ms - round(params.pdi_ms)) > 1e-12
        error('tracking:InvalidPdi', 'params.pdi_ms must be a positive integer.');
    end

    if ~isscalar(params.total_ms) || params.total_ms <= 0 || ...
            abs(params.total_ms - round(params.total_ms)) > 1e-12
        error('tracking:InvalidTotalMs', 'params.total_ms must be a positive integer.');
    end

    update_count = params.total_ms / params.pdi_ms;
    if abs(update_count - round(update_count)) > 1e-12
        error('tracking:InvalidDuration', 'total_ms must be an integer multiple of pdi_ms.');
    end

    if ~isscalar(params.dll_bw) || params.dll_bw <= 0
        error('tracking:InvalidDllBw', 'params.dll_bw must be positive.');
    end

    if ~isscalar(params.pll_bw) || params.pll_bw <= 0
        error('tracking:InvalidPllBw', 'params.pll_bw must be positive.');
    end

    if ~isscalar(params.early_late_spacing) || params.early_late_spacing <= 0
        error('tracking:InvalidSpacing', 'params.early_late_spacing must be positive.');
    end

    required_samples = floor(double(acq_result.code_phase)) + ceil(params.fs * params.total_ms * 1e-3);
    if numel(rx_signal) < required_samples
        error('tracking:SignalTooShort', ...
            'Input signal is shorter than the requested tracking duration.');
    end
end

function code_indices = generate_code_indices(code_phase_vector, early_late_spacing)
    prompt_index = mod(floor(code_phase_vector), 1023) + 1;
    early_index = mod(floor(code_phase_vector - early_late_spacing / 2), 1023) + 1;
    late_index = mod(floor(code_phase_vector + early_late_spacing / 2), 1023) + 1;

    code_indices = [
        early_index;
        prompt_index;
        late_index
    ];
end

function pll_disc = compute_costas_discriminator(i_prompt, q_prompt)
    if abs(i_prompt) <= eps
        if abs(q_prompt) <= eps
            pll_disc = 0;
        else
            pll_disc = sign(q_prompt) * (pi / 2);
        end
        return;
    end

    pll_disc = atan(q_prompt / i_prompt);
end
