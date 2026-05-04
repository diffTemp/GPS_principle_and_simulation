function [trajectory, ekf_history] = run_ekf(observations_sequence, dt, varargin)
%RUN_EKF Run the GPS PVT EKF over a sequence of observation epochs.
%   observations_sequence is a cell array; each cell holds the observation
%   struct array of one epoch. Empty cells are allowed and trigger a pure
%   predict step with no update.

    parser = inputParser();
    parser.addParameter('InitialGuess', [0; 0; 0; 0], @(x) isnumeric(x) && numel(x) == 4);
    parser.addParameter('P0', diag([1e6, 1e6, 1e6, 1e4, 1e4, 1e4, 1e8, 1e4]), ...
        @(x) isnumeric(x) && isequal(size(x), [8, 8]));
    parser.addParameter('Sa', 1.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Sf', 36.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('Sg', 0.01, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.addParameter('RBase', 5.0, @(x) isnumeric(x) && isscalar(x) && x > 0);
    parser.parse(varargin{:});

    if ~iscell(observations_sequence) || isempty(observations_sequence)
        error('run_ekf:InvalidInput', ...
            'observations_sequence must be a non-empty cell array.');
    end
    validateattributes(dt, {'numeric'}, {'scalar', 'real', 'positive'}, mfilename, 'dt');

    first_valid_epoch = find(cellfun(@(obs) isstruct(obs) && ~isempty(obs), observations_sequence), 1, 'first');
    if isempty(first_valid_epoch)
        error('run_ekf:NoValidEpoch', ...
            'The observation sequence contains no valid observation epoch.');
    end

    [initial_pos, initial_clock, ~, ls_info] = ls_position( ...
        observations_sequence{first_valid_epoch}, ...
        'InitialGuess', parser.Results.InitialGuess);
    initial_clock_m = initial_clock * 299792458;

    ekf = ekf_init(initial_pos, initial_clock_m, parser.Results.P0, ...
        'Sa', parser.Results.Sa, ...
        'Sf', parser.Results.Sf, ...
        'Sg', parser.Results.Sg, ...
        'RBase', parser.Results.RBase);

    num_epochs = numel(observations_sequence);
    trajectory = nan(num_epochs, 3);
    ekf_history = repmat(struct( ...
        'x', [], ...
        'P', [], ...
        'updated', false, ...
        'num_sats', 0, ...
        'innovation', [], ...
        'innovation_rms', NaN, ...
        'delta_pos_norm', NaN), 1, num_epochs);

    for epoch_index = 1:num_epochs
        if epoch_index == first_valid_epoch
            if epoch_index > 1
                for pad_index = 1:(epoch_index - 1)
                    trajectory(pad_index, :) = ekf.x(1:3).';
                    ekf_history(pad_index) = snapshot_history(ekf);
                end
            end
        else
            ekf = ekf_predict(ekf, dt);
            if isstruct(observations_sequence{epoch_index}) && ~isempty(observations_sequence{epoch_index})
                pre_update_pos = ekf.x(1:3);
                ekf = ekf_update(ekf, observations_sequence{epoch_index});
                ekf_history(epoch_index).delta_pos_norm = norm(ekf.x(1:3) - pre_update_pos);
            else
                ekf.last_updated = false;
                ekf.last_num_sats = 0;
            end
        end

        trajectory(epoch_index, :) = ekf.x(1:3).';
        snapshot = snapshot_history(ekf);
        if epoch_index == first_valid_epoch
            snapshot.delta_pos_norm = norm(ls_info.final_delta_norm);
        elseif isfield(ekf_history(epoch_index), 'delta_pos_norm') && ...
                isfinite(ekf_history(epoch_index).delta_pos_norm)
            snapshot.delta_pos_norm = ekf_history(epoch_index).delta_pos_norm;
        end
        ekf_history(epoch_index) = snapshot;
    end
end

function snapshot = snapshot_history(ekf)
    snapshot = struct();
    snapshot.x = ekf.x;
    snapshot.P = ekf.P;
    snapshot.updated = ekf.last_updated;
    snapshot.num_sats = ekf.last_num_sats;
    snapshot.innovation = ekf.last_innovation;
    if isempty(ekf.last_innovation)
        snapshot.innovation_rms = NaN;
    else
        snapshot.innovation_rms = sqrt(mean(ekf.last_innovation .^ 2));
    end
    snapshot.delta_pos_norm = NaN;
end
