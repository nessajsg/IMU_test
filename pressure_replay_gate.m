function accepted = pressure_replay_gate(time_s, pressure, recorded_release_s, window_s)
%PRESSURE_REPLAY_GATE Mark pressure samples that pass the C++ replay gate.
%   ACCEPTED = PRESSURE_REPLAY_GATE(TIME_S, PRESSURE) uses a trailing 1.2 s
%   window and returns a logical mask with the same shape as TIME_S.
%   Pass a recorded release time as the third argument to exclude readings
%   at and after that time. Pass [] to test the pressure trend alone.
%   TIME_S is in seconds. PRESSURE can be positive raw counts or pressure
%   in Pa. Supply rows in replay order, with the same sampling as the Pico.

if nargin < 3
    recorded_release_s = [];
end
if nargin < 4 || isempty(window_s)
    window_s = 1.2;
end

validateattributes(time_s, {'numeric'}, {'real', 'vector'}, mfilename, 'time_s');
validateattributes(pressure, {'numeric'}, {'real', 'vector', 'numel', numel(time_s)}, ...
    mfilename, 'pressure');
validateattributes(window_s, {'numeric'}, {'real', 'scalar', 'finite', 'positive'}, ...
    mfilename, 'window_s');
if ~isempty(recorded_release_s)
    validateattributes(recorded_release_s, {'numeric'}, ...
        {'real', 'scalar', 'finite', 'nonnegative'}, mfilename, 'recorded_release_s');
end

accepted = false(size(time_s));
time_s = double(time_s(:));
pressure = double(pressure(:));
window_s = double(window_s);
time_tolerance_s = 1e-9;
window_indices = zeros(0, 1);

for k = 1:numel(time_s)
    now_s = time_s(k);
    if ~isfinite(now_s) || now_s < 0
        continue
    end
    % The release marker is processed before pressure at the same time.
    if ~isempty(recorded_release_s) && now_s >= recorded_release_s
        break
    end
    if ~isfinite(pressure(k)) || pressure(k) <= 0
        continue
    end
    if ~isempty(window_indices) && now_s <= time_s(window_indices(end))
        continue
    end

    % Keep valid readings in history even when they fail the trend test.
    window_indices = window_indices(now_s - time_s(window_indices) <= window_s + time_tolerance_s);
    window_indices(end+1, 1) = k;
    if numel(window_indices) > 32
        window_indices(1) = [];
    end

    count = numel(window_indices);
    span_s = now_s - time_s(window_indices(1));
    if count < 5 || span_s + time_tolerance_s < 0.8 * window_s
        continue
    end

    t = time_s(window_indices) - now_s;
    p = pressure(window_indices) - pressure(k);
    time_sum = sum(t);
    pressure_sum = sum(p);
    inverse_count = 1 / count;
    time_squared = sum(t .* t) - time_sum * time_sum * inverse_count;
    time_pressure = sum(t .* p) - time_sum * pressure_sum * inverse_count;
    if time_squared <= 0 || time_pressure <= 0
        continue
    end

    slope = time_pressure / time_squared;
    pressure_squared = sum(p .* p) - pressure_sum * pressure_sum * inverse_count;
    residual_variance = max(0, pressure_squared - slope * time_pressure) * inverse_count;
    fitted_rise = slope * span_s;
    accepted(k) = fitted_rise * fitted_rise >= 9 * residual_variance;
end
end
