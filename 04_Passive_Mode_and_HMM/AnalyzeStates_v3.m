%% 1. Parameters and Data Loading
clear; clc;

fs = 2500;              % Sampling frequency (Hz)
dt_ms = 1000 / fs;      % Sampling interval in ms (0.4 ms at 2.5 kHz)

colorlist = {'#A43E52', '#387FB9', '#4eaf49', '#ebb21f', '#ff7f00'};

[dfile, dpath] = uigetfile('D:/Data-origami/102416-wt origami dimer/*_pyfit.mat', ...
    'Select a pyfit.mat file');
if isequal(dfile, 0)
    return; % User cancelled
end

load(fullfile(dpath, dfile), 'results');

time  = results.data{1,1}.Time;
force = results.data{1,1}.Y_force;
mu    = results.mu{1,1};
traj  = results.trajectory{1,1};

% Convert 0-indexed Python states to 1-indexed MATLAB states
if min(traj) == 0
    traj = traj + 1;
end

nstates = length(mu);
steptrajectory = mu(traj); % Vectorized replacement for the loop

%% 2. Plot Color-Coded Trajectory and State-Resolved Force Distributions
figure('Color', 'w', 'Position', [360, 449, 560, 169]);

ax1 = subplot(1, 5, 1:4);
hold(ax1, 'on');
box(ax1, 'on');

ax2 = subplot(1, 5, 5);
hold(ax2, 'on');
box(ax2, 'on');

for k = 1:nstates
    idx = (traj == k);
    if any(idx)
        % Scatter points by assigned state
        scatter(ax1, time(idx), force(idx), 10, ...
            'MarkerFaceColor', colorlist{k}, ...
            'MarkerEdgeColor', colorlist{k}, ...
            'MarkerFaceAlpha', 0.5, ...
            'MarkerEdgeAlpha', 0.5);

        % State-resolved force histogram
        [counts, edges] = histcounts(force(idx), 20);
        centers = edges(1:end-1) + diff(edges)/2;
        plot(ax2, counts, centers, 'Color', colorlist{k}, 'LineWidth', 1);
    end
end

% Plot Viterbi-decoded step trajectory once on top
plot(ax1, time, steptrajectory, 'k', 'LineWidth', 1);

xlabel(ax1, 'Time (s)');
ylabel(ax1, 'Force (pN)');

set(ax2, 'YTickLabel', [], 'XTickLabel', [], 'XScale', 'log');
set(ax2, 'Position', [0.7513, 0.11, 0.1374, 0.815]);
linkaxes([ax1, ax2], 'y');
ylim(ax2, [3, 7.5]);

%% 3. Extract Dwell Times
AllDwells = cell(1, nstates);
for k = 1:nstates
    AllDwells{k} = CC_GetDwells(traj, k);
end

%% 4. Plot Survival Probabilities (1 - CDF) and Single-Exponential Fits
figure('Color', 'w', 'Position', [360, 325, 363, 292]);
hold on;
box on;

expModel = fittype('exp(-c*x)', 'independent', 'x', 'coefficients', 'c');
legendEntries = {};
plotHandles   = [];

for k = 1:nstates
    dwells = AllDwells{k};
    if size(dwells, 1) < 2   % Skip states with 0 or 1 dwell event
        continue;
    end

    % Duration in ms (use +1 so a single-point dwell = 1 sample = 0.4 ms)
    timedwells = (dwells(:, 2) - dwells(:, 1) + 1) * dt_ms;

    [f, x] = ecdf(timedwells);
    survival = 1 - f;

    % Fit 1 - CDF to exp(-c*t) using 1/mean as initial rate guess
    c0 = 1 / mean(timedwells);
    exp1fit = fit(x, survival, expModel, 'StartPoint', c0);
    tau_ms = 1 / exp1fit.c;

    % Plot empirical survival curve and exponential fit
    hData = stairs(x, survival, 'Color', colorlist{k}, 'LineWidth', 1.2);
    tFit = linspace(0, max(x), 200);
    plot(tFit, feval(exp1fit, tFit), '--', 'Color', colorlist{k}, 'LineWidth', 1);

    plotHandles(end+1)   = hData; 
    legendEntries{end+1} = sprintf('State %d (\\tau = %.1f ms)', k, tau_ms); 
end

xlabel('Time (ms)');
ylabel('1 - CDF');
if ~isempty(plotHandles)
    legend(plotHandles, legendEntries, 'Location', 'northeast');
end

%% Helper Function
function dwells = CC_GetDwells(traj, statenumber)
    state = find(traj == statenumber);
    notstate = find(traj ~= statenumber);
    dwells = [];

    if isempty(state)
        return;
    end

    pre  = state(1);
    last = state(end);
    m = 1;

    while ~isempty(pre)
        post = notstate(notstate > pre);
        if isempty(post)
            post = last;
        else
            post = post(1) - 1;
        end
        dwells(m, :) = [pre, post]; 
        m = m + 1;

        pre = state(state > post);
        if ~isempty(pre)
            pre = pre(1);
        end
    end
end