%Force Extension Curve fitting using of dsDNA only tether
%Load FEC data (i.e.:dsDNA_N41_FEC.mat)
%Choose force extension curve to evaluate (i.e: f1,e1)
fec_f= f1;
fec_e= e1;

%Block averaging to reduce noise 
N = 5;  % 5-point nonoverlapping block averaging
nBlocks = floor(numel(fec_f) / N);
f_avg = mean(reshape(fec_f(1:nBlocks*N), N, nBlocks), 1)';
e_avg = mean(reshape(fec_e(1:nBlocks*N), N, nBlocks), 1)';

%Fitting FEC of dsDNA with known contour length in nm (1.8 kb ~ 612 nm)
%using an Odijk eWLC
[fitB, gofB, pB] = fit_dsDNA_eWLC(f_avg, e_avg, 612, [1.5, 18], true, [35, 65], [800, 1600]);

%%
function [fitResult, gof, params] = fit_dsDNA_eWLC(F, x, Lc, F_range, fitF0, Lp_bounds, S_bounds)
% FIT_DSDNA_EWLC Fit optical tweezers force-extension curve of dsDNA using the Odijk eWLC model.
%
%   [fitResult, gof, params] = fit_dsDNA_eWLC(F, x, Lc, F_range, fitF0, Lp_bounds, S_bounds)
%
% Inputs:
%   F         - Experimental force vector (pN)
%   x         - Experimental extension vector (nm)
%   Lc        - (Optional) Known contour length in nm (default: 680 nm for 2 kb dsDNA)
%   F_range   - (Optional) [Fmin, Fmax] force window in pN (default: [1.5, 45])
%   fitF0     - (Optional) Logical flag to include a bounded force offset F0 (default: false)
%   Lp_bounds - (Optional) [Lp_min, Lp_max] bounds in nm (default: [10, 100])
%   S_bounds  - (Optional) [S_min, S_max] bounds in pN (default: [100, 5000])
%
% Outputs:
%   fitResult - MATLAB cfit object
%   gof       - Goodness-of-fit structure (R^2, RMSE, etc.)
%   params    - Struct containing Lp (nm), S (pN), x0 (nm), F0 (pN), and 95% CIs

    if nargin < 3 || isempty(Lc),        Lc        = 680;        end
    if nargin < 4 || isempty(F_range),   F_range   = [1.5, 45];  end
    if nargin < 5 || isempty(fitF0),     fitF0     = false;      end
    if nargin < 6 || isempty(Lp_bounds), Lp_bounds = [10, 100];  end
    if nargin < 7 || isempty(S_bounds),  S_bounds  = [100, 5000]; end

    Lp_min = Lp_bounds(1); Lp_max = Lp_bounds(2);
    S_min  = S_bounds(1);  S_max  = S_bounds(2);

    if Lp_min <= 0 || Lp_min >= Lp_max
        error('Lp_bounds must be [Lp_min, Lp_max] with 0 < Lp_min < Lp_max.');
    end
    if S_min <= 0 || S_min >= S_max
        error('S_bounds must be [S_min, S_max] with 0 < S_min < S_max.');
    end

    Fmin = F_range(1);
    Fmax = F_range(2);

    % Ensure column vectors and filter to valid force window
    F = F(:);
    x = x(:);
    valid = isfinite(F) & isfinite(x) & (F >= Fmin) & (F <= Fmax);
    F_fit = F(valid);
    x_fit = x(valid);

    if numel(F_fit) < 5
        error('Not enough valid data points in force range [%.2f, %.2f] pN.', Fmin, Fmax);
    end

    % Thermal energy at 298 K (pN*nm)
    kBT = 4.114;

    % Initial guesses guaranteed to sit strictly inside [min, max]
    if 50 > Lp_min && 50 < Lp_max
        Lp0 = 50;
    elseif isfinite(Lp_max)
        Lp0 = 0.5 * (Lp_min + Lp_max);
    else
        Lp0 = max(50, Lp_min * 1.5);
    end

    if 1100 > S_min && 1100 < S_max
        S0 = 1100;
    elseif isfinite(S_max)
        S0 = 0.5 * (S_min + S_max);
    else
        S0 = max(1100, S_min * 1.5);
    end

    F_med = median(F_fit);
    x_ideal_med = Lc * (1 - 0.5 * sqrt(kBT / (F_med * Lp0)) + F_med / S0);
    x00 = median(x_fit) - x_ideal_med;

    if fitF0
        modelExpr = 'x0 + Lc * (1 - 0.5 * sqrt(kBT ./ ((F - F0) * Lp)) + (F - F0) / S)';
        ft = fittype(modelExpr, ...
            'independent', 'F', ...
            'coefficients', {'F0', 'Lp', 'S', 'x0'}, ...
            'problem', {'Lc', 'kBT'});

        F0_lower = -0.5;
        F0_upper = min(0.5, min(F_fit) - 0.05);
        if F0_lower >= F0_upper
            error('min(F_fit) is too small to bound F0 safely. Increase Fmin.');
        end
        F00 = min(max(0, F0_lower + 0.05), F0_upper - 0.05);

        opts = fitoptions('Method', 'NonlinearLeastSquares', ...
            'StartPoint', [F00,      Lp0,    S0,    x00], ...
            'Lower',      [F0_lower, Lp_min, S_min, -Inf], ...
            'Upper',      [F0_upper, Lp_max, S_max,  Inf]);

        [fitResult, gof] = fit(F_fit, x_fit, ft, opts, 'problem', {Lc, kBT});

        ci = confint(fitResult, 0.95);
        params.F0    = fitResult.F0;
        params.F0_CI = ci(:, 1)';
        params.Lp    = fitResult.Lp;
        params.Lp_CI = ci(:, 2)';
        params.S     = fitResult.S;
        params.S_CI  = ci(:, 3)';
        params.x0    = fitResult.x0;
        params.x0_CI = ci(:, 4)';
    else
        modelExpr = 'x0 + Lc * (1 - 0.5 * sqrt(kBT ./ (F * Lp)) + F / S)';
        ft = fittype(modelExpr, ...
            'independent', 'F', ...
            'coefficients', {'Lp', 'S', 'x0'}, ...
            'problem', {'Lc', 'kBT'});

        opts = fitoptions('Method', 'NonlinearLeastSquares', ...
            'StartPoint', [Lp0,    S0,    x00], ...
            'Lower',      [Lp_min, S_min, -Inf], ...
            'Upper',      [Lp_max, S_max,  Inf]);

        [fitResult, gof] = fit(F_fit, x_fit, ft, opts, 'problem', {Lc, kBT});

        ci = confint(fitResult, 0.95);
        params.F0    = 0;
        params.F0_CI = [0, 0];
        params.Lp    = fitResult.Lp;
        params.Lp_CI = ci(:, 1)';
        params.S     = fitResult.S;
        params.S_CI  = ci(:, 2)';
        params.x0    = fitResult.x0;
        params.x0_CI = ci(:, 3)';
    end

    % Warn if any bounded parameter pinned against its limit
    tolLp = 1e-3 * max(1, abs(params.Lp));
    if abs(params.Lp - Lp_min) < tolLp || (isfinite(Lp_max) && abs(params.Lp - Lp_max) < tolLp)
        warning('Fitted Lp (%.2f nm) hit a boundary of [%.1f, %.1f] nm.', params.Lp, Lp_min, Lp_max);
    end
    tolS = 1e-3 * max(1, abs(params.S));
    if abs(params.S - S_min) < tolS || (isfinite(S_max) && abs(params.S - S_max) < tolS)
        warning('Fitted S (%.1f pN) hit a boundary of [%.1f, %.1f] pN.', params.S, S_min, S_max);
    end
    if fitF0
        tolF0 = 1e-3;
        if abs(params.F0 - F0_lower) < tolF0 || abs(params.F0 - F0_upper) < tolF0
            warning('Fitted F0 (%.3f pN) hit a boundary of [%.2f, %.2f] pN.', params.F0, F0_lower, F0_upper);
        end
    end
    
    % --- Plot all data, fitted curve (solid), and low-force extrapolation (dashed) ---
    F_plot = linspace(min(F_fit), max(F_fit), 300);
    x_plot = feval(fitResult, F_plot);

    % Extrapolate downward to just above F0 (keeps (F - F0) > 0 inside sqrt)
    F_low_start = max(params.F0 + 0.05, 0.1);
    if F_low_start < min(F_fit)
        F_extrap = linspace(F_low_start, min(F_fit), 200);
        x_extrap = feval(fitResult, F_extrap);
        % Clip to data x-range so the low-force asymptote doesn't stretch the x-axis
        inView = x_extrap >= min(x);
        F_extrap = F_extrap(inView);
        x_extrap = x_extrap(inView);
    else
        F_extrap = [];
        x_extrap = [];
    end

    figure('Color', 'w');
    hold on; box on;
    if any(~valid)
        plot(x(~valid), F(~valid), '.', 'Color', [0.82 0.82 0.82], ...
            'DisplayName', 'Excluded data');
    end
    plot(x_fit, F_fit, '.', 'Color', [0.45 0.45 0.45], 'DisplayName', 'Fitted data');

    if fitF0
        fitLabel = sprintf('eWLC fit: L_p = %.1f nm, S = %.0f pN, x_0 = %.1f nm, F_0 = %.2f pN (R^2 = %.4f)', ...
            params.Lp, params.S, params.x0, params.F0, gof.rsquare);
    else
        fitLabel = sprintf('eWLC fit: L_p = %.1f nm, S = %.0f pN, x_0 = %.1f nm (R^2 = %.4f)', ...
            params.Lp, params.S, params.x0, gof.rsquare);
    end

    plot(x_plot, F_plot, 'r-', 'LineWidth', 1.8, 'DisplayName', fitLabel);

    if ~isempty(F_extrap)
        plot(x_extrap, F_extrap, 'r--', 'LineWidth', 1.5, ...
            'DisplayName', 'Low-force extrapolation');
    end

    xlabel('Extension (nm)');
    ylabel('Force (pN)');
    legend('Location', 'southoutside');
    ylim([-2, 20]);
    hold off;
end
