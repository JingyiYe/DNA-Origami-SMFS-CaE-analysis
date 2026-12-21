%Force Extension Curve fitting of DNA origami dimer only tether
%Load FEC data (i.e.:OD_N71_FEC.mat)
%Choose force extension curve to evaluate (i.e: f1,e1)
fec_f= f1;
fec_e= e1;

%Substracting base-line at low-force
F_base = median(fec_f(fec_e < 630));
F_corr = fec_f - F_base;

%Fitting FEC of DNA origami dimer with known contour length in nm (600)
%using an extensible rigid-rod model (or single-segment extensible freely
%jointed chain approximation)
[fitRes, gof, p] = fit_DNAorigami_FEC(F_corr, fec_e, 600, [1.5, 18], false);

%%
function [fitResult, gof, params] = fit_DNAorigami_FEC(F, x, L, F_range, fitF0, S_bounds, blockSize)
% FIT_DNAORIGAMI_FEC Fit optical tweezers force-extension curve of a DNA origami handle.
%
%   [fitResult, gof, params] = fit_DNAorigami_FEC(F, x, L, F_range, fitF0, S_bounds, blockSize)
%
% Model:
%   x(F) = x0 + ((F - F0) * L) / S - kBT / (F - F0) + sqrt((kBT / (F - F0))^2 + L^2)
%
% Inputs:
%   F         - Experimental force vector (pN)
%   x         - Experimental extension vector (nm)
%   L         - (Optional) Known contour length in nm (default: 600)
%   F_range   - (Optional) [Fmin, Fmax] force window in pN, or scalar Fmin (default: [1.5, Inf])
%   fitF0     - (Optional) Logical flag to include a bounded force offset F0 in [-0.5, 0.5] pN (default: false)
%   S_bounds  - (Optional) [S_min, S_max] bounds for stretch modulus in pN (default: [100, 20000])
%   blockSize - (Optional) Non-overlapping block-averaging window N (default: 1, no averaging)
%
% Outputs:
%   fitResult - MATLAB cfit object
%   gof       - Goodness-of-fit structure (R^2, RMSE, etc.)
%   params    - Struct containing S (pN), x0 (nm), F0 (pN), their 95% CIs, R2, and RMSE

    % --- Handle optional inputs ---
    if nargin < 3 || isempty(L),         L         = 600;         end
    if nargin < 4 || isempty(F_range),   F_range   = [1.5, Inf];  end
    if nargin < 5 || isempty(fitF0),     fitF0     = false;       end
    if nargin < 6 || isempty(S_bounds),  S_bounds  = [100, 20000]; end
    if nargin < 7 || isempty(blockSize), blockSize = 1;           end

    if isscalar(F_range)
        Fmin = F_range;
        Fmax = Inf;
    else
        Fmin = F_range(1);
        Fmax = F_range(2);
    end

    S_min = S_bounds(1);
    S_max = S_bounds(2);
    if S_min <= 0 || S_min >= S_max
        error('S_bounds must be [S_min, S_max] with 0 < S_min < S_max.');
    end

    % --- Prepare vectors and optional non-overlapping block averaging ---
    F = F(:);
    x = x(:);
    if numel(F) ~= numel(x)
        error('F and x must have the same number of elements.');
    end

    if blockSize > 1
        nBlocks = floor(numel(F) / blockSize);
        if nBlocks < 5
            error('blockSize (%d) is too large for data length (%d).', blockSize, numel(F));
        end
        F_work = mean(reshape(F(1:nBlocks*blockSize), blockSize, nBlocks), 1)';
        x_work = mean(reshape(x(1:nBlocks*blockSize), blockSize, nBlocks), 1)';
    else
        F_work = F;
        x_work = x;
    end

    % --- Filter to valid force window ---
    valid = isfinite(F_work) & isfinite(x_work) & (F_work >= Fmin) & (F_work <= Fmax);
    F_fit = F_work(valid);
    x_fit = x_work(valid);

    if numel(F_fit) < 4
        error('Not enough valid data points in force range [%.2f, %.2f] pN.', Fmin, Fmax);
    end

    % Thermal energy at 298 K (pN*nm)
    kBT = 4.114;

    % Initial guess for S guaranteed to lie strictly inside [S_min, S_max]
    if 1500 > S_min && 1500 < S_max
        S0 = 1500;
    elseif isfinite(S_max)
        S0 = 0.5 * (S_min + S_max);
    else
        S0 = max(1500, S_min * 1.5);
    end

    % --- Define model and run nonlinear least-squares fit ---
    if fitF0
        % Cap F0 to a physical residual-drift range while keeping (F - F0) > 0
        F0_lower = -0.5;
        F0_upper = min(0.5, min(F_fit) - 0.05);
        if F0_lower >= F0_upper
            error('min(F_fit) = %.2f pN is too small to bound F0 safely. Increase Fmin.', min(F_fit));
        end
        F00 = min(max(0, F0_lower + 0.05), F0_upper - 0.05);

        F_med = median(F_fit) - F00;
        x_ideal_med = (F_med * L) / S0 - (kBT / F_med) + sqrt((kBT / F_med)^2 + L^2);
        x00 = median(x_fit) - x_ideal_med;

        modelExpr = 'x0 + ((F - F0) * L) / S - (kBT ./ (F - F0)) + sqrt((kBT ./ (F - F0)).^2 + L^2)';
        ft = fittype(modelExpr, ...
            'independent', 'F', ...
            'coefficients', {'F0', 'S', 'x0'}, ...
            'problem', {'L', 'kBT'});

        opts = fitoptions('Method', 'NonlinearLeastSquares', ...
            'Robust',     'Bisquare', ...
            'StartPoint', [F00,      S0,    x00], ...
            'Lower',      [F0_lower, S_min, -Inf], ...
            'Upper',      [F0_upper, S_max,  Inf]);

        [fitResult, gof] = fit(F_fit, x_fit, ft, opts, 'problem', {L, kBT});

        ci = confint(fitResult, 0.95);
        params.F0    = fitResult.F0;
        params.F0_CI = ci(:, 1)';
        params.S     = fitResult.S;
        params.S_CI  = ci(:, 2)';
        params.x0    = fitResult.x0;
        params.x0_CI = ci(:, 3)';
    else
        F_med = median(F_fit);
        x_ideal_med = (F_med * L) / S0 - (kBT / F_med) + sqrt((kBT / F_med)^2 + L^2);
        x00 = median(x_fit) - x_ideal_med;

        modelExpr = 'x0 + (F * L) / S - (kBT ./ F) + sqrt((kBT ./ F).^2 + L^2)';
        ft = fittype(modelExpr, ...
            'independent', 'F', ...
            'coefficients', {'S', 'x0'}, ...
            'problem', {'L', 'kBT'});

        opts = fitoptions('Method', 'NonlinearLeastSquares', ...
            'Robust',     'Bisquare', ...
            'StartPoint', [S0,    x00], ...
            'Lower',      [S_min, -Inf], ...
            'Upper',      [S_max,  Inf]);

        [fitResult, gof] = fit(F_fit, x_fit, ft, opts, 'problem', {L, kBT});

        ci = confint(fitResult, 0.95);
        params.F0    = 0;
        params.F0_CI = [0, 0];
        params.S     = fitResult.S;
        params.S_CI  = ci(:, 1)';
        params.x0    = fitResult.x0;
        params.x0_CI = ci(:, 2)';
    end

    params.R2   = gof.rsquare;
    params.RMSE = gof.rmse;

    % --- Warn if any bounded parameter pinned against its limit ---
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

    % Extrapolate downward to just above F0 (safe against division by zero)
    F_low_start = max(params.F0 + 0.05, 0.1);
    if F_low_start < min(F_fit)
        F_extrap = linspace(F_low_start, min(F_fit), 200);
        x_extrap = feval(fitResult, F_extrap);
        % Clip to data x-range so the asymptote doesn't stretch the x-axis
        inView = x_extrap >= min(x_work);
        F_extrap = F_extrap(inView);
        x_extrap = x_extrap(inView);
    else
        F_extrap = [];
        x_extrap = [];
    end

    figure('Color', 'w');
    hold on; box on;
    if any(~valid)
        plot(x_work(~valid), F_work(~valid), '.', 'Color', [0.82 0.82 0.82], ...
            'DisplayName', 'Excluded data');
    end
    plot(x_fit, F_fit, '.', 'Color', [0.45 0.45 0.45], 'DisplayName', 'Fitted data');

    %if fitF0
    %    fitLabel = sprintf('Fit: S = %.0f pN, x_0 = %.1f nm, F_0 = %.2f pN (R^2 = %.4f)', ...
    %        params.S, params.x0, params.F0, gof.rsquare);
    %else
    %    fitLabel = sprintf('Fit: S = %.0f pN, x_0 = %.1f nm (R^2 = %.4f)', ...
    %        params.S, params.x0, params.F0, gof.rsquare);
    %end
    
    if fitF0
        fitLabel = sprintf('Fit: S = %.0f pN, x_0 = %.1f nm, F_0 = %.2f pN (R^2 = %.4f)', ...
            params.S, params.x0, params.F0, gof.rsquare);
    else
        fitLabel = sprintf('Fit: S = %.0f pN, x_0 = %.1f nm (R^2 = %.4f)', ...
            params.S, params.x0, gof.rsquare);
    end
    
    
    plot(x_plot, F_plot, 'r-', 'LineWidth', 1.8, 'DisplayName', fitLabel);

    if ~isempty(F_extrap)
        plot(x_extrap, F_extrap, 'r--', 'LineWidth', 1.5, ...
            'DisplayName', 'Low-force extrapolation');
    end

    xlabel('Extension (nm)');
    ylabel('Force (pN)');
    legend('Location', 'southoutside');
    ylim([-2, 20])
    hold off;
    
end