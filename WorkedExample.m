%Worked Example of Passive contour-length measurements
load('6N80_10_split_pyfit.mat', 'results');
F = sort(results.mu{1,1}(:));
N = 177;  % illustrative construct length; assuming Full-length CaE
Fu = F(1); % illustrative unfolded reference;
N_folded = arrayfun(@(Fi) DO_forceToAA(Fu, Fi, N), F);
N_unfolded = N - N_folded;
Lc_unfolded = 0.36 .* N_unfolded;
T = table(F, Lc_unfolded, N_unfolded, N_folded, ...
    'VariableNames', {'Force_pN', 'ContourLength_nm', ...
    'UnfoldedResidues', 'FoldedResidues'});
disp(T);
