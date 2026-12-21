function [aa_folded, dLc_folded] = DO_forceToAA(unfolded, folded, aa, kTraps, S_DO, L_DO, nHandles, nTagAA)
% DO_FORCETOAA Convert passive-mode forces to folded amino acids and contour length.
%
%   [aa_folded, dLc_folded] = DO_forceToAA(unfolded, folded, aa, kTraps, S_DO, L_DO, nHandles, nTagAA)
%
% Uses the fully unfolded state at force `unfolded` (pN) as the reference at
% constant trap-center separation to compute the number of folded amino acids
% (`aa_folded`) and folded contour length (`dLc_folded`, nm) at force `folded` (pN).
%
% Inputs:
%   unfolded - Mean force of the unfolded reference state (pN)
%   folded   - Mean force of the folded or intermediate state (pN)
%   aa       - Number of amino acids in the protein construct (excluding N-tag)
%              Examples: WT CaE = 177, N-dom = 90, C-dom = 87, EF123 = 134
%   kTraps   - (Optional) [k1, k2] trap stiffnesses in pN/nm (default: [0.26, 0.26])
%   S_DO     - (Optional) Fitted DNA origami handle stretch modulus in pN (default: 1500)
%   L_DO     - (Optional) Single dimeric origami handle contour length in nm (default: 600)
%   nHandles - (Optional) Number of identical origami handles in series (default: 2)
%   nTagAA   - (Optional) Unstructured N-terminal tag/linker length in aa (default: 35)
%
% Outputs:
%   aa_folded  - Estimated number of folded amino acids
%   dLc_folded - Corresponding folded contour length (nm)

    % --- Default parameters ---
    if nargin < 4 || isempty(kTraps),   kTraps   = [0.26, 0.26]; end
    if nargin < 5 || isempty(S_DO),     S_DO     = 1500;         end
    if nargin < 6 || isempty(L_DO),     L_DO     = 600;          end
    if nargin < 7 || isempty(nHandles), nHandles = 2;            end
    if nargin < 8 || isempty(nTagAA),   nTagAA   = 35;           end

    if isscalar(kTraps)
        k1 = kTraps; k2 = kTraps;
    else
        k1 = kTraps(1); k2 = kTraps(2);
    end

    % --- Physical constants and polypeptide WLC parameters ---
    kBT  = 4.114;   % Thermal energy at 298 K (pN*nm)
    Ppp  = 0.65;    % Polypeptide persistence length (nm)
    Spp  = inf;     % Inextensible polypeptide WLC
    clpp = 0.36;    % Polypeptide contour length per residue (nm/aa)

    % Extensible rigid-rod model for nHandles identical dimeric DNA origami handles in series
    x_DO = @(F) nHandles .* ( (F .* L_DO) ./ S_DO - (kBT ./ F) + sqrt((kBT ./ F).^2 + L_DO.^2) );

    % --- Reference (unfolded) state ---
    total_aa = aa + nTagAA;
    z_u = real(XWLCContour(unfolded, Ppp, Spp));
    z_f = real(XWLCContour(folded,   Ppp, Spp));

    H_u    = x_DO(unfolded);
    H_f    = x_DO(folded);
    trap_u = unfolded .* (1/k1 + 1/k2);
    trap_f = folded   .* (1/k1 + 1/k2);

    pp_u      = clpp .* total_aa .* z_u;  % Unfolded protein + 35-aa N-terminal tag
    tag_ext_f = clpp .* nTagAA   .* z_f;  % 35-aa N-terminal tag remains unstructured

    % Constant trap-center separation (bead radii cancel identically between states):
    %   H_u + trap_u + pp_u = H_f + trap_f + tag_ext_f + pp_protein_f
    % (Assuming negligible end-to-end distance of the folded portion)
    pp_protein_f = (H_u - H_f) + (trap_u - trap_f) + pp_u - tag_ext_f;

    % Convert remaining unfolded protein extension at F_folded to contour length and aa
    CL_unfolded = pp_protein_f ./ z_f;
    aa_unfolded = CL_unfolded ./ clpp;

    aa_folded  = aa - aa_unfolded;
    dLc_folded = aa_folded .* clpp;
end