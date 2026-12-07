function [k, br, bc] = blocks_(A, Z, b, lb, ub)
% BLOCKS_ The connected blocks of A*Z to be solved apart: the connected
% components of the exact nonzeros of A*Z (no threshold) that have rows and
% columns (its zero rows and zero columns belong to no block). The scale of
% a block is the largest term of its rows, |b_i| + (|A|*|c|)_i, c = clip(0,
% lb, ub) (the smallest feasible size of each unknown). The model is split
% if the scales of two blocks differ by more than 1e6 (a block of scale 0
% next to any other); otherwise, as for one block or a non-diagonal Z, it
% is solved whole (k = 0), so that a model of similar blocks gives the
% results of one solve. Returns k (0 if not split) and the block of each
% row and column.
k = 0; br = []; bc = [];
if isempty(A) || ~isequal(Z, diag(diag(Z))), return; end
A_z = A .* (diag(Z) > 0.5).';                          % (a 0/1 mask)
[k, br, bc] = components_(A_z);
if k < 2, k = 0; return; end
t = abs(b) + abs(A_z) * abs(min(max(zeros(size(A, 2), 1), lb), ub));
sc = zeros(k, 1);
for i = 1:size(A, 1)
    if br(i), sc(br(i)) = max(sc(br(i)), t(i)); end
end
if max(sc) <= 1e6 * max(min(sc), realmin), k = 0; end
end
