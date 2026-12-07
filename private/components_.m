function [k, lab_r, lab_c] = components_(A)
% COMPONENTS_ Connected components of the bipartite graph of the exact
% nonzeros of A (row i and column j joined if A_ij ~= 0) that have rows,
% numbered by their first row; a zero row or a zero column has the label 0.
NZ = A ~= 0;
lab_r = zeros(size(A, 1), 1);
lab_c = zeros(size(A, 2), 1);
k = 0;
for i = 1:size(A, 1)
    if lab_r(i) || ~any(NZ(i, :)), continue; end
    k = k + 1;
    lab_r(i) = k;
    qr_ = i;
    while ~isempty(qr_)                                % rows -> columns -> rows
        nc = any(NZ(qr_, :), 1).' & (lab_c == 0);
        if ~any(nc), break; end
        lab_c(nc) = k;
        nr = any(NZ(:, nc), 2) & (lab_r == 0);
        lab_r(nr) = k;
        qr_ = ix_(nr);
    end
end
end
