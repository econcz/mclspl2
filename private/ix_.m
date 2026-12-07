function i = ix_(v)
% IX_ Indices of the nonzero entries of v as a column (find() of a scalar
% or a row returns a row, e.g. 1 x 0 for a scalar false).
i = reshape(find(v), [], 1);
end
