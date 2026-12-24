function out = convEncode(bits, rate)
% Rate 1/2 convolutional encoder, K = 7, g0 = 133 (octal), g1 = 171 (octal)
% (Clause 17.3.5.5). Output order is A0 B0 A1 B1 ... Starts from the all-zero state.
% rate: '1/2' (default) or '3/4' (puncturing, used only to check against Annex G).
if nargin < 2, rate = '1/2'; end
bits = double(bits(:));
g0 = [1 0 1 1 0 1 1];      % 133 octal, first tap acts on the current input bit
g1 = [1 1 1 1 0 0 1];      % 171 octal
A = mod(filter(g0, 1, bits), 2);
B = mod(filter(g1, 1, bits), 2);
out = reshape([A.'; B.'], [], 1);
if strcmp(rate, '3/4')
    keep = repmat(logical([1 1 1 0 0 1]'), numel(out)/6, 1);   % drop B1 and A2 of each 3 inputs
    out = out(keep);
end
end
