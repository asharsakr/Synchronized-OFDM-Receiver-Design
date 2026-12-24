function [y, nSat] = fxQuant(x, W, F)
% Signed fixed-point quantizer: W bits in total, F fraction bits.
% Rounds to nearest (ties away from zero) and saturates. I and Q are handled separately.
%   range  [-2^(W-1-F), 2^(W-1-F) - 2^-F],  step 2^-F
%   nSat   number of I or Q values that saturated
hi = 2^(W-1) - 1;  lo = -2^(W-1);
vr = round(real(x) * 2^F);
vi = round(imag(x) * 2^F);
nSat = sum(vr(:) > hi | vr(:) < lo) + sum(vi(:) > hi | vi(:) < lo);
y = min(max(vr, lo), hi) / 2^F;
if ~isreal(x), y = complex(y, min(max(vi, lo), hi) / 2^F); end
end
