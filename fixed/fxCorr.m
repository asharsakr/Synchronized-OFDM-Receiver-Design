function P = fxCorr(r, start, len, lag, W, Wp)
% Fixed-point delayed correlation, P = sum of r(i+lag)*conj(r(i)), i = start ... start+len-1.
%   W    input word length, range +-4
%   Wp   product word length, range +-64
% The accumulator keeps full precision: Wp + ceil(log2(len)) bits.
i = start + (0:len-1).';
a = fxQuant(r(i), W, W-3);
b = fxQuant(r(i+lag), W, W-3);
P = sum(fxQuant(b .* conj(a), Wp, Wp-7));
end
