function [y, nOvf] = quantize(x, I, F, rnd, ovf)
% Emulates a signed fixed-point number with 1 sign bit, I integer bits and F fractional bits
% (word length W = 1 + I + F, range [-2^I, 2^I - 2^-F], step 2^-F).  Values stay in double
% precision, so results are exact as long as W is well below 53 bits.
%   rnd : 'nearest' (default, ties round up) or 'floor' (plain truncation of the bits)
%   ovf : 'saturate' (default) or 'wrap' (two's complement wrap-around)
% Complex input is quantized separately in real and imaginary parts.
% nOvf counts the values that were outside the range before saturation or wrapping.
if nargin < 4, rnd = 'nearest'; end
if nargin < 5, ovf = 'saturate'; end
if ~isreal(x)
    [yr, n1] = quantize(real(x), I, F, rnd, ovf);
    [yi, n2] = quantize(imag(x), I, F, rnd, ovf);
    y = complex(yr, yi);  nOvf = n1 + n2;  return;
end
step = 2^-F;  lo = -2^I;  hi = 2^I - step;
switch rnd
    case 'nearest', q = floor(x/step + 0.5) * step;
    case 'floor',   q = floor(x/step) * step;
    otherwise, error('quantize: unknown rounding mode %s', rnd);
end
bad = (q < lo) | (q > hi);
nOvf = sum(bad(:));
switch ovf
    case 'saturate', y = min(max(q, lo), hi);
    case 'wrap',     y = lo + mod(q - lo, 2^(I+1));
    otherwise, error('quantize: unknown overflow mode %s', ovf);
end
end
