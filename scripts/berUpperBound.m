function ub = berUpperBound(nBits, nErrors, conf)
% One-sided upper confidence bound on the BER (Poisson approximation, valid for small BER).
% With zero errors this is -ln(1-conf)/nBits, about 3/nBits at 95 %.
% Coded errors come in bursts, so treat the bound as approximate.
if nargin < 3, conf = 0.95; end
ub = gammaincinv(conf, nErrors + 1) / nBits;
end
