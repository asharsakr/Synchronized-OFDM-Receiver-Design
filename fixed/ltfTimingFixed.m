function [dLTF, info] = ltfTimingFixed(r, p, cfg)
% Fixed-point version of ltfTiming.  Same algorithm, with finite word lengths:
%   received samples  : s(inI).(inF)    (default s3.8,  12 bits)
%   LTF reference     : s(refI).(refF)  (default s1.8,  10 bits)
%   accumulator       : s(accI).(accF)  (default s7.16, 24 bits), saturates after every addition
%   metric            : 'l1' = |Re| + |Im| (no square root, default) or 'abs'
% cfg fields not given take the defaults above.  The correlation sums 64 products, as in
% ltfTiming, but the accumulator is re-quantized after every addition.
d = struct('inI',3,'inF',8, 'refI',1,'refF',8, 'accI',7,'accF',16, ...
           'rnd','nearest', 'accRnd','floor', 'ovf','saturate', 'metric','l1');
if nargin < 3, cfg = struct(); end
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(cfg, f{i}), cfg.(f{i}) = d.(f{i}); end, end
r = r(:);  Nr = numel(r);  L = p.Nfft;

X = zeros(L,1);  X(p.toBin(-26:26)) = p.L;
ref = ifft(X) * p.scale;
rq   = quantize(r,   cfg.inI,  cfg.inF,  cfg.rnd, 'saturate');
refq = quantize(ref, cfg.refI, cfg.refF, cfg.rnd, 'saturate');

nd = Nr - L + 1;                                    % number of positions d = 1..nd
acc = zeros(nd,1);  nOvf = 0;
for n = 0:L-1
    prod = rq(1+n : nd+n) * conj(refq(n+1));        % exact product of two fixed-point numbers
    [acc, k] = quantize(acc + prod, cfg.accI, cfg.accF, cfg.accRnd, cfg.ovf);
    nOvf = nOvf + k;
end
switch cfg.metric
    case 'l1',  m = abs(real(acc)) + abs(imag(acc));
    case 'abs', m = abs(acc);
    otherwise, error('ltfTimingFixed: unknown metric');
end
metric = m(1:end-L) + m(1+L:end);
[pk, dLTF] = max(metric);
info.metric = metric;  info.peak = pk;  info.nOvf = nOvf;  info.cfg = cfg;
info.quality = pk / (median(metric) + eps);
end
