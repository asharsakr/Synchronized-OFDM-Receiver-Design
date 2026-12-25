function [dSym, shift, info] = cpTimingFixed(r, dLTF, p, cfg)
% Fixed-point version of cpTiming.  Quantized pieces:
%   received samples  : s(inI).(inF)     (default s3.4)
%   CP correlation P  : s(pI).(pF)       (default s7.8), re-quantized after each of the 16 additions
%   window energy E   : s(eI).(eF)       (default s8.8), same
%   per-symbol metric : s(1).(divF)      (default s1.8), |P| / (E/2), or |P| alone if cfg.norm = 'none'
%   sum over symbols  : s(sumI).(sumF)   (default s7.10)
% The half-height search that follows is a short, low-rate decision step and stays in double.
% cfg.metric 'l1' uses |Re|+|Im| for |P| (default); 'abs' uses the exact magnitude.
d = struct('inI',3,'inF',4, 'pI',7,'pF',8, 'eI',8,'eF',8, 'divF',8, 'sumI',7,'sumF',10, ...
           'rnd','nearest', 'accRnd','floor', 'ovf','saturate', 'metric','l1', 'norm','divide', 'bias',3);
if nargin < 4, cfg = struct(); end
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(cfg, f{i}), cfg.(f{i}) = d.(f{i}); end, end
r = r(:);  N = p.numSymbols;  Dmax = 40;  deltas = (-Dmax:Dmax).';  nd = numel(deltas);
rq = quantize(r, cfg.inI, cfg.inF, cfg.rnd, 'saturate');

% Positions of all (symbol, offset) pairs at once; skip symbols that do not fit in the signal
cpStart = dLTF + 2*p.Nfft + p.Nsym*((1:N).'-1);
okSym = (cpStart + deltas(1) >= 1) & (cpStart + deltas(end) + p.Ncp - 1 + p.Nfft <= numel(r));
cpStart = cpStart(okSym);  cnt = numel(cpStart);
assert(cnt > 0, 'cpTimingFixed: no complete symbol inside the signal');
D = reshape((cpStart + deltas.').', [], 1);          % cnt*nd positions, offsets vary fastest

accP = zeros(numel(D),1);  accE = zeros(numel(D),1);  nOvf = 0;
for n = 0:p.Ncp-1
    a = rq(D + n);  b = rq(D + n + p.Nfft);
    [accP, k1] = quantize(accP + b .* conj(a), cfg.pI, cfg.pF, cfg.accRnd, cfg.ovf);
    [accE, k2] = quantize(accE + abs(a).^2 + abs(b).^2, cfg.eI, cfg.eF, cfg.accRnd, cfg.ovf);
    nOvf = nOvf + k1 + k2;
end
switch cfg.metric
    case 'l1',  Pm = abs(real(accP)) + abs(imag(accP));
    case 'abs', Pm = abs(accP);
    otherwise, error('cpTimingFixed: unknown metric');
end
if strcmp(cfg.norm, 'divide')
    q = zeros(size(Pm));  nz = accE > 0;
    q(nz) = 2 * Pm(nz) ./ accE(nz);                  % = |P| / (E/2)
    [q, k3] = quantize(q, 1, cfg.divF, cfg.rnd, 'saturate');  nOvf = nOvf + k3;
else
    q = Pm;
end
q = reshape(q, nd, cnt);
Msum = zeros(nd,1);
for m = 1:cnt
    [Msum, k4] = quantize(Msum + q(:,m), cfg.sumI, cfg.sumF, cfg.accRnd, cfg.ovf);  nOvf = nOvf + k4;
end
M = Msum / cnt;

% Half-height centre search (same as cpTiming)
noiseFloor = median(M);  [pk, ipk] = max(M);
thr = noiseFloor + 0.5*(pk - noiseFloor);
i1 = ipk;  while i1 > 1 && M(i1-1) >= thr, i1 = i1 - 1; end
i2 = ipk;  while i2 < nd && M(i2+1) >= thr, i2 = i2 + 1; end
if i1 > 1,  xl = deltas(i1-1) + (thr - M(i1-1)) / (M(i1) - M(i1-1)); else, xl = deltas(1);   end
if i2 < nd, xr = deltas(i2+1) - (thr - M(i2+1)) / (M(i2) - M(i2+1)); else, xr = deltas(end); end
center = (xl + xr)/2;
off   = round(center + p.Ncp/2);
shift = min(off - p.Ncp + cfg.bias, -2);
off   = shift + p.Ncp;
dSym  = dLTF + 2*p.Nfft + off + p.Nsym*(0:N-1).';
info.deltas = deltas;  info.metric = M;  info.center = center;  info.peak = pk;
info.nOvf = nOvf;  info.cfg = cfg;
end
