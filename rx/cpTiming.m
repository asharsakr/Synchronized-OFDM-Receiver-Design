function [dSym, shift, info] = cpTiming(r, dLTF, p, opts)
% CP-based OFDM symbol timing.  Refines the FFT window position using the correlation
% between each cyclic prefix and the end of its symbol:
%     P_CP(d) = sum_{n=0}^{15} r[d+n+64] conj(r[d+n]).
% The normalized magnitude is averaged over all data symbols and traced over offsets
% delta around the nominal CP start dLTF+128.  With a channel of tau taps the metric is a
% trapezoid of width 16 whose centre lies (tau-1)/2 after the true CP start.  The valid
% FFT window starts (ISI-free) are s+tau-1 ... s+16, so start = centre + 8 is the middle.
% Weak late echoes barely move the centre, so the window is then moved opts.bias samples
% later (default 3) but never later than shift = -2: long weak echoes stay out of the window,
% and a timing error of up to 2 samples cannot reach into the next symbol.
%   dSym  : first FFT sample of every data symbol (column, numSymbols entries)
%   shift : FFT window offset relative to the nominal start dLTF+144 (negative = earlier);
%           pass the same shift to estimateChannel so the LTF uses the same window.
if nargin < 4, opts = struct(); end
if ~isfield(opts,'bias'), opts.bias = 3; end
r = r(:);  N = p.numSymbols;  Dmax = 40;
deltas = (-Dmax:Dmax).';
M = zeros(numel(deltas),1);  cnt = 0;
for m = 1:N
    cpStart = dLTF + 2*p.Nfft + p.Nsym*(m-1);
    d = cpStart + deltas;
    if d(1) < 1 || d(end) + p.Ncp - 1 + p.Nfft > numel(r), continue; end
    I  = d + (0:p.Ncp-1);                          % (81 x 16) sample indices
    a  = r(I);  b = r(I + p.Nfft);
    P  = sum(b .* conj(a), 2);
    E  = 0.5*(sum(abs(a).^2,2) + sum(abs(b).^2,2));
    M  = M + abs(P) ./ (E + eps);
    cnt = cnt + 1;
end
assert(cnt > 0, 'cpTiming: no complete symbol inside the signal');
M = M / cnt;

noiseFloor = median(M);
[pk, ipk]  = max(M);
thr = noiseFloor + 0.5*(pk - noiseFloor);          % half height above the floor
i1 = ipk;  while i1 > 1 && M(i1-1) >= thr, i1 = i1 - 1; end
i2 = ipk;  while i2 < numel(M) && M(i2+1) >= thr, i2 = i2 + 1; end
if i1 > 1,          xl = deltas(i1-1) + (thr - M(i1-1)) / (M(i1) - M(i1-1)); else, xl = deltas(1);   end
if i2 < numel(M),   xr = deltas(i2+1) - (thr - M(i2+1)) / (M(i2) - M(i2+1)); else, xr = deltas(end); end
center = (xl + xr)/2;                              % = (true CP start - nominal) + (tau-1)/2

off   = round(center + p.Ncp/2);                   % middle of the ISI-free range, relative to the nominal CP start
shift = min(off - p.Ncp + opts.bias, -2);          % bias towards the end of the CP, see above
off   = shift + p.Ncp;
dSym  = dLTF + 2*p.Nfft + off + p.Nsym*(0:N-1).';

info.deltas = deltas;  info.metric = M;  info.threshold = thr;
info.center = center;  info.width = xr - xl;  info.peak = pk;  info.floor = noiseFloor;
end
