function [dLTF, info] = ltfTiming(r, p, range)
% LTF packet timing: cross-correlate with the known 64-sample LTF symbol and use the
% two peaks, 64 samples apart.  Returns dLTF = first sample of the first 64-sample LTF
% symbol (1-based).  Optional range = [dmin dmax] restricts the search.
%   info.metric   |c(d)| + |c(d+64)|
%   info.quality  peak / median of the metric (low values mean no clear packet)
r = r(:);
X = zeros(p.Nfft,1);  X(p.toBin(-26:26)) = p.L;
ref = ifft(X) * p.scale;                          % known time-domain LTF symbol (64 samples)

y = filter(conj(flipud(ref)), 1, r);              % y(m) = sum_n conj(ref(n+1)) r(m-63+n)
c = y(p.Nfft:end);                                % c(d) = sum_n r(d+n) conj(ref(n+1)),  d = 1..N-63
metric = abs(c(1:end-p.Nfft)) + abs(c(1+p.Nfft:end));   % d = 1..N-127

lo = 1;  hi = numel(metric);
if nargin >= 3 && ~isempty(range)
    lo = max(lo, range(1));  hi = min(hi, range(2));
end
[pk, i] = max(metric(lo:hi));
dLTF = lo + i - 1;
info.metric  = metric;
info.quality = pk / (median(metric(lo:hi)) + eps);
info.peak    = pk;
end
