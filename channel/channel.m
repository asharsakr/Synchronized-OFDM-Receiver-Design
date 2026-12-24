function r = channel(tx, p, c)
% Channel model: multipath, timing delay, CFO and AWGN.
%   c fields (all optional):
%     delay  noise-only samples before the packet        (default 0)
%     tail   noise-only samples after the packet         (default 200)
%     taps   impulse response, first tap at delay 0      (default 1)
%     cfoHz  r[n] = s[n] exp(j 2 pi cfoHz n / fs)        (default 0)
%     snrDb  mean packet power / noise variance, in dB   (default Inf)
if nargin < 3, c = struct(); end
d = struct('delay', 0, 'tail', 200, 'taps', 1, 'cfoHz', 0, 'snrDb', Inf);
f = fieldnames(d);
for i = 1:numel(f)
    if ~isfield(c, f{i}), c.(f{i}) = d.(f{i}); end
end

s = conv(tx(:), c.taps(:));                 % multipath, including the echo tail
sigPower = mean(abs(s(1:numel(tx))).^2);
r = [zeros(c.delay,1); s; zeros(c.tail,1)];
n = (0:numel(r)-1).';
r = r .* exp(1j*2*pi*c.cfoHz*n/p.fs);
if isfinite(c.snrDb)
    sigma2 = sigPower / 10^(c.snrDb/10);
    r = r + sqrt(sigma2/2) * (randn(size(r)) + 1j*randn(size(r)));
end
end
