function r = tempChannel(tx, p, c)
% TEMPORARY test channel for Student B. Student A's channel.m replaces it.
% c fields (all optional):
%   delay   leading noise-only samples before the packet   (default 0)
%   tail    trailing noise-only samples                    (default 200)
%   taps    channel impulse response, first tap at delay 0 (default 1)
%   cfoHz   carrier frequency offset, r[n] = s[n] exp(j 2 pi cfo n / fs)  (default 0)
%   snrDb   SNR = mean packet power after the channel / noise variance     (default Inf)
if nargin < 3, c = struct(); end
c = setDefault(c, 'delay', 0);  c = setDefault(c, 'tail', 200);
c = setDefault(c, 'taps', 1);   c = setDefault(c, 'cfoHz', 0);  c = setDefault(c, 'snrDb', Inf);

s = filter(c.taps(:), 1, tx(:));                 % multipath; the echoes spill past the packet end
s = [s; zeros(max(numel(c.taps)-1, 0), 1)];      % keep the tail of the last symbol
sigPower = mean(abs(s(1:numel(tx))).^2);
r = [zeros(c.delay,1); s; zeros(c.tail,1)];
n = (0:numel(r)-1).';
r = r .* exp(1j*2*pi*c.cfoHz*n/p.fs);
if isfinite(c.snrDb)
    sigma2 = sigPower / 10^(c.snrDb/10);
    r = r + sqrt(sigma2/2) * (randn(size(r)) + 1j*randn(size(r)));
end
end

function c = setDefault(c, name, val)
if ~isfield(c, name), c.(name) = val; end
end
