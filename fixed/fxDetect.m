function [found, dSTF] = fxDetect(r, p, W, Wp)
% Fixed-point version of detectPacket (L = 32, run = 32, N = 16).
%   W    input word length, range +-4            (default 10, F = 7)
%   Wp   word length of the products, range +-64 (default 14, Fp = 7)
% Accumulators keep full precision: Wp + 5 bits for 32 terms.
% No divider: M > thr is tested as |P|^2 > thr*E1*E2 with thr = 13/32 (about 0.4).
if nargin < 3, W = 10; end
if nargin < 4, Wp = 14; end
L = 32;  run = 32;  thr = 13/32;  N = p.Nshort;  Fp = Wp - 7;
x = fxQuant(r(:), W, W-3);
a = x(1:end-N);  b = x(1+N:end);
w = ones(L,1);
P  = filter(w, 1, fxQuant(b .* conj(a), Wp, Fp));        P  = P(L:end);
E1 = filter(w, 1, fxQuant(abs(a).^2, Wp, Fp));           E1 = E1(L:end);
E2 = filter(w, 1, fxQuant(abs(b).^2, Wp, Fp));           E2 = E2(L:end);
above = (real(P).^2 + imag(P).^2) > thr * (E1 .* E2);    % false when the energy is zero
count = filter(ones(run,1), 1, double(above));
i = find(count >= run, 1);
found = ~isempty(i);
dSTF = [];
if found, dSTF = i - run + 1; end
end
