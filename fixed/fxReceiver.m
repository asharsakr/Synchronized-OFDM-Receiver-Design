function [bits, out] = fxReceiver(r, p, useAgc)
% useAgc (default true): set false to bypass the AGC, for comparison tests.
% Receiver with a fixed-point front end: 10-bit input, 12-bit products, CORDIC (12, 16).
% The CFO correction (NCO) and the back end are still floating point.
W = 10;  Wp = 12;  K = 12;  Wa = 16;
bits = [];
if nargin < 3, useAgc = true; end
if useAgc, r = agc(r, p); end            % level control before detection
x = fxQuant(r(:), W, W-3);
[found, dSTF] = fxDetect(x, p, W, Wp);
out = struct('found', found);
if ~found, return; end
n = (0:numel(x)-1).';

P = fxCorr(x, dSTF+32, 96, p.Nshort, W, Wp);
cfoC = p.fs/(2*pi*p.Nshort) * fxAngle(P, K, Wa);
rxc = x .* exp(-1j*2*pi*cfoC*n/p.fs);

dLTF = ltfTiming(rxc, p, [dSTF, dSTF+400]);
P = fxCorr(rxc, dLTF, p.Nfft, p.Nfft, W, Wp);
cfoF = p.fs/(2*pi*p.Nfft) * fxAngle(P, K, Wa);
rxf = rxc .* exp(-1j*2*pi*cfoF*n/p.fs);

[bits, out] = backEnd(rxf, p, struct('dLTF', dLTF));
out.found = true;  out.cfoHz = cfoC + cfoF;
end
