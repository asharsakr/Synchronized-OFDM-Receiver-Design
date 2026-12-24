function [found, dSTF, M, P] = detectPacket(r, p, opts)
% STF packet detection from the delayed autocorrelation (N = 16).
%   opts.L    correlation window length        (default 32)
%   opts.thr  threshold on M(d)                (default 0.4)
%   opts.run  consecutive samples above thr    (default 32)
%   dSTF      first sample of the plateau (1-based, approximate start), [] if none
%   M, P      metric and correlation for every d (P is used by coarseCFO)
if nargin < 3, opts = struct(); end
if ~isfield(opts,'L'),   opts.L = 32;   end
if ~isfield(opts,'thr'), opts.thr = 0.4; end
if ~isfield(opts,'run'), opts.run = 32; end
r = r(:);  N = p.Nshort;  L = opts.L;
assert(numel(r) >= N + L, 'detectPacket: signal too short');

a = r(1:end-N);  b = r(1+N:end);
w = ones(L,1);
P  = filter(w, 1, b .* conj(a));   P  = P(L:end);
E1 = filter(w, 1, abs(a).^2);      E1 = E1(L:end);
E2 = filter(w, 1, abs(b).^2);      E2 = E2(L:end);

den = E1 .* E2;
M = zeros(size(P));
valid = den > (L*1e-8)^2;                 % very low energy: metric stays 0
M(valid) = abs(P(valid)).^2 ./ den(valid);

count = filter(ones(opts.run,1), 1, double(M > opts.thr));
i = find(count >= opts.run, 1);
found = ~isempty(i);
dSTF = [];
if found, dSTF = i - opts.run + 1; end
end
