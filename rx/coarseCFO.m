function [rxc, cfoC] = coarseCFO(rx, dSTF, p, opts)
% Coarse CFO estimate from the STF (16-sample repetition) and compensation.
%   dSTF       approximate packet start from detectPacket (1-based)
%   opts.skip  samples skipped after dSTF   (default 32)
%   opts.len   number of correlation pairs  (default 96)
%   cfoC       estimate in Hz, unambiguous within +/- fs/32 = 625 kHz
if nargin < 4, opts = struct(); end
if ~isfield(opts,'skip'), opts.skip = 32; end
if ~isfield(opts,'len'),  opts.len  = 96; end
rx = rx(:);  N = p.Nshort;

i = (dSTF + opts.skip + (0:opts.len-1)).';
assert(i(1) >= 1 && i(end) + N <= numel(rx), 'coarseCFO: window outside signal');
P = sum(rx(i+N) .* conj(rx(i)));
cfoC = p.fs/(2*pi*N) * angle(P);

n = (0:numel(rx)-1).';
rxc = rx .* exp(-1j*2*pi*cfoC*n/p.fs);
end
