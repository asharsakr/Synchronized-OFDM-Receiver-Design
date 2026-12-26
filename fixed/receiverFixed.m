function [bits, out] = receiverFixed(r, p, opts)
% Fully fixed-point receiver. This is the Day-4 "combine the fixed-point parts" chain:
% fxReceiver's fixed front end (detection, coarse CFO, fine CFO -- Student A) feeding
% backEndFixed (LTF/CP timing, channel estimate, equalizer -- Student B), instead of
% fxReceiver's floating ltfTiming + backEnd. The CFO de-rotation itself also uses the
% fixed-point NCO (ncoFixed, s3.12 in / s1.14 oscillator / s3.12 out by default), which
% fxReceiver does not: fxReceiver's own comment says it "rotates in floating point." Per
% the work division, the NCO is Student B's block, so it is wired in here rather than in
% fxReceiver.m, which is left untouched. AGC stays floating, as in fxReceiver.
%   opts.W, opts.Wp, opts.K, opts.Wa   front-end word lengths (default 10, 12, 12, 16,
%                                      matching fxReceiver's hard-coded values)
%   opts.ncoCfg  word-length/rounding struct for ncoFixed (its own field names; default
%                struct(), i.e. ncoFixed's own defaults: 16-bit phase, s3.12/s1.14/s3.12)
%   opts.ltfCfg, opts.cpCfg, opts.cfg, opts.method   passed straight through to
%                                      backEndFixed (see that file)
% out matches fxReceiver's fields (found, cfoHz) plus backEndFixed's (dLTF, shift, H, eq,
% nOvf, nOvfStages); out.nOvfStages gains an 'nco' field (both NCO calls combined), and
% out.nOvf is the sum of every stage including the NCO and the LTF-timing stage run
% inside backEndFixed.
if nargin < 3, opts = struct(); end
d = struct('W',10, 'Wp',12, 'K',12, 'Wa',16, 'method','zf', ...
           'cfg',struct(), 'cpCfg',struct(), 'ltfCfg',struct(), 'ncoCfg',struct());
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(opts, f{i}), opts.(f{i}) = d.(f{i}); end, end
W = opts.W;  Wp = opts.Wp;  K = opts.K;  Wa = opts.Wa;

bits = [];
r = agc(r, p);                          % level control before detection (floating, as in fxReceiver)
x = fxQuant(r(:), W, W-3);
[found, dSTF] = fxDetect(x, p, W, Wp);
out = struct('found', found, 'nOvf', 0, ...
             'nOvfStages', struct('nco',0,'ltf',0,'cp',0,'channel',0,'recovery',0));
if ~found, return; end

P = fxCorr(x, dSTF+32, 96, p.Nshort, W, Wp);
cfoC = p.fs/(2*pi*p.Nshort) * fxAngle(P, K, Wa);
[rxc, ~, ncoInfoC] = ncoFixed(x, cfoC, p, opts.ncoCfg);

beOpts = struct('method', opts.method, 'cfg', opts.cfg, 'cpCfg', opts.cpCfg, 'ltfCfg', opts.ltfCfg);
[dLTF, ltfInfo] = ltfTimingFixed(rxc, p, beOpts.ltfCfg);
P = fxCorr(rxc, dLTF, p.Nfft, p.Nfft, W, Wp);
cfoF = p.fs/(2*pi*p.Nfft) * fxAngle(P, K, Wa);
[rxf, ~, ncoInfoF] = ncoFixed(rxc, cfoF, p, opts.ncoCfg);

beOpts.dLTF = dLTF;                     % LTF timing already found above; backEndFixed reuses it
[bits, beOut] = backEndFixed(rxf, p, beOpts);

ncoOvf = ncoInfoC.nOvf + ncoInfoF.nOvf;
out.found  = true;
out.cfoHz  = cfoC + cfoF;
out.dLTF   = beOut.dLTF;   out.shift = beOut.shift;  out.dSym = beOut.dSym;
out.H      = beOut.H;      out.eq    = beOut.eq;
out.nOvfStages = beOut.nOvfStages;
out.nOvfStages.nco = ncoOvf;
out.nOvfStages.ltf = out.nOvfStages.ltf + ltfInfo.nOvf;
out.nOvf = beOut.nOvf + ltfInfo.nOvf + ncoOvf;
end