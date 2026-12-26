function [bits, out] = backEndFixed(r, p, opts)
% Fixed-point version of backEnd: chains ltfTimingFixed, cpTimingFixed,
% estimateChannelFixed and recoverDataFixed on a signal that is already CFO-corrected.
% Mirrors backEnd's interface so it can be swapped in wherever backEnd is used.
%   opts.dLTF    force the LTF start (oracle timing); omit to use ltfTimingFixed
%   opts.shift   force the FFT window shift; omit to use cpTimingFixed
%   opts.method  'zf' | 'mmse' (passed to recoverDataFixed)
%   opts.cfg     word-length/rounding/overflow struct shared by estimateChannelFixed and
%                recoverDataFixed (same field names as those two; see their files). Fields
%                either function does not use are ignored, so one cfg can serve both, as in
%                sweep_backend_fixed.m.
%   opts.cpCfg   word-length struct for cpTimingFixed (its own, separate field names)
%   opts.ltfCfg  word-length struct for ltfTimingFixed (its own, separate field names)
% out matches backEnd's fields (dLTF, shift, dSym, H, noiseVar, eq) plus out.nOvf (total
% overflow count across every fixed block) and out.nOvfStages (ltf/cp/channel/recovery).
if nargin < 3, opts = struct(); end
if ~isfield(opts,'cfg'),    opts.cfg    = struct(); end
if ~isfield(opts,'cpCfg'),  opts.cpCfg  = struct(); end
if ~isfield(opts,'ltfCfg'), opts.ltfCfg = struct(); end

if isfield(opts,'dLTF')
    dLTF = opts.dLTF;  ltfOvf = 0;
else
    [dLTF, ltfInfo] = ltfTimingFixed(r, p, opts.ltfCfg);
    ltfOvf = ltfInfo.nOvf;
end

if isfield(opts,'shift')
    shift = opts.shift;
    dSym = dLTF + 2*p.Nfft + p.Ncp + shift + p.Nsym*(0:p.numSymbols-1).';
    cpOvf = 0;
else
    [dSym, shift, cpInfo] = cpTimingFixed(r, dLTF, p, opts.cpCfg);
    cpOvf = cpInfo.nOvf;
end

[H, nv, hInfo] = estimateChannelFixed(r, dLTF, p, shift, opts.cfg);
ro = struct('method', 'zf', 'noiseVar', nv);
if isfield(opts,'method'), ro.method = opts.method; end
[bits, d] = recoverDataFixed(r, dSym, H, p, ro, opts.cfg);

out.dLTF = dLTF;  out.shift = shift;  out.dSym = dSym;  out.H = H;  out.noiseVar = nv;
out.eq = d.eq;
out.nOvfStages = struct('ltf', ltfOvf, 'cp', cpOvf, 'channel', hInfo.nOvf, 'recovery', d.nOvf);
out.nOvf = ltfOvf + cpOvf + hInfo.nOvf + d.nOvf;
end
