function [bits, out] = backEnd(r, p, opts)
% Timing, channel estimation and data recovery on a signal that is already
% CFO-corrected.  Used while Student A's front end is not ready; later it receives rxf.
%   opts.dLTF   force the LTF start (oracle timing); omit to use ltfTiming
%   opts.shift  force the FFT window shift; omit to use cpTiming
%   opts.method 'zf' | 'mmse'
if nargin < 3, opts = struct(); end
if isfield(opts,'dLTF'), dLTF = opts.dLTF; else, dLTF = ltfTiming(r, p); end
if isfield(opts,'shift')
    shift = opts.shift;
    dSym = dLTF + 2*p.Nfft + p.Ncp + shift + p.Nsym*(0:p.numSymbols-1).';
else
    [dSym, shift] = cpTiming(r, dLTF, p);
end
[H, nv] = estimateChannel(r, dLTF, p, shift);
ro = struct('method', 'zf', 'noiseVar', nv);
if isfield(opts,'method'), ro.method = opts.method; end
[bits, d] = recoverData(r, dSym, H, p, ro);
out.dLTF = dLTF;  out.shift = shift;  out.dSym = dSym;  out.H = H;  out.noiseVar = nv;  out.eq = d.eq;
end
