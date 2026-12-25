function [y, phaseCycles, info] = ncoFixed(x, cfoHz, p, cfg)
% Apply a fixed-point NCO correction to complex samples.
% cfoHz is the estimated offset; the oscillator uses the opposite rotation.
% Phase is accumulated in turns and wraps at one cycle.
if nargin < 4, cfg = struct(); end
d = struct('phaseBits',16,'phase0',0, ...
           'inI',3,'inF',12,'oscI',1,'oscF',14,'outI',3,'outF',12, ...
           'rnd','nearest','ovf','saturate');
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(cfg, f{k}), cfg.(f{k}) = d.(f{k}); end
end
assert(isnumeric(cfoHz) && isreal(cfoHz) && isscalar(cfoHz) && isfinite(cfoHz), ...
       'ncoFixed: cfoHz must be a finite real scalar');
assert(isfield(p,'fs') && isscalar(p.fs) && isfinite(p.fs) && p.fs > 0, ...
       'ncoFixed: p.fs must be a positive finite scalar');
assert(isscalar(cfg.phaseBits) && cfg.phaseBits >= 2 && ...
       cfg.phaseBits <= 32 && cfg.phaseBits == floor(cfg.phaseBits), ...
       'ncoFixed: phaseBits must be an integer from 2 through 32');
assert(isscalar(cfg.phase0) && isfinite(cfg.phase0), ...
       'ncoFixed: phase0 must be a finite scalar in turns');

x = x(:);
scale = 2^cfg.phaseBits;
switch cfg.rnd
    case 'nearest'
        q = @(v) floor(v + 0.5);
    case 'floor'
        q = @(v) floor(v);
    otherwise
        error('ncoFixed: unknown rounding mode %s', cfg.rnd);
end
phase0Index = mod(q(mod(cfg.phase0,1) * scale), scale);
phaseStepIndex = mod(q(mod(-cfoHz / p.fs,1) * scale), scale);
phaseIndex = mod(phase0Index + (0:numel(x)-1).' * phaseStepIndex, scale);
phaseCycles = phaseIndex / scale;

nOvf = 0;
[xq, n] = quantize(x, cfg.inI, cfg.inF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;
[oscillator, n] = quantize(exp(1j*2*pi*phaseCycles), ...
    cfg.oscI, cfg.oscF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;
[y, n] = quantize(xq .* oscillator, cfg.outI, cfg.outF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;

info.phaseIncrementCycles = phaseStepIndex / scale;
info.nOvf = nOvf;
info.cfg = cfg;
end
