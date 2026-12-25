function [H, noiseVar, info] = estimateChannelFixed(r, dLTF, p, shift, cfg)
% Fixed-point LTF channel estimate. FFT outputs, the averaged estimate, and
% input samples are quantized; division by the known +/-1 LTF is exact.
if nargin < 4, shift = 0; end
if nargin < 5, cfg = struct(); end
d = struct('inI',3,'inF',8,'fftI',4,'fftF',8,'hI',3,'hF',8, ...
           'noiseI',8,'noiseF',8,'rnd','nearest','ovf','saturate');
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(cfg, f{k}), cfg.(f{k}) = d.(f{k}); end
end

r = r(:);
i1 = dLTF + shift + (0:p.Nfft-1).';
assert(i1(1) >= 1 && i1(end) + p.Nfft <= numel(r), ...
       'estimateChannelFixed: LTF window outside the signal');
used = p.toBin([-26:-1, 1:26]);
Lf = zeros(p.Nfft,1);
Lf(p.toBin(-26:26)) = p.L(:);

nOvf = 0;
[rq, n] = quantize(r, cfg.inI, cfg.inF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;
Y1 = fft(rq(i1)) / p.scale;
Y2 = fft(rq(i1 + p.Nfft)) / p.scale;
[Y1, n] = quantize(Y1, cfg.fftI, cfg.fftF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;
[Y2, n] = quantize(Y2, cfg.fftI, cfg.fftF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;

H = zeros(p.Nfft,1);
H(used) = 0.5 * (Y1(used) + Y2(used)) ./ Lf(used);
[H(used), n] = quantize(H(used), cfg.hI, cfg.hF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;
noiseVar = mean(abs(Y1(used) - Y2(used)).^2) / 2;
[noiseVar, n] = quantize(noiseVar, cfg.noiseI, cfg.noiseF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;

info.nOvf = nOvf;
info.cfg = cfg;
end
