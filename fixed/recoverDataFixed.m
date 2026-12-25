function [bits, diag] = recoverDataFixed(r, dSym, H, p, opts, cfg)
% Fixed-point equalization and data recovery using the floating-point decoder.
% Division results and soft metrics are quantized, with saturating arithmetic
% by default. Exact-zero channel bins are erased rather than divided by zero.
if nargin < 5 || isempty(opts), opts = struct(); end
if nargin < 6, cfg = struct(); end
if ~isfield(opts,'method'), opts.method = 'zf'; end
if ~isfield(opts,'pilots'), opts.pilots = true; end
if ~isfield(opts,'noiseVar'), opts.noiseVar = 0; end
d = struct('inI',3,'inF',8,'fftI',4,'fftF',8,'hI',3,'hF',8, ...
           'eqI',5,'eqF',6,'llrI',4,'llrF',8, ...
           'rnd','nearest','ovf','saturate');
f = fieldnames(d);
for k = 1:numel(f)
    if ~isfield(cfg, f{k}), cfg.(f{k}) = d.(f{k}); end
end

r = r(:);
dSym = dSym(:);
assert(numel(H) == p.Nfft, 'recoverDataFixed: H must contain one entry per FFT bin');
assert(numel(dSym) == p.numSymbols, ...
       'recoverDataFixed: dSym must contain one FFT-window start per data symbol');
assert(all(dSym >= 1) && all(dSym == floor(dSym)), ...
       'recoverDataFixed: dSym must contain positive integer sample indices');

nd = numel(p.dataSc);
binD = p.toBin(p.dataSc);
binP = p.toBin(p.pilotSc);
[rq, nOvf] = quantize(r, cfg.inI, cfg.inF, cfg.rnd, cfg.ovf);
ovfStages = struct('input',nOvf,'channel',0,'fft',0,'dataEqualizer',0, ...
                   'pilotEqualizer',0,'pilotCorrection',0,'softMetrics',0);
[Hq, n] = quantize(H(:), cfg.hI, cfg.hF, cfg.rnd, cfg.ovf);
nOvf = nOvf + n;
ovfStages.channel = n;
Hd = Hq(binD);
Hp = Hq(binP);
llr = zeros(p.Ncbps, p.numSymbols);
eq = zeros(nd, p.numSymbols);
phase = zeros(1, p.numSymbols);
zeroDataBins = 0;

pad = max(0, max(dSym) + p.Nfft - 1 - numel(rq));
rp = [rq; zeros(pad,1)];
for m = 1:p.numSymbols
    Y = fft(rp(dSym(m) + (0:p.Nfft-1))) / p.scale;
    [Y, n] = quantize(Y, cfg.fftI, cfg.fftF, cfg.rnd, cfg.ovf);
    nOvf = nOvf + n;
    ovfStages.fft = ovfStages.fft + n;

    switch opts.method
        case 'zf'
            denD = Hd;
            denP = Hp;
            numD = Y(binD);
            numP = Y(binP);
        case 'mmse'
            denD = abs(Hd).^2 + opts.noiseVar;
            denP = abs(Hp).^2 + opts.noiseVar;
            numD = conj(Hd) .* Y(binD);
            numP = conj(Hp) .* Y(binP);
        otherwise
            error('recoverDataFixed: unknown method %s', opts.method);
    end

    Xd = zeros(nd,1);
    validD = abs(denD) > 0;
    zeroDataBins = zeroDataBins + sum(abs(Hd) == 0);
    Xd(validD) = numD(validD) ./ denD(validD);
    [Xd, n] = quantize(Xd, cfg.eqI, cfg.eqF, cfg.rnd, cfg.ovf);
    nOvf = nOvf + n;
    ovfStages.dataEqualizer = ovfStages.dataEqualizer + n;

    Xp = zeros(numel(binP),1);
    validP = abs(denP) > 0;
    Xp(validP) = numP(validP) ./ denP(validP);
    [Xp, n] = quantize(Xp, cfg.eqI, cfg.eqF, cfg.rnd, cfg.ovf);
    nOvf = nOvf + n;
    ovfStages.pilotEqualizer = ovfStages.pilotEqualizer + n;

    if opts.pilots
        z = Xp .* (p.pilotVal(:) * p.pilotPolarity(m+1));
        pilotWeight = abs(Hp).^2;
        if any(validP)
            phase(m) = angle(sum(z(validP) .* pilotWeight(validP)));
        end
        Xd = Xd * exp(-1j*phase(m));
        [Xd, n] = quantize(Xd, cfg.eqI, cfg.eqF, cfg.rnd, cfg.ovf);
        nOvf = nOvf + n;
        ovfStages.pilotCorrection = ovfStages.pilotCorrection + n;
    end
    eq(:,m) = Xd;

    w = abs(Hd).^2;
    li = real(Xd) .* w;
    lq = imag(Xd) .* w;
    soft = deinterleaveBits(reshape([li.'; lq.'], [], 1), p.Ncbps, p.Nbpsc);
    [llr(:,m), n] = quantize(soft, cfg.llrI, cfg.llrF, cfg.rnd, cfg.ovf);
    nOvf = nOvf + n;
    ovfStages.softMetrics = ovfStages.softMetrics + n;
end

dec = viterbiDecode(llr(:));
dec = scrambleBits(dec, p.scramblerInit);
bits = dec(p.serviceBits + (1:8*p.psduBytes));
diag.eq = eq;
diag.pilotPhase = phase;
diag.nOvf = nOvf;
diag.nOvfStages = ovfStages;
diag.zeroDataBins = zeroDataBins;
end
