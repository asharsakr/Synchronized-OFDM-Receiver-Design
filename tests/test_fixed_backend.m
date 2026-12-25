function test_fixed_backend()
% Focused tests for the fixed-point channel estimator and equalizer.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), ...
        fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();  rng(17);
bits = randi([0 1], 8*p.psduBytes, 1);
[tx, txInfo] = transmitter(bits, p);
taps = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
used = p.toBin([-26:-1, 1:26]);
used = used(:);
Htrue = fft(taps(:), p.Nfft);

ideal = struct('inF',32,'fftF',32,'hF',32,'eqF',32,'llrF',24, ...
               'noiseF',24,'fftI',8,'hI',4,'eqI',4,'llrI',8);
r = tempChannel(tx, p, struct('delay',20,'taps',taps));
dLTF = 20 + txInfo.ltfStart;
[Hf, nv, hi] = estimateChannelFixed(r, dLTF, p, 0, ideal);
check('ideal fixed estimator matches the tap-response on used bins', ...
      max(abs(Hf(used) - Htrue(used))) < 1e-8);
check('noise-free LTF difference gives zero noise estimate', nv == 0);
check('ideal clean estimate has no overflows', hi.nOvf == 0);

shift = -5;
[Hshift, ~] = estimateChannelFixed(r, dLTF, p, shift, ideal);
subcarriers = [-26:-1, 1:26];
HshiftExpected = Htrue(used) .* exp(1j*2*pi*subcarriers(:)*shift/p.Nfft);
check('shifted LTF estimate includes the expected subcarrier phase slope', ...
      max(abs(Hshift(used) - HshiftExpected)) < 1e-8);

[bf, di] = recoverDataFixed(r, txInfo.fftStarts + 20, Hf, p, struct(), ideal);
check('ideal fixed equalizer returns the transmitted QPSK points', ...
      max(abs(di.eq(:) - txInfo.dataSymbols(:))) < 1e-8);
check('ideal fixed back end has zero payload bit errors', isequal(bf, bits));

Hdeep = Hf;
Hdeep(p.toBin(p.dataSc(1))) = 0;
[~, dd] = recoverDataFixed(r, txInfo.fftStarts + 20, Hdeep, p, struct(), ideal);
check('zero channel bin is reported and does not create non-finite symbols', ...
      dd.zeroDataBins == p.numSymbols && all(isfinite(dd.eq(:))));

Hsmall = Hf;
Hsmall(p.toBin(p.dataSc(1))) = 1/64;
smallCfg = struct('inF',8,'fftF',8,'hF',8,'eqF',8,'llrF',6);
[~, ds] = recoverDataFixed(r, txInfo.fftStarts + 20, Hsmall, p, struct(), smallCfg);
check('small nonzero channel division saturates and reports overflow', ...
      ds.nOvf > 0 && all(isfinite(ds.eq(:))));
stageNames = fieldnames(ds.nOvfStages);
stageOverflowTotal = 0;
for k = 1:numel(stageNames)
    stageOverflowTotal = stageOverflowTotal + ds.nOvfStages.(stageNames{k});
end
check('recovery overflow stage counts sum to the total', ...
      stageOverflowTotal == ds.nOvf);

[~, dzf] = recoverDataFixed(r, txInfo.fftStarts + 20, Hf, p, struct(), ideal);
[~, dmmse] = recoverDataFixed(r, txInfo.fftStarts + 20, Hf, p, ...
    struct('method','mmse','noiseVar',0), ideal);
check('MMSE with zero noise matches zero-forcing', ...
      max(abs(dmmse.eq(:) - dzf.eq(:))) < 1e-8);
fprintf('\n');
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
