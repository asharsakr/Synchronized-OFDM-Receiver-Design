function test_back_end()
% Unit tests for Student B's receiver blocks, using channel.m as the test channel.
% Each block is tested alone with known ground truth before the blocks are chained.
here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
rng(7);
bits = randi([0 1], 8*p.psduBytes, 1);
[tx, info] = transmitter(bits, p);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];             % 5-tap channel, strongest tap first

fprintf('\n== Viterbi, deinterleaver ==\n');
u = [randi([0 1], 4794, 1); zeros(6,1)];
cw = convEncode(u);
check('viterbi: error-free soft input is decoded exactly', isequal(viterbiDecode(2*cw-1), u));
cw2 = cw;  cw2(randperm(numel(cw), 40)) = 1 - cw2(randperm(numel(cw), 40));
nerr = sum(viterbiDecode(2*cw2-1) ~= u);
fprintf('      (40 scattered hard errors in 9600 coded bits -> %d residual bit errors)\n', nerr);
check('viterbi: corrects scattered coded-bit errors', nerr == 0);
x = randi([0 1], 96, 1);
check('deinterleaver inverts the interleaver (QPSK)', isequal(deinterleaveBits(interleaveBits(x,96,2),96,2), x));

fprintf('\n== LTF timing (ltfTiming) ==\n');
firstLTF = info.ltfStart;
secondLTF = firstLTF + p.Nfft;
check('transmitted LTF: second 64-sample symbol begins exactly 64 samples after the first', ...
      isequal(tx(firstLTF:firstLTF+p.Nfft-1), tx(secondLTF:secondLTF+p.Nfft-1)));
check('transmitted LTF: first and second symbol ground-truth positions differ by 64 samples', ...
      secondLTF - firstLTF == p.Nfft);
      
for dly = [0 7 100 333]
    r = channel(tx, p, struct('delay', dly));
    d = ltfTiming(r, p);
    check(sprintf('noise-free, delay %3d: dLTF = %d (expected %d)', dly, d, dly+info.ltfStart), d == dly + info.ltfStart);
end
r = channel(tx, p, struct('delay', 50, 'taps', taps5));
check('noise-free, 5-tap channel: dLTF equals the true start', ltfTiming(r, p) == 50 + info.ltfStart);
fprintf('      AWGN, 200 trials per SNR (delay random 0..300):\n');
for snr = [-5 0 5 10]
    nbad = 0;  errs = zeros(200,1);
    for t = 1:200
        dly = randi([0 300]);
        r = channel(tx, p, struct('delay', dly, 'snrDb', snr));
        errs(t) = ltfTiming(r, p) - (dly + info.ltfStart);
    end
    nbad = sum(errs ~= 0);
    fprintf('      SNR %3d dB: %3d wrong of 200, max |error| = %d samples\n', snr, nbad, max(abs(errs)));
    if snr >= 0, check(sprintf('AWGN %d dB: no timing errors in 200 trials', snr), nbad == 0); end
end

fprintf('\n== Channel estimation (estimateChannel) ==\n');
used = p.toBin([-26:-1, 1:26]);
Htrue = fft(taps5(:), 64);
r = channel(tx, p, struct('delay', 20, 'taps', taps5));
H = estimateChannel(r, 20 + info.ltfStart, p);
check('noise-free: estimate equals the FFT of the channel taps', max(abs(H(used) - Htrue(used))) < 1e-10);
H0 = estimateChannel(channel(tx,p,struct('delay',20)), 20 + info.ltfStart, p);
check('flat channel: estimate is 1 on all 52 used subcarriers', max(abs(H0(used) - 1)) < 1e-10 && all(H0(setdiff(1:64, used)) == 0));
for snr = [5 10 20 30]
    mse = 0;  nvr = 0;  T = 100;
    for t = 1:T
        r = channel(tx, p, struct('delay', 20, 'taps', taps5, 'snrDb', snr));
        [H, nv] = estimateChannel(r, 20 + info.ltfStart, p);
        mse = mse + mean(abs(H(used) - Htrue(used)).^2) / T;
        nvr = nvr + nv / T;
    end
    sigPow = mean(abs(filter(taps5(:),1,tx)).^2);
    nvTheory = sigPow/10^(snr/10) * 52/64;           % noise variance per subcarrier after fft/scale
    fprintf('      SNR %2d dB: estimation MSE = %.2e (theory %.2e), noiseVar estimate / true = %.2f\n', snr, mse, nvTheory/2, nvr/nvTheory);
    check(sprintf('SNR %d dB: noise variance estimate within 15%% of the truth', snr), abs(nvr/nvTheory - 1) < 0.15);
end

fprintf('\n== Equalizer and data recovery (recoverData) ==\n');
dly = 20;  r = channel(tx, p, struct('delay', dly, 'taps', taps5));
Ht = zeros(64,1);  Ht(used) = Htrue(used);
[b, dg] = recoverData(r, info.fftStarts + dly, Ht, p);
check('known channel: equalized points equal the transmitted points (error < 1e-9)', max(max(abs(dg.eq - info.dataSymbols))) < 1e-9);
check('known channel: zero bit errors', isequal(b, bits));
[~, dgm] = recoverData(r, info.fftStarts + dly, Ht, p, struct('method','mmse','noiseVar',0));
check('MMSE with zero noise variance equals zero-forcing', max(max(abs(dgm.eq - dg.eq))) < 1e-9);
b = recoverData(tx, info.fftStarts, ones(64,1).*[0;ones(26,1);zeros(11,1);ones(26,1)], p);
% (the vector above is 1 on subcarriers -26..-1 and 1..26, 0 elsewhere)
check('ideal channel, no impairments: zero bit errors', isequal(b, bits));
% common phase error after the LTF: pilots must remove it
rr = tx;  rr(info.dataStart:end) = rr(info.dataStart:end) * exp(1j*1.2);
H1 = ones(64,1);  H1(p.toBin(0)) = 0;  H1(setdiff(1:64, used)) = 0;
b1 = recoverData(rr, info.fftStarts, H1, p);
b2 = recoverData(rr, info.fftStarts, H1, p, struct('pilots', false));
check('1.2 rad phase offset: pilot correction gives zero bit errors', isequal(b1, bits));
fprintf('      (without pilot correction: %d bit errors)\n', sum(b2 ~= bits));
check('1.2 rad phase offset: without pilots the data is badly wrong', sum(b2 ~= bits) > 100);

fprintf('\n== CP timing (cpTiming) ==\n');
r = channel(tx, p, struct('delay', 37));
[dSym, sh, ci] = cpTiming(r, 37 + info.ltfStart, p);
check('noise-free, flat channel: metric is centred on the CP start (|centre| < 0.2)', abs(ci.center) < 0.2);
check('noise-free, flat channel: shift = -5 (middle of the CP, biased 3 samples late)', sh == -5);
check('FFT window starts are 5 samples before the ideal ones', isequal(dSym, info.fftStarts + 37 - 5));
check('metric peak is 1 without noise or multipath', abs(ci.peak - 1) < 1e-9);

% Valid FFT window positions: sweep the shift for a 5-tap channel and report the EVM
fprintf('      FFT window shift sweep, 5-tap channel (tau = 5), noise-free:\n');
fprintf('      shift:'); shifts = -20:4;  evm = zeros(size(shifts));
for k = 1:numel(shifts)
    r = channel(tx, p, struct('delay', 30, 'taps', taps5));
    [~, o] = backEnd(r, p, struct('dLTF', 30 + info.ltfStart, 'shift', shifts(k)));
    evm(k) = sqrt(mean(abs(o.eq(:) - info.dataSymbols(:)).^2));
end
for k = 1:numel(shifts), fprintf(' %d', shifts(k)); end, fprintf('\n      EVM  :');
for k = 1:numel(shifts), fprintf(' %.0e', evm(k)); end, fprintf('\n');
inside = shifts >= -12 & shifts <= 0;
check('shifts -12...0 (theory: CP minus delay spread) are free of ISI (EVM < 1e-6)', all(evm(inside) < 1e-6));
check('shift +2 (window reaches into the next symbol) has ISI (EVM > 1e-3)', evm(shifts == 2) > 1e-3);
check('shift -14 (window starts inside the previous echo) has ISI (EVM > 1e-3)', evm(shifts == -14) > 1e-3);

fprintf('      Chosen shift for several delay spreads:\n');
rng(11);
for tau = [1 3 5 9 13]
    tp = (randn(tau,1) + 1j*randn(tau,1)) .* exp(-0.25*(0:tau-1).');  tp(1) = 1.5*max(abs(tp));   % strong first tap
    r = channel(tx, p, struct('delay', 30, 'taps', tp));
    [dS, sh2, ci2] = cpTiming(r, 30 + info.ltfStart, p);
    [~, o] = backEnd(r, p, struct('dLTF', 30 + info.ltfStart));    % uses cpTiming
    e = sqrt(mean(abs(o.eq(:) - info.dataSymbols(:)).^2));
    fprintf('      tau = %2d: centre %.1f, width %.1f, shift %3d (valid %d...0), EVM %.1e\n', tau, ci2.center, ci2.width, sh2, tau-17, e);
    check(sprintf('tau = %d: chosen shift lies in the ISI-free range and EVM < 1e-6', tau), sh2 >= tau-17 && sh2 <= 0 && e < 1e-6);
end

fprintf('      cpTiming under AWGN (5-tap channel), 40 trials:\n');
for snr = [0 5 10]
    shs = zeros(40,1);
    for t = 1:40
        r = channel(tx, p, struct('delay', 30, 'taps', taps5, 'snrDb', snr));
        [~, shs(t)] = cpTiming(r, 30 + info.ltfStart, p);
    end
    fprintf('      SNR %2d dB: shift mean %.2f, std %.2f, min %d, max %d (valid -12...0)\n', snr, mean(shs), std(shs), min(shs), max(shs));
    check(sprintf('SNR %d dB: every chosen shift stays in the ISI-free range', snr), all(shs >= -12 & shs <= 0));
end

fprintf('\n== Chained back end (ltfTiming -> cpTiming -> estimateChannel -> recoverData) ==\n');
cases = {struct('delay',0), struct('delay',123,'taps',taps5), struct('delay',77,'taps',taps5,'snrDb',20), ...
         struct('delay',45,'taps',taps5,'snrDb',20,'cfoHz',300), struct('delay',45,'taps',taps5,'snrDb',20,'cfoHz',1000)};
names = {'ideal channel', '5-tap channel, delay 123', '5-tap, 20 dB, delay 77', '5-tap, 20 dB, residual CFO 300 Hz', '5-tap, 20 dB, residual CFO 1 kHz'};
for k = 1:numel(cases)
    r = channel(tx, p, cases{k});
    [b, o] = backEnd(r, p);
    ne = sum(b ~= bits);
    fprintf('      %-36s dLTF=%d shift=%d -> %d bit errors\n', names{k}, o.dLTF, o.shift, ne);
    check(['chain: ' names{k} ' has zero bit errors'], ne == 0);
end
fprintf('\n');
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
