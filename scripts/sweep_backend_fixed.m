function res = sweep_backend_fixed(nPackets)
% Compare fixed-point channel estimation/equalization with floating point.
% Uses known timing to isolate these blocks and reports BER, EVM, channel MSE,
% overflow counts, and zero-channel-bin events for word lengths 8 through 16.
if nargin < 1, nPackets = 20; end
assert(isscalar(nPackets) && isfinite(nPackets) && nPackets >= 1 && ...
       nPackets == floor(nPackets), ...
       'sweep_backend_fixed: nPackets must be a positive integer');

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), ...
        fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
rng(41);
taps = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
snrs = [0 5 10];
widths = 8:16;
used = p.toBin([-26:-1, 1:26]);
used = used(:);
Htrue = fft(taps(:), p.Nfft);
shift = -5;
subcarriers = [-26:-1, 1:26];
Hexpected = Htrue(used) .* exp(1j*2*pi*subcarriers(:)*shift/p.Nfft);

res.wordLength = widths;
res.snr = snrs;
res.packets = nPackets;
res.taps = taps;
res.timingShift = shift;
res.rounding = 'nearest';
res.overflow = 'saturate';
res.ber = zeros(numel(widths), numel(snrs));
res.bitErrors = zeros(numel(widths), numel(snrs));
res.bitsSent = zeros(numel(widths), numel(snrs));
res.evm = zeros(numel(widths), numel(snrs));
res.channelMse = zeros(numel(widths), numel(snrs));
res.overflows = zeros(numel(widths), numel(snrs));
res.channelOverflows = zeros(numel(widths), numel(snrs));
res.recoveryOverflows = zeros(numel(widths), numel(snrs));
res.zeroDataBins = zeros(numel(widths), numel(snrs));
res.zeroDataBinPackets = zeros(numel(widths), numel(snrs));
res.minChannelMagnitude = zeros(numel(widths), numel(snrs));
res.floatBer = zeros(1, numel(snrs));
res.floatBitErrors = zeros(1, numel(snrs));
res.floatBitsSent = zeros(1, numel(snrs));
res.floatEvm = zeros(1, numel(snrs));
res.config = cell(numel(widths), 1);
stageNames = {'input','channel','fft','dataEqualizer','pilotEqualizer', ...
              'pilotCorrection','softMetrics'};
res.recoveryOverflowStages = struct();
for si = 1:numel(stageNames)
    res.recoveryOverflowStages.(stageNames{si}) = zeros(numel(widths), numel(snrs));
end

signals = cell(numel(snrs), nPackets);
packetBits = cell(numel(snrs), nPackets);
packetInfo = cell(numel(snrs), nPackets);
dLTFs = zeros(numel(snrs), nPackets);
dSyms = cell(numel(snrs), nPackets);
for si = 1:numel(snrs)
    floatErr = 0;  floatSent = 0;  floatEvmSq = 0;  floatSymCount = 0;
    for t = 1:nPackets
        packetBits{si,t} = randi([0 1], 8*p.psduBytes, 1);
        [tx, info] = transmitter(packetBits{si,t}, p);
        packetInfo{si,t} = info;
        dly = randi([0 300]);
        dLTFs(si,t) = dly + info.ltfStart;
        dSyms{si,t} = info.fftStarts + dly + shift;
        signals{si,t} = tempChannel(tx, p, ...
            struct('delay',dly,'taps',taps,'snrDb',snrs(si)));

        [Hf, ~] = estimateChannel(signals{si,t}, dLTFs(si,t), p, shift);
        [bf, df] = recoverData(signals{si,t}, dSyms{si,t}, Hf, p);
        floatErr = floatErr + sum(bf ~= packetBits{si,t});
        floatSent = floatSent + numel(packetBits{si,t});
        floatEvmSq = floatEvmSq + sum(abs(df.eq(:) - info.dataSymbols(:)).^2);
        floatSymCount = floatSymCount + numel(df.eq);
    end
    res.floatBitErrors(si) = floatErr;
    res.floatBitsSent(si) = floatSent;
    res.floatBer(si) = floatErr / floatSent;
    res.floatEvm(si) = sqrt(floatEvmSq / floatSymCount);
    fprintf('Floating point, SNR=%2d dB: BER %.3e (%d/%d errors/bits), EVM %.3e\n', ...
        snrs(si), res.floatBer(si), floatErr, floatSent, res.floatEvm(si));
end

for wi = 1:numel(widths)
    W = widths(wi);
    cfg = struct('inI',3,'inF',W-4, 'fftI',4,'fftF',W-5, ...
                 'hI',3,'hF',W-4, 'eqI',3,'eqF',W-4, ...
                 'llrI',4,'llrF',W-5, 'noiseI',3,'noiseF',W-4, ...
                 'rnd','nearest','ovf','saturate');
    res.config{wi} = cfg;
    for si = 1:numel(snrs)
        err = 0;  sent = 0;  evmSq = 0;  symCount = 0;
        mse = 0;  channelOvf = 0;  recoveryOvf = 0;
        zeroBins = 0;  zeroBinPackets = 0;  minMag = 0;
        stageOvf = struct();
        for sj = 1:numel(stageNames), stageOvf.(stageNames{sj}) = 0; end
        for t = 1:nPackets
            r = signals{si,t};
            info = packetInfo{si,t};
            [H, ~, hi] = estimateChannelFixed(r, dLTFs(si,t), p, shift, cfg);
            [decoded, di] = recoverDataFixed(r, dSyms{si,t}, H, p, struct(), cfg);
            err = err + sum(decoded ~= packetBits{si,t});
            sent = sent + numel(packetBits{si,t});
            evmSq = evmSq + sum(abs(di.eq(:) - info.dataSymbols(:)).^2);
            symCount = symCount + numel(di.eq);
            mse = mse + mean(abs(H(used) - Hexpected).^2);
            channelOvf = channelOvf + hi.nOvf;
            recoveryOvf = recoveryOvf + di.nOvf;
            for sj = 1:numel(stageNames)
                name = stageNames{sj};
                stageOvf.(name) = stageOvf.(name) + di.nOvfStages.(name);
            end
            zeroBins = zeroBins + di.zeroDataBins;
            zeroBinPackets = zeroBinPackets + (di.zeroDataBins > 0);
            minMag = minMag + min(abs(H(used)));
        end
        res.bitErrors(wi,si) = err;
        res.bitsSent(wi,si) = sent;
        res.ber(wi,si) = err / sent;
        res.evm(wi,si) = sqrt(evmSq / symCount);
        res.channelMse(wi,si) = mse / nPackets;
        res.channelOverflows(wi,si) = channelOvf;
        res.recoveryOverflows(wi,si) = recoveryOvf;
        res.overflows(wi,si) = channelOvf + recoveryOvf;
        res.zeroDataBins(wi,si) = zeroBins;
        res.zeroDataBinPackets(wi,si) = zeroBinPackets;
        res.minChannelMagnitude(wi,si) = minMag / nPackets;
        for sj = 1:numel(stageNames)
            name = stageNames{sj};
            stageMatrix = res.recoveryOverflowStages.(name);
            stageMatrix(wi,si) = stageOvf.(name);
            res.recoveryOverflowStages.(name) = stageMatrix;
        end
        fprintf(['W=%2d, SNR=%2d dB: BER %.3e (%d/%d errors/bits, float %.3e), ' ...
                 'EVM %.3e (float %.3e), H-MSE %.3e, min|H| %.3e, ' ...
                 'zero-bin packets %d/%d, overflows channel/recovery %d/%d\n'], ...
            W, snrs(si), res.ber(wi,si), err, sent, res.floatBer(si), ...
            res.evm(wi,si), res.floatEvm(si), res.channelMse(wi,si), ...
            res.minChannelMagnitude(wi,si), zeroBinPackets, nPackets, ...
            channelOvf, recoveryOvf);
        fprintf(['  Recovery overflow stages: input %d, H %d, FFT %d, data EQ %d, ' ...
                 'pilot EQ %d, pilot correction %d, soft metrics %d\n'], ...
            stageOvf.input, stageOvf.channel, stageOvf.fft, ...
            stageOvf.dataEqualizer, stageOvf.pilotEqualizer, ...
            stageOvf.pilotCorrection, stageOvf.softMetrics);
    end
end

splitWordLength = 12;
baseCfg = res.config{find(widths == splitWordLength, 1)};
eqIntegerBits = 3:5;
res.eqSplit.wordLength = splitWordLength;
res.eqSplit.eqIntegerBits = eqIntegerBits;
res.eqSplit.eqFractionBits = splitWordLength - 1 - eqIntegerBits;
res.eqSplit.ber = zeros(numel(eqIntegerBits), numel(snrs));
res.eqSplit.bitErrors = zeros(numel(eqIntegerBits), numel(snrs));
res.eqSplit.bitsSent = zeros(numel(eqIntegerBits), numel(snrs));
res.eqSplit.evm = zeros(numel(eqIntegerBits), numel(snrs));
res.eqSplit.recoveryOverflows = zeros(numel(eqIntegerBits), numel(snrs));
res.eqSplit.overflowStages = struct();
for sj = 1:numel(stageNames)
    res.eqSplit.overflowStages.(stageNames{sj}) = ...
        zeros(numel(eqIntegerBits), numel(snrs));
end
for ei = 1:numel(eqIntegerBits)
    cfg = baseCfg;
    cfg.eqI = eqIntegerBits(ei);
    cfg.eqF = res.eqSplit.eqFractionBits(ei);
    for si = 1:numel(snrs)
        err = 0;  sent = 0;  evmSq = 0;  symCount = 0;  recoveryOvf = 0;
        stageOvf = struct();
        for sj = 1:numel(stageNames), stageOvf.(stageNames{sj}) = 0; end
        for t = 1:nPackets
            r = signals{si,t};
            info = packetInfo{si,t};
            H = estimateChannelFixed(r, dLTFs(si,t), p, shift, cfg);
            [decoded, di] = recoverDataFixed(r, dSyms{si,t}, H, p, struct(), cfg);
            err = err + sum(decoded ~= packetBits{si,t});
            sent = sent + numel(packetBits{si,t});
            evmSq = evmSq + sum(abs(di.eq(:) - info.dataSymbols(:)).^2);
            symCount = symCount + numel(di.eq);
            recoveryOvf = recoveryOvf + di.nOvf;
            for sj = 1:numel(stageNames)
                name = stageNames{sj};
                stageOvf.(name) = stageOvf.(name) + di.nOvfStages.(name);
            end
        end
        res.eqSplit.bitErrors(ei,si) = err;
        res.eqSplit.bitsSent(ei,si) = sent;
        res.eqSplit.ber(ei,si) = err / sent;
        res.eqSplit.evm(ei,si) = sqrt(evmSq / symCount);
        res.eqSplit.recoveryOverflows(ei,si) = recoveryOvf;
        for sj = 1:numel(stageNames)
            name = stageNames{sj};
            stageMatrix = res.eqSplit.overflowStages.(name);
            stageMatrix(ei,si) = stageOvf.(name);
            res.eqSplit.overflowStages.(name) = stageMatrix;
        end
        fprintf(['EQ range, 12-bit: I=%d F=%d, SNR=%2d dB: BER %.3e, ' ...
                 'recovery overflows %d (data EQ %d, pilot EQ %d, phase %d)\n'], ...
            cfg.eqI, cfg.eqF, snrs(si), res.eqSplit.ber(ei,si), ...
            recoveryOvf, stageOvf.dataEqualizer, stageOvf.pilotEqualizer, ...
            stageOvf.pilotCorrection);
    end
end

outDir = fullfile(root, 'results');
if ~exist(outDir, 'dir'), mkdir(outDir); end
save(fullfile(outDir, 'backend_fixed_sweep.mat'), 'res');
figure('visible', 'off');
hold on;
for wi = 1:numel(widths)
    shownBer = res.ber(wi,:);
    noErrors = res.bitErrors(wi,:) == 0;
    shownBer(noErrors) = 3 ./ res.bitsSent(wi,noErrors);
    semilogy(snrs, shownBer, 'o-');
end
floatShown = res.floatBer;
noFloatErrors = res.floatBitErrors == 0;
floatShown(noFloatErrors) = 3 ./ res.floatBitsSent(noFloatErrors);
semilogy(snrs, floatShown, 'k--', 'LineWidth', 2);
grid on;
xlabel('SNR (dB)');
ylabel('BER (zero-error points show approximate 95% upper bound)');
legend([arrayfun(@(w) sprintf('%d-bit', w), widths, 'UniformOutput', false), ...
        {'floating point'}], 'Location', 'southwest');
title(sprintf('Fixed-point channel estimate/equalizer, %d packets per SNR', nPackets));
print(fullfile(outDir, 'backend_fixed_ber.png'), '-dpng');
fprintf('Saved backend fixed-point results in %s\n', outDir);
end
