% Integrated system tests 1, 3, 4, 5, and 7 without noise; tests 2 and 6 with AWGN.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
rng(5);
res = {'FAIL', 'PASS'};
nBits = 8*p.psduBytes;

%        test  delay  CFO (Hz)
cases = [1        0        0
         3      137        0
         3      912        0
         4        0   200e3
         4        0  -200e3
         5      421   232e3
         5      421  -232e3
         7      300   600e3
         7      300  -600e3];

for k = 1:size(cases,1)
    t = cases(k,1);  delay = cases(k,2);  f = cases(k,3);
    tb = randi([0 1], nBits, 1);
    r = channel(transmitter(tb, p), p, struct('delay', delay, 'cfoHz', f));
    [bits, out] = receiver(r, p);
    if ~out.found
        fprintf('FAIL  test %d: delay %4d, CFO %6.0f kHz: not detected\n', t, delay, f/1e3);
        continue;
    end
    errs = sum(bits(:) ~= tb);
    fprintf('%s  test %d: delay %4d, CFO %6.0f kHz: LTF %4d (true %4d), CFO error %.1f Hz, bit errors %d/%d\n', ...
        res{(errs == 0)+1}, t, delay, f/1e3, out.dLTF, delay+193, out.cfoHz - f, errs, nBits);
end

fprintf('\n== Noisy integrated tests 2 and 6 ==\n');
rng(6);
noiseSnrs = [10 15 20];
nNoisePackets = 10;
noiseCases = [2 0   0
              6 137 232e3];
for ci = 1:size(noiseCases,1)
    t = noiseCases(ci,1);  delay = noiseCases(ci,2);  f = noiseCases(ci,3);
    for snrDb = noiseSnrs
        nFound = 0;  bitErrors = 0;  bitsSent = 0;
        ltfErrors = zeros(nNoisePackets,1);  cfoErrors = zeros(nNoisePackets,1);
        for packet = 1:nNoisePackets
            tb = randi([0 1], nBits, 1);
            tx = transmitter(tb, p);
            r = channel(tx, p, struct('delay',delay,'cfoHz',f,'snrDb',snrDb));
            [rxBits, out] = receiver(r, p);
            if ~out.found, continue; end
            nFound = nFound + 1;
            ltfErrors(nFound) = out.dLTF - (delay + 193);
            cfoErrors(nFound) = out.cfoHz - f;
            bitErrors = bitErrors + sum(rxBits(:) ~= tb);
            bitsSent = bitsSent + nBits;
        end
        if nFound > 0
            maxLtfError = max(abs(ltfErrors(1:nFound)));
            maxCfoError = max(abs(cfoErrors(1:nFound)));
        else
            maxLtfError = NaN;  maxCfoError = NaN;
        end
        if bitErrors == 0 && bitsSent > 0
            berText = sprintf('0 (approx. 95%% upper bound %.3g)', 3/bitsSent);
        elseif bitsSent > 0
            berText = sprintf('%.3e', bitErrors/bitsSent);
        else
            berText = 'not measured (no packets detected)';
        end
        fprintf(['RESULT test %d, SNR %2d dB, delay %3d, CFO %+7.0f Hz: ' ...
                 'detected %d/%d, max LTF error %.0f samples, ' ...
                 'max CFO error %.1f Hz, errors/bits %d/%d, BER %s\n'], ...
            t, snrDb, delay, f, nFound, nNoisePackets, maxLtfError, ...
            maxCfoError, bitErrors, bitsSent, berText);
    end
end
