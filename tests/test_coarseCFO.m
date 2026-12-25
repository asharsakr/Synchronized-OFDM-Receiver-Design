% Unit tests and window-length study for coarseCFO.m.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
rng(3);
res = {'FAIL', 'PASS'};
tx = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
tx = tx(1:800);
delay = 300;  d0 = delay + 1;                  % known start

% 1. No noise: inside the range the estimate must match
for f = [0 100e3 -100e3 600e3 -600e3]
    r = channel(tx, p, struct('delay', delay, 'cfoHz', f));
    [rxc, est] = coarseCFO(r, d0, p);
    [~, left] = coarseCFO(rxc, d0, p);
    ok = abs(est - f) < 1 && abs(left) < 1;
    fprintf('%s  CFO %8.1f kHz: estimate %8.1f kHz, residual %.1f Hz\n', res{ok+1}, f/1e3, est/1e3, left);
end

% 2. Outside the range: the estimate wraps by fs/16 = 1.25 MHz
for f = [700e3 -700e3]
    r = channel(tx, p, struct('delay', delay, 'cfoHz', f));
    [~, est] = coarseCFO(r, d0, p);
    expected = f - sign(f)*p.fs/p.Nshort;
    fprintf('%s  CFO %8.1f kHz (out of range): wraps to %8.1f kHz\n', res{(abs(est-expected) < 1)+1}, f/1e3, est/1e3);
end

% 3. Noise: RMS error (kHz) against SNR and window length, known start
trials = 500;  lens = [32 64 96];
fprintf('\nRMS error in kHz, CFO = 232 kHz\n  SNR   len32   len64   len96\n');
for snr = [0 5 10 15 20]
    e = zeros(trials, numel(lens));
    for t = 1:trials
        r = channel(tx, p, struct('delay', delay, 'cfoHz', 232e3, 'snrDb', snr));
        for k = 1:numel(lens)
            [~, est] = coarseCFO(r, d0, p, struct('len', lens(k)));
            e(t,k) = est - 232e3;
        end
    end
    fprintf('%5d %7.2f %7.2f %7.2f\n', snr, sqrt(mean(e.^2))/1e3);
end

% 4. With detectPacket: largest residual must stay inside the fine range
fprintf('\nWith detected start, CFO uniform in +/-232 kHz\n  SNR  detected  maxResidual(kHz)\n');
for snr = [5 10 15 20]
    worst = 0;  nDet = 0;
    for t = 1:trials
        f = 232e3*(2*rand - 1);
        r = channel(tx, p, struct('delay', 200+randi(300), 'cfoHz', f, 'snrDb', snr));
        [found, d] = detectPacket(r, p);
        if ~found, continue; end
        [~, est] = coarseCFO(r, d, p);
        nDet = nDet + 1;  worst = max(worst, abs(est - f));
    end
    fprintf('%5d %9d %12.1f   %s\n', snr, nDet, worst/1e3, res{(worst < 156.25e3)+1});
end
