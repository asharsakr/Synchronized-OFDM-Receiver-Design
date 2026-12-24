% Unit tests for fineCFO.m, then coarse and fine together.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
rng(4);
res = {'FAIL', 'PASS'};
tx = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
tx = tx(1:800);
delay = 300;  dTrue = delay + 193;            % known start of LTF symbol 1

% 1. No noise, known LTF start
for f = [0 5e3 -5e3 50e3 -50e3 150e3 -150e3]
    r = channel(tx, p, struct('delay', delay, 'cfoHz', f));
    [rxf, est] = fineCFO(r, dTrue, p);
    [~, left] = fineCFO(rxf, dTrue, p);
    ok = abs(est - f) < 1 && abs(left) < 1;
    fprintf('%s  residual %7.1f kHz: estimate %7.1f kHz, left %.1f Hz\n', res{ok+1}, f/1e3, est/1e3, left);
end

% 2. Noise: RMS error with known start
trials = 500;
fprintf('\nRMS error, residual CFO = 20 kHz\n  SNR   kHz\n');
for snr = [0 5 10 15 20]
    e = zeros(trials, 1);
    for t = 1:trials
        r = channel(tx, p, struct('delay', delay, 'cfoHz', 20e3, 'snrDb', snr));
        [~, est] = fineCFO(r, dTrue, p);
        e(t) = est - 20e3;
    end
    fprintf('%5d %6.2f\n', snr, sqrt(mean(e.^2))/1e3);
end

% 3. Full front end: detect, coarse, LTF timing, fine
fprintf('\nCoarse + fine, CFO uniform in +/-232 kHz (kHz)\n  SNR  runs  timingOK  rmsCoarse  rmsBoth\n');
for snr = [5 10 15 20]
    ec = [];  eb = [];  good = 0;
    for t = 1:trials
        f = 232e3*(2*rand - 1);  d = 200 + randi(300);
        r = channel(tx, p, struct('delay', d, 'cfoHz', f, 'snrDb', snr));
        [found, dSTF] = detectPacket(r, p);
        if ~found, continue; end
        [rxc, cfoC] = coarseCFO(r, dSTF, p);
        dLTF = ltfTiming(rxc, p, [dSTF, dSTF+400]);
        [~, cfoF] = fineCFO(rxc, dLTF, p);
        good = good + (dLTF == d + 193);
        ec(end+1) = cfoC - f;  eb(end+1) = cfoC + cfoF - f;
    end
    fprintf('%5d %5d %9d %10.2f %8.2f\n', snr, numel(eb), good, sqrt(mean(ec.^2))/1e3, sqrt(mean(eb.^2))/1e3);
end
