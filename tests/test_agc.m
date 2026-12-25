% AGC tests: levels, level change, zero input, and the receiver with and without AGC.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
rng(10);
res = {'FAIL', 'PASS'};
nBits = 8*p.psduBytes;
tx = transmitter(randi([0 1], nBits, 1), p);

% 1. Input levels: output power and last gain change, relative to the packet start
fprintf('Level   outPower  settled(samples)  changes after STF\n');
for A = [0.01 0.1 1 10 100]
    r = A * channel(tx, p, struct('delay', 300, 'snrDb', 25));
    [y, g] = agc(r, p);
    pkt = 301:300+numel(tx);
    ch = find(diff(g) ~= 0) + 1;  ch = ch(ch >= 301 & ch <= pkt(end));
    early = ch(ch <= 460);
    if isempty(early), settle = 0; else, settle = early(end) - 300; end
    Po = mean(abs(y(pkt(161:end))).^2);
    fprintf('%6g %9.2f %12d %18d   %s\n', A, Po, settle, sum(ch > 460), res{(Po > 0.5 && Po < 2)+1});
end

% 2. Sudden change of level (noise-like signal, x10 up and then down)
x = (randn(3000,1) + 1j*randn(3000,1)) / sqrt(2);
x(1001:2000) = 10 * x(1001:2000);
y = agc(x, p);
fprintf('\nStep test output power (skip 100 samples after each step): %.2f %.2f %.2f\n', ...
    mean(abs(y(101:1000)).^2), mean(abs(y(1101:2000)).^2), mean(abs(y(2101:3000)).^2));

% 3. Zero input
[y, g] = agc(zeros(1000,1), p);
fprintf('%s  zero input: output zero, gain finite (max %g)\n', res{(all(y == 0) && max(g) <= 200)+1}, max(g));

% 4. Fixed-point receiver with and without AGC, 12 dB SNR, same packets
pk = 10;  A = [0.03 0.1 0.3 1 3 10];
fprintf('\nBER of fxReceiver at 12 dB, %d packets per level (lost packet = half its bits)\n', pk);
fprintf(' level    no AGC   with AGC  lost(no/with)\n');
for a = A
    errs = [0 0];  lost = [0 0];
    for t = 1:pk
        tb = randi([0 1], nBits, 1);
        c = struct('delay', 200+randi(300), 'cfoHz', 232e3*(2*rand-1), 'snrDb', 12);
        r = a * channel(transmitter(tb, p), p, c);
        in = {r, agc(r, p)};
        for k = 1:2
            [bits, out] = fxReceiver(in{k}, p, false);   % AGC is applied above, or not at all
            if ~out.found, lost(k) = lost(k)+1; errs(k) = errs(k) + nBits/2;
            else, errs(k) = errs(k) + sum(bits(:) ~= tb); end
        end
    end
    fprintf('%6g  %.2e  %.2e  %5d/%d\n', a, errs/(pk*nBits), lost);
end

% 5. Detection with and without AGC (same packets), then noise only
trials = 500;
fprintf('\nDetection missed/misplaced (%%), level 1\n  SNR     no AGC      with AGC\n');
for snr = [3 5 10]
    bad = zeros(2,2);
    for t = 1:trials
        d = 200 + randi(300);
        r = channel(tx(1:800), p, struct('delay', d, 'snrDb', snr));
        in = {r, agc(r, p)};
        for k = 1:2
            [found, s] = detectPacket(in{k}, p);
            if ~found, bad(k,1) = bad(k,1) + 1;
            elseif abs(s - (d+1)) > 40, bad(k,2) = bad(k,2) + 1; end
        end
    end
    fprintf('%5d  %5.1f/%5.1f  %5.1f/%5.1f\n', snr, 100*bad(1,:)/trials, 100*bad(2,:)/trials);
end
fa = 0;
for t = 1:2000
    r = 0.05 * (randn(2000,1) + 1j*randn(2000,1)) / sqrt(2);
    fa = fa + detectPacket(agc(r, p), p);
end
fprintf('False alarms after AGC in 2000 noise records: %d\n', fa);

% 6. Design study: packets with a gain change after the STF (%)
trials = 100;
fprintf('\nPackets with a gain change after the STF (%%)\n  win  band    5 dB   25 dB\n');
for set = [16 32 64 64; 2 2 2 4]
    bad = [0 0];  snr = [5 25];
    for s = 1:2
        for t = 1:trials
            r = channel(transmitter(randi([0 1], nBits, 1), p), p, struct('delay', 300, 'snrDb', snr(s), 'tail', 0));
            [~, g] = agc(r, p, struct('win', set(1), 'band', set(2)));
            bad(s) = bad(s) + any(diff(g(461:end)) ~= 0);
        end
    end
    fprintf('%5d %5d %7.1f %7.1f\n', set(1), set(2), 100*bad/trials);
end
