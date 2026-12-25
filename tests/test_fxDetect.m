% Fixed point step 2: STF detector. Same packets and noise for every format.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
rng(7);
tx = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
tx = tx(1:800);
Wps = [0 8 9 10 11 12 14 16];                 % 0 = floating point
trials = 500;  snrs = [3 5 10];
fprintf('Input 10 bits. Missed / misplaced (%%), %d packets per SNR\n', trials);
fprintf('  Wp  Wacc       3 dB          5 dB         10 dB\n');
miss = zeros(numel(Wps), numel(snrs));  wrong = miss;
for s = 1:numel(snrs)
    for t = 1:trials
        delay = 200 + randi(300);
        r = channel(tx, p, struct('delay', delay, 'snrDb', snrs(s)));
        for k = 1:numel(Wps)
            if Wps(k) == 0, [found, d] = detectPacket(r, p);
            else,           [found, d] = fxDetect(r, p, 10, Wps(k)); end
            if ~found, miss(k,s) = miss(k,s) + 1;
            elseif abs(d - (delay+1)) > 40, wrong(k,s) = wrong(k,s) + 1; end
        end
    end
end
for k = 1:numel(Wps)
    if Wps(k) == 0, fprintf('float    -'); else, fprintf('%4d  %4d', Wps(k), Wps(k)+5); end
    fprintf('  %5.1f/%5.1f', [100*miss(k,:); 100*wrong(k,:)]/trials);
    fprintf('\n');
end

% Zero input and noise only
res = {'FAIL', 'PASS'};
fprintf('\n%s  zero input: no detection\n', res{~fxDetect(zeros(1000,1), p) + 1});
trials = 2000;  fa = zeros(1, numel(Wps)-1);
for t = 1:trials
    r = (randn(2000,1) + 1j*randn(2000,1)) / sqrt(2);
    for k = 2:numel(Wps), fa(k-1) = fa(k-1) + fxDetect(r, p, 10, Wps(k)); end
end
fprintf('False alarms in %d noise records, Wp = %s: %s\n', trials, mat2str(Wps(2:end)), mat2str(fa));
