% Unit tests and design sweep for detectPacket.m.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
rng(2);
res = {'FAIL', 'PASS'};
tx = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
tx = tx(1:800);                               % preamble and a few data symbols

% 1. Clean packet at known delays (accepted: 40 samples early to 40 late)
for delay = [0 100 517]
    r = channel(tx, p, struct('delay', delay));
    [found, d] = detectPacket(r, p);
    ok = found && abs(d - (delay+1)) <= 40;
    if found, fprintf('%s  clean, delay %d: dSTF = %d (true %d)\n', res{ok+1}, delay, d, delay+1);
    else,     fprintf('FAIL  clean, delay %d: not detected\n', delay); end
end

% 2. All-zero input
found = detectPacket(zeros(1000,1), p);
fprintf('%s  zero input: no detection, no divide by zero\n', res{~found+1});

% 3. Sweep window, threshold and SNR: missed and false detection rates (%)
trials = 200;  snrs = [0 3 5 10 15];
fprintf('\n  L   thr  SNR  missed  false\n');
for L = [16 32 48]
    for thr = [0.4 0.5 0.6 0.7]
        for snr = snrs
            miss = 0;  fals = 0;
            for t = 1:trials
                delay = 200 + randi(300);
                r = channel(tx, p, struct('delay', delay, 'snrDb', snr));
                [found, d] = detectPacket(r, p, struct('L', L, 'thr', thr));
                if ~found, miss = miss + 1;
                elseif abs(d - (delay+1)) > 40, fals = fals + 1; end
            end
            fprintf('%3d  %.1f  %3d  %6.1f  %5.1f\n', L, thr, snr, 100*miss/trials, 100*fals/trials);
        end
    end
end

% 4. Noise only: false-alarm probability per 2000-sample record, default settings
trials = 2000;  fa = 0;
for t = 1:trials
    r = (randn(2000,1) + 1j*randn(2000,1)) / sqrt(2);
    fa = fa + detectPacket(r, p);
end
if fa == 0
    fprintf('\nNoise only: 0 false alarms in %d records (95%% upper bound %.2e)\n', trials, 3/trials);
else
    fprintf('\nNoise only: %d false alarms in %d records, Pfa = %.2e\n', fa, trials, fa/trials);
end
