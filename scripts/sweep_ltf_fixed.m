function res = sweep_ltf_fixed(nTrials)
% Word-length sweeps for the fixed-point LTF correlator (ltfTimingFixed) against the
% floating-point ltfTiming.  Same noisy signals are used for every configuration.
% Only the first 800 samples are searched (the packet starts within 0..300 samples).
% Prints, for each setting, the number of wrong timing estimates out of nTrials.
if nargin < 1, nTrials = 200; end
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();  rng(21);
snrs = [-8 -5 0];
[tx, info] = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
sig = cell(numel(snrs), nTrials);  truth = zeros(numel(snrs), nTrials);
for s = 1:numel(snrs)
    for t = 1:nTrials
        dly = randi([0 300]);
        r = tempChannel(tx, p, struct('delay', dly, 'snrDb', snrs(s)));
        sig{s,t} = r(1:800);  truth(s,t) = dly + info.ltfStart;
    end
end

fprintf('Floating point (ltfTiming), wrong of %d:', nTrials);
for s = 1:numel(snrs), fprintf('   %2d dB: %3d', snrs(s), wrongFloat(sig(s,:), truth(s,:), p)); end
fprintf('\n\n');

res = struct();
fprintf('--- Input word length (s3.F, F = W-4); reference s1.8, accumulator s7.16 ---\n');
fprintf('  W   | wrong at %d dB | %d dB | %d dB | input SQNR (dB)\n', snrs);
Wlist = [4 5 6 7 8 10 12];  res.inputW = Wlist;  res.inputWrong = zeros(numel(Wlist), numel(snrs));
for k = 1:numel(Wlist)
    cfg = struct('inF', Wlist(k) - 4);
    for s = 1:numel(snrs), res.inputWrong(k,s) = wrongFixed(sig(s,:), truth(s,:), p, cfg); end
    q = quantize(sig{1,1}, 3, cfg.inF);  e = q - sig{1,1};
    fprintf(' %3d  | %5d         | %4d | %5d | %.1f\n', Wlist(k), res.inputWrong(k,:), 10*log10(mean(abs(sig{1,1}).^2)/mean(abs(e).^2)));
end

fprintf('\n--- Reference fractional bits (s1.F); input s3.8, accumulator s7.16 ---\n');
fprintf('  F   | wrong at %d dB | %d dB | %d dB\n', snrs);
Flist = [0 1 2 3 4 8];  res.refF = Flist;  res.refWrong = zeros(numel(Flist), numel(snrs));
for k = 1:numel(Flist)
    cfg = struct('refF', Flist(k));
    for s = 1:numel(snrs), res.refWrong(k,s) = wrongFixed(sig(s,:), truth(s,:), p, cfg); end
    fprintf(' %3d  | %5d         | %4d | %5d\n', Flist(k), res.refWrong(k,:));
end

fprintf('\n--- Accumulator fractional bits (s7.F, truncation after every add); input s3.8, reference s1.8 ---\n');
fprintf('  F   | wrong at %d dB | %d dB | %d dB\n', snrs);
Alist = [0 1 2 4 8 16];  res.accF = Alist;  res.accWrong = zeros(numel(Alist), numel(snrs));
for k = 1:numel(Alist)
    cfg = struct('accF', Alist(k));
    for s = 1:numel(snrs), res.accWrong(k,s) = wrongFixed(sig(s,:), truth(s,:), p, cfg); end
    fprintf(' %3d  | %5d         | %4d | %5d\n', Alist(k), res.accWrong(k,:));
end

fprintf('\n--- Accumulator rounding after every add: floor versus nearest (accumulator s7.F) ---\n');
fprintf('  F   | floor: wrong at %d dB | %d dB | %d dB   | nearest: wrong at %d dB | %d dB | %d dB\n', snrs, snrs);
for F = [0 1 2]
    a = zeros(1,numel(snrs));  b = a;
    for s = 1:numel(snrs)
        a(s) = wrongFixed(sig(s,:), truth(s,:), p, struct('accF', F, 'accRnd', 'floor'));
        b(s) = wrongFixed(sig(s,:), truth(s,:), p, struct('accF', F, 'accRnd', 'nearest'));
    end
    fprintf(' %3d  | %9d       | %4d | %5d     | %10d            | %4d | %5d\n', F, a, b);
end

fprintf('\n--- Accumulator integer bits (peak is about 65): saturate versus wrap, at 0 dB ---\n');
fprintf('  I   | range    | saturate: wrong | wrap: wrong | overflows per run (sat.)\n');
Ilist = [4 5 6 7];  res.accI = Ilist;  res.ovfWrong = zeros(numel(Ilist), 2);
for k = 1:numel(Ilist)
    c1 = struct('accI', Ilist(k), 'ovf', 'saturate');  c2 = struct('accI', Ilist(k), 'ovf', 'wrap');
    [w1, ov] = wrongFixed(sig(3,:), truth(3,:), p, c1);
    w2 = wrongFixed(sig(3,:), truth(3,:), p, c2);
    res.ovfWrong(k,:) = [w1 w2];
    fprintf(' %3d  | +/-%-5d | %8d        | %7d     | %.0f\n', Ilist(k), 2^Ilist(k), w1, w2, ov);
end

fprintf('\n--- Metric: |Re|+|Im| versus |c| (ideal word lengths, no quantization) ---\n');
ideal = struct('inF',40,'refF',40,'accF',40,'accI',10);
for m = {'abs','l1'}
    cfg = ideal;  cfg.metric = m{1};  w = zeros(1,numel(snrs));
    for s = 1:numel(snrs), w(s) = wrongFixed(sig(s,:), truth(s,:), p, cfg); end
    fprintf('  %-4s: wrong at %d / %d / %d dB = %d / %d / %d\n', m{1}, snrs, w);
end
end

function w = wrongFloat(sigRow, truthRow, p)
w = 0;
for t = 1:numel(sigRow), w = w + (ltfTiming(sigRow{t}, p) ~= truthRow(t)); end
end

function [w, ovf] = wrongFixed(sigRow, truthRow, p, cfg)
w = 0;  ovf = 0;
for t = 1:numel(sigRow)
    [d, i] = ltfTimingFixed(sigRow{t}, p, cfg);
    w = w + (d ~= truthRow(t));  ovf = ovf + i.nOvf / numel(sigRow);
end
end
