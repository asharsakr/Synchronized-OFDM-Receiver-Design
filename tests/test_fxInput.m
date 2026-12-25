% Fixed point step 1: quantization of the received samples.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
rng(6);
res = {'FAIL', 'PASS'};
nBits = 8*p.psduBytes;

% 1. Quantizer against hand-calculated values (W = 8, F = 5: range -4 to 3.96875)
[y, ns] = fxQuant([0.1; -0.1; 10; -10], 8, 5);
ok = isequal(y, [3/32; -3/32; 127/32; -4]) && ns == 2;
fprintf('%s  rounding and saturation\n', res{ok+1});

% 2. Integer bits: percentage of I/Q values clipped (W = 12)
fprintf('\nClipped values (%%)\n  SNR  range+-2  range+-4  range+-8\n');
for snr = [0 10 20]
    r = channel(transmitter(randi([0 1], nBits, 1), p), p, struct('snrDb', snr, 'tail', 0));
    pct = zeros(1,3);
    for k = 1:3                                  % k integer bits -> range +-2^k
        [~, ns] = fxQuant(r, 12, 12-1-k);
        pct(k) = 100*ns/(2*numel(r));
    end
    fprintf('%5d %9.4f %9.4f %9.4f\n', snr, pct);
end

% 3. Signal-to-quantization-noise ratio, range +-4 (F = W-3)
r = channel(transmitter(randi([0 1], nBits, 1), p), p, struct('tail', 0));
fprintf('\n  W   SQNR(dB)  maxError  halfStep\n');
for W = 8:16
    e = fxQuant(r, W, W-3) - r;
    fprintf('%3d %9.1f  %.2e  %.2e\n', W, 10*log10(mean(abs(r).^2)/mean(abs(e).^2)), ...
        max(abs([real(e); imag(e)])), 2^-(W-2));
end

% 4. Whole receiver with quantized input. Same packets and noise for every format.
pk = 10;  snrs = [4 6 8];  Ws = [0 4 5 6 8 10 12];      % 0 = floating point
errs = zeros(numel(Ws), numel(snrs));  lost = errs;
for s = 1:numel(snrs)
    for t = 1:pk
        tb = randi([0 1], nBits, 1);
        c = struct('delay', 200+randi(300), 'cfoHz', 232e3*(2*rand-1), 'snrDb', snrs(s));
        r = channel(transmitter(tb, p), p, c);
        for k = 1:numel(Ws)
            x = r;
            if Ws(k) > 0, x = fxQuant(r, Ws(k), Ws(k)-3); end
            [bits, out] = receiver(x, p);
            if ~out.found, lost(k,s) = lost(k,s) + 1; errs(k,s) = errs(k,s) + nBits/2;
            else, errs(k,s) = errs(k,s) + sum(bits(:) ~= tb); end
        end
    end
end
fprintf('\nBER, %d packets (%d bits) per point; a lost packet counts as half its bits wrong\n', pk, pk*nBits);
fprintf('     W    4 dB      6 dB      8 dB    lost\n');
for k = 1:numel(Ws)
    if Ws(k) == 0, name = ' float'; else, name = sprintf('%6d', Ws(k)); end
    fprintf('%s  %.2e  %.2e  %.2e  %d\n', name, errs(k,:)/(pk*nBits), sum(lost(k,:)));
end
