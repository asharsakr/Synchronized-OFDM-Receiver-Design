% Fixed point step 5: whole receiver, fixed against floating point, same packets and noise.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
rng(9);
nBits = 8*p.psduBytes;  pk = 20;  snrs = [4 6 8 10];
rx = {@receiver, @fxReceiver};
fprintf('%d packets (%d bits) per SNR; a lost packet counts as half its bits wrong\n', pk, pk*nBits);
fprintf('  SNR  errFloat  errFixed  BERfloat  BERfixed  lost(fl/fx)  cfoRms kHz (fl/fx)\n');
for snr = snrs
    errs = [0 0];  lost = [0 0];  se = [0 0];  n = [0 0];
    for t = 1:pk
        tb = randi([0 1], nBits, 1);
        f = 232e3*(2*rand-1);
        r = channel(transmitter(tb, p), p, struct('delay', 200+randi(300), 'cfoHz', f, 'snrDb', snr));
        for k = 1:2
            [bits, out] = rx{k}(r, p);
            if ~out.found
                lost(k) = lost(k) + 1;  errs(k) = errs(k) + nBits/2;
            else
                errs(k) = errs(k) + sum(bits(:) ~= tb);
                se(k) = se(k) + (out.cfoHz - f)^2;  n(k) = n(k) + 1;
            end
        end
    end
    fprintf('%5d %9d %9d  %.2e  %.2e  %5d/%d  %12.2f/%.2f\n', snr, errs, errs/(pk*nBits), lost, sqrt(se./n)/1e3);
end
