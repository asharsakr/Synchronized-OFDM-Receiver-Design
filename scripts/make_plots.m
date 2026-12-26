% Plots for the report (Student B). Run from anywhere: make_plots
% Saves PNG files in ../results.  Channel: 5-tap multipath, delay 50, 15 dB SNR.
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
outDir = fullfile(root, 'results');  if ~exist(outDir, 'dir'), mkdir(outDir); end
p = params();  rng(3);
bits = randi([0 1], 8*p.psduBytes, 1);
[tx, info] = transmitter(bits, p);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
dly = 50;
r = channel(tx, p, struct('delay', dly, 'taps', taps5, 'snrDb', 15));

% 1. LTF correlation metric
[dLTF, li] = ltfTiming(r, p);
figure(1); clf;
plot(li.metric, 'LineWidth', 1); hold on;
plot(dLTF, li.metric(dLTF), 'ro', 'MarkerSize', 8);
xlabel('sample index d'); ylabel('|c(d)| + |c(d+64)|');
title(sprintf('LTF timing metric: peak at d = %d (true %d)', dLTF, dly + info.ltfStart));
grid on;  print(fullfile(outDir, 'plot1_ltf_metric.png'), '-dpng');

% 2. CP metric with the chosen window
[dSym, shift, ci] = cpTiming(r, dLTF, p);
figure(2); clf;
plot(ci.deltas, ci.metric, 'o-'); hold on;
plot(ci.deltas([1 end]), [ci.threshold ci.threshold], 'k--');
plot([ci.center ci.center], ylim, 'g--');
plot([shift+p.Ncp shift+p.Ncp], ylim, 'r-');
xlabel('offset from nominal CP start (samples)'); ylabel('averaged normalized |P_{CP}|');
legend('metric', 'half-height threshold', 'centre of the trapezoid', 'chosen FFT window start', 'Location', 'northeast');
title(sprintf('CP timing metric, 5-tap channel: shift = %d', shift)); grid on;
print(fullfile(outDir, 'plot2_cp_metric.png'), '-dpng');

% 3. EVM against FFT window shift (noise-free, same channel)
rc = channel(tx, p, struct('delay', dly, 'taps', taps5));
shifts = -24:6;  evm = zeros(size(shifts));
for k = 1:numel(shifts)
    [~, o] = backEnd(rc, p, struct('dLTF', dly + info.ltfStart, 'shift', shifts(k)));
    evm(k) = sqrt(mean(abs(o.eq(:) - info.dataSymbols(:)).^2));
end
figure(3); clf;
semilogy(shifts, max(evm, 1e-16), 'o-'); hold on;
yl = ylim;  plot([-12 -12], yl, 'g--', [0 0], yl, 'g--');
xlabel('FFT window shift relative to the ideal start (samples)'); ylabel('EVM (rms error of equalized points)');
title('FFT window validity for a 5-tap channel'); grid on;
print(fullfile(outDir, 'plot3_evm_vs_shift.png'), '-dpng');

% 4. Constellation before and after equalization
[b, o] = backEnd(r, p);
binD = p.toBin(p.dataSc);
raw = zeros(numel(binD), 10);
for m = 1:10
    Y = fft(r(o.dSym(m) + (0:63))) / p.scale;
    raw(:,m) = Y(binD);
end
figure(4); clf;
subplot(1,2,1); plot(real(raw(:)), imag(raw(:)), '.'); axis equal; grid on;
title('Before equalization (10 symbols)'); xlabel('I'); ylabel('Q');
subplot(1,2,2); plot(real(o.eq(:)), imag(o.eq(:)), '.'); axis equal; grid on;
title('After equalization (100 symbols), 15 dB'); xlabel('I'); ylabel('Q');
print(fullfile(outDir, 'plot4_constellation.png'), '-dpng');

% 5. Channel estimate against the true channel
Htrue = fft(taps5(:), 64);
k = [-26:-1, 1:26];
figure(5); clf;
plot(k, abs(Htrue(p.toBin(k))), 'k-', 'LineWidth', 2); hold on;
plot(k, abs(o.H(p.toBin(k))), 'ro');
xlabel('subcarrier index k'); ylabel('|H[k]|');
legend('true channel', 'LTF estimate at 15 dB'); grid on;
title('Channel estimate magnitude');
print(fullfile(outDir, 'plot5_channel_estimate.png'), '-dpng');

% 6-7. Complete-receiver floating-point BER from the saved paired sweeps.
load(fullfile(outDir, 'full_fixed_ber.mat'), 'res');
snr5 = res.snr(:);  ber5 = res.berFloat(:);
ber5(res.errorsFloat(:) == 0) = res.ubFloat(res.errorsFloat(:) == 0);
figure(6); clf;
semilogy(snr5, ber5, 'o-', 'LineWidth', 1.5); grid on;
xlabel('SNR (dB)'); ylabel('BER (zero-error points show 95% upper bound)');
title('Complete receiver, 5-tap channel (floating point)');
print(fullfile(outDir, 'ber_complete_5tap_float.png'), '-dpng', '-r180');

load(fullfile(outDir, 'full_fixed_ber_flat.mat'), 'res');
keep = res.snr(:) >= 3;
snrFlat = res.snr(keep);  berFlat = res.berFloat(keep);  ubFlat = res.ubFloat(keep);
zeroErr = res.errorsFloat(keep) == 0;
berFlat(zeroErr) = ubFlat(zeroErr);
figure(7); clf;
semilogy(snrFlat, berFlat, 'o-', 'LineWidth', 1.5); grid on;
xlabel('SNR (dB)'); ylabel('BER (zero-error points show 95% upper bound)');
title('Complete receiver, flat/AWGN channel (floating point)');
print(fullfile(outDir, 'ber_complete_flat_float.png'), '-dpng', '-r180');

fprintf('Saved receiver plots in %s\n', outDir);
fprintf('bit errors in this run: %d\n', sum(b ~= bits));