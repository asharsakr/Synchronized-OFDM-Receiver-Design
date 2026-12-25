% Makes plot6 to plot14 (front-end part) in results/.
% plot6 and plot9 are simulated here. The others plot the numbers printed by the
% tests in tests/ (saved in results/*.txt); update them if the tests are rerun.
clear; close all;
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
out = fullfile(root, 'results');
p = params();
rng(20);
savefig_ = @(name) print(fullfile(out, name), '-dpng', '-r150');

% plot6: STF detection metric
tx = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
r = channel(tx(1:800), p, struct('delay', 300, 'snrDb', 10));
[~, ~, M] = detectPacket(r, p);
figure; plot(M(1:700)); hold on; plot([1 700], [0.4 0.4], 'k--'); grid on; ylim([0 1.1]);
xlabel('sample index d'); ylabel('M(d)'); legend('M(d)', 'threshold 0.4');
title('STF detection metric, 10 dB, packet starts at 301');
savefig_('plot6_stf_metric.png');

% plot7: missed detections (test_detect)
s = [0 3 5 10 15];
figure('position', [100 100 1100 420]);
subplot(1,2,1);
plot(s, [96.5 13.5 0 0 0], 'o-', s, [97.5 11.5 0 0 0], 's-', s, [98.5 12.5 0 0 0], '^-');
grid on; xlabel('SNR (dB)'); ylabel('missed (%)'); title('Window length (threshold 0.4)');
legend('L = 16', 'L = 32', 'L = 48');
subplot(1,2,2);
plot(s, [97.5 11.5 0 0 0], 'o-', s, [100 72.5 2 0 0], 's-', ...
     s, [100 99.5 56 0 0], '^-', s, [100 100 99.5 0 0], 'v-');
grid on; xlabel('SNR (dB)'); ylabel('missed (%)'); title('Threshold (L = 32)');
legend('0.4', '0.5', '0.6', '0.7');
savefig_('plot7_detection_sweep.png');

% plot8: CFO error (test_coarseCFO, test_fineCFO)
figure('position', [100 100 1100 420]);
subplot(1,2,1);
s = [0 5 10 15 20];
semilogy(s, [37.14 16.15 7.99 4.39 2.30], 'o-', s, [22.97 9.42 4.31 2.17 1.20], 's-', ...
         s, [17.45 6.35 2.93 1.44 0.79], '^-');
grid on; xlabel('SNR (dB)'); ylabel('RMS error (kHz)'); title('Coarse CFO, 232 kHz');
legend('32 terms', '64 terms', '96 terms');
subplot(1,2,2);
s = [5 10 15 20];
semilogy(s, [6.40 2.91 1.46 0.87], 'o-', s, [3.79 2.00 1.03 0.62], 's-');
grid on; xlabel('SNR (dB)'); ylabel('RMS error (kHz)'); title('CFO uniform in +/-232 kHz');
legend('coarse', 'coarse + fine');
savefig_('plot8_cfo_error.png');

% plot9: AGC response to level steps
x = (randn(3000,1) + 1j*randn(3000,1)) / sqrt(2);
x(1001:2000) = 10 * x(1001:2000);
y = agc(x, p);
figure;
subplot(2,1,1); plot(abs(x)); grid on; ylabel('|input|'); title('AGC response to 10x level steps');
subplot(2,1,2); plot(abs(y)); grid on; ylabel('|output|'); xlabel('sample');
savefig_('plot9_agc_step.png');

% plot10: fixed receiver with and without AGC
% (test_agc run made BEFORE fxReceiver called agc itself)
figure; bar([50 0; 35 0; 4.98 0; 0 0; 0 0; 0.101 0]);
set(gca, 'xticklabel', {'0.03','0.1','0.3','1','3','10'}); grid on;
xlabel('input level'); ylabel('BER (%)'); legend('no AGC', 'with AGC');
title('Fixed-point receiver, 12 dB, 10 packets per level');
savefig_('plot10_agc_ber.png');

% plot11: input word length (test_fxInput)
figure('position', [100 100 1100 420]);
subplot(1,2,1);
plot(8:16, [37.9 43.9 49.9 56.0 62.0 67.9 74.1 80.1 86.0], 'o-'); grid on;
xlabel('word length W (bits)'); ylabel('SQNR (dB)'); title('Input quantization');
subplot(1,2,2);
W = [4 5 6 8 10 12];
semilogy(W, [3.38e-2 2.53e-2 2.21e-2 2.14e-2 2.06e-2 2.06e-2], 'o-', ...
         W, [1.24e-3 6.91e-4 6.07e-4 6.07e-4 3.77e-4 3.77e-4], 's-'); grid on;
xlabel('word length W (bits)'); ylabel('BER'); title('BER against input word length');
legend('4 dB', '6 dB');
savefig_('plot11_fx_input.png');

% plot12: correlator word length at 10 dB (test_fxCorr)
Wp = [6 8 10 12 14 16];
figure('position', [100 100 1100 420]);
subplot(1,2,1);
semilogy(Wp, [46.687 4.160 3.045 2.956 2.956 2.954], 'o-', Wp, 2.955*ones(1,6), 'k--'); grid on;
xlabel('Wp (bits)'); ylabel('RMS error (kHz)'); title('Coarse CFO correlator'); legend('fixed', 'float');
subplot(1,2,2);
semilogy(Wp, [11.976 2.246 2.001 1.998 1.997 1.997], 'o-', Wp, 1.997*ones(1,6), 'k--'); grid on;
xlabel('Wp (bits)'); ylabel('RMS error (kHz)'); title('Fine CFO correlator'); legend('fixed', 'float');
savefig_('plot12_fx_correlator.png');

% plot13: phase estimation error (test_fxAngle)
K = [6 8 10 12 14];
figure; semilogy(K, [1.8844 0.5660 0.2145 0.2714 0.2714], 'o-', ...
                 K, [1.7806 0.4518 0.1167 0.0346 0.0217], 's-'); grid on;
xlabel('CORDIC iterations K'); ylabel('maximum angle error (degrees)');
legend('Wa = 12', 'Wa = 16'); title('Fixed-point phase estimation');
savefig_('plot13_fx_angle.png');

% plot14: float against fixed (test_fxReceiver); zero errors shown as 3/N
s = [4 6 8 10];  N = 95520;
figure; semilogy(s, max([1548 20 0 0], 3)/N, 'o-', s, max([1561 20 0 0], 3)/N, 'x--'); grid on;
xlabel('SNR (dB)'); ylabel('BER'); legend('float', 'fixed');
title('Float and fixed (no errors: 95% upper bound)');
savefig_('plot14_float_vs_fixed_ber.png');

fprintf('Saved plot6 to plot14 in results/\n');
