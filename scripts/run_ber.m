% BER versus SNR for the complete receiver: AWGN, and a 5-tap multipath channel (zero-forcing vs MMSE).
% Raise cfg.maxPackets for smoother curves (each packet carries 4776 bits and takes about 0.5 s).
here = fileparts(mfilename('fullpath'));
addpath(here);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
cfg = struct('maxPackets', 50, 'minErrors', 100);

fprintf('--- AWGN, zero-forcing ---\n');
awgn = berSweep(0:1:8, cfg);
fprintf('--- 5-tap multipath, zero-forcing ---\n');
cfg.taps = taps5;  cfg.method = 'zf';
mpZF = berSweep(2:2:14, cfg);
fprintf('--- 5-tap multipath, MMSE ---\n');
cfg.method = 'mmse';
mpMMSE = berSweep(2:2:14, cfg);

save(fullfile(here, '..', 'results', 'ber_results.mat'), 'awgn', 'mpZF', 'mpMMSE');
try
    figure('visible', 'off');
    semilogy(awgn.snr, max(awgn.ber, awgn.ub.*(awgn.errors==0)), 'o-', 'LineWidth', 1.5); hold on;
    semilogy(mpZF.snr, max(mpZF.ber, mpZF.ub.*(mpZF.errors==0)), 's-', 'LineWidth', 1.5);
    semilogy(mpMMSE.snr, max(mpMMSE.ber, mpMMSE.ub.*(mpMMSE.errors==0)), '^-', 'LineWidth', 1.5);
    grid on; xlabel('SNR per sample (dB)'); ylabel('BER');
    legend('AWGN, ZF', '5-tap, ZF', '5-tap, MMSE', 'Location', 'southwest');
    title('QPSK, rate 1/2 (points with no errors show the 95% upper bound)');
    print(fullfile(here, '..', 'results', 'ber_vs_snr.png'), '-dpng');
catch err
    fprintf('Plot not saved: %s\n', err.message);
end
