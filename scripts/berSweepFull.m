function res = berSweepFull(snrList, cfg)
% BER versus SNR for the complete receiver, floating point versus fully fixed point
% (receiver vs receiverFixed): the Day-4 "combine the fixed-point parts" comparison.
% Same packet, same channel draw, fed to both receivers, so the two BER curves are paired,
% not independent runs. A lost packet (not detected, or the receiver errors out) counts as
% half its bits wrong, for both receivers independently.
%   snrList : SNR in dB = mean signal power / noise variance per time-domain sample
%   cfg.taps        channel taps (default the 5-tap test channel, not flat: AWGN alone
%                   does not exercise the channel estimator/equalizer this sweep is about)
%   cfg.method      'zf' or 'mmse' (used by both receivers)
%   cfg.minErrors   stop an SNR point after this many fixed-point bit errors (default 100)
%   cfg.minPackets  but not before this many packets                        (default 10)
%   cfg.maxPackets  ... or after this many packets                          (default 50)
%   cfg.cfoHz       residual CFO applied by the channel                     (default 0)
%   cfg.seed        random seed
%   cfg.tag         suffix for the saved file names, e.g. 'cfo150k' saves
%                   results/full_fixed_ber_cfo150k.mat/.png instead of
%                   overwriting results/full_fixed_ber.mat/.png. Default '' (no suffix).
% Saves results/full_fixed_ber[_tag].mat and results/full_fixed_ber[_tag].png.
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
if nargin < 2, cfg = struct(); end
d = struct('taps', [1, 0.6+0.2j, 0.4, -0.3j, 0.2], 'method', 'zf', 'minErrors', 100, ...
           'maxPackets', 50, 'minPackets', 10, 'cfoHz', 0, 'seed', 1, 'tag', '');
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(cfg, f{i}), cfg.(f{i}) = d.(f{i}); end, end
rng(cfg.seed);
nS = numel(snrList);
res.snr = snrList(:);
res.bitsFloat = zeros(nS,1);   res.errorsFloat = zeros(nS,1);  res.berFloat = zeros(nS,1);
res.bitsFixed = zeros(nS,1);   res.errorsFixed = zeros(nS,1);  res.berFixed = zeros(nS,1);
res.packets = zeros(nS,1);     res.badPacketsFloat = zeros(nS,1);  res.badPacketsFixed = zeros(nS,1);
res.lostFloat = zeros(nS,1);   res.lostFixed = zeros(nS,1);
res.nOvf = zeros(nS,1);        res.ubFloat = zeros(nS,1);  res.ubFixed = zeros(nS,1);
opts = struct('method', cfg.method);

for k = 1:nS
    while res.packets(k) < cfg.maxPackets && ...
          (res.errorsFixed(k) < cfg.minErrors || res.packets(k) < cfg.minPackets)
        bits = randi([0 1], 8*p.psduBytes, 1);
        tx = transmitter(bits, p);
        c = struct('delay', randi([0 300]), 'taps', cfg.taps, 'snrDb', snrList(k), 'cfoHz', cfg.cfoHz);
        r = channel(tx, p, c);

        try,   bf = receiver(r, p, opts);      catch, bf = [];  end
        try,   [bx, ox] = receiverFixed(r, p, opts);  catch, bx = []; ox = struct('nOvf', 0); end

        if numel(bf) == numel(bits), nef = sum(bf ~= bits);  lf = 0;
        else,                        nef = numel(bits)/2;    lf = 1;  end
        if numel(bx) == numel(bits), nex = sum(bx ~= bits);  lx = 0;
        else,                        nex = numel(bits)/2;    lx = 1;  end

        res.errorsFloat(k) = res.errorsFloat(k) + nef;
        res.errorsFixed(k) = res.errorsFixed(k) + nex;
        res.bitsFloat(k)   = res.bitsFloat(k)   + numel(bits);
        res.bitsFixed(k)   = res.bitsFixed(k)   + numel(bits);
        res.packets(k)     = res.packets(k) + 1;
        res.badPacketsFloat(k) = res.badPacketsFloat(k) + (nef > 0);
        res.badPacketsFixed(k) = res.badPacketsFixed(k) + (nex > 0);
        res.lostFloat(k) = res.lostFloat(k) + lf;
        res.lostFixed(k) = res.lostFixed(k) + lx;
        res.nOvf(k) = res.nOvf(k) + ox.nOvf;
    end
    res.berFloat(k) = res.errorsFloat(k) / res.bitsFloat(k);
    res.berFixed(k) = res.errorsFixed(k) / res.bitsFixed(k);
    res.ubFloat(k)  = berUpperBound(res.bitsFloat(k), res.errorsFloat(k));
    res.ubFixed(k)  = berUpperBound(res.bitsFixed(k), res.errorsFixed(k));
    fprintf(['SNR %5.1f dB: %d packets, float %d/%d errs (BER %.2e), ' ...
             'fixed %d/%d errs (BER %.2e), lost fl/fx %d/%d, overflows %d\n'], ...
        snrList(k), res.packets(k), res.errorsFloat(k), res.bitsFloat(k), ...
        max(res.berFloat(k), res.ubFloat(k)*(res.errorsFloat(k)==0)), ...
        res.errorsFixed(k), res.bitsFixed(k), ...
        max(res.berFixed(k), res.ubFixed(k)*(res.errorsFixed(k)==0)), ...
        res.lostFloat(k), res.lostFixed(k), res.nOvf(k));
end

outDir = fullfile(root, 'results');
if ~exist(outDir, 'dir'), mkdir(outDir); end
if isempty(cfg.tag), suffix = '';  else, suffix = ['_' cfg.tag]; end
matFile = fullfile(outDir, ['full_fixed_ber' suffix '.mat']);
pngFile = fullfile(outDir, ['full_fixed_ber' suffix '.png']);
save(matFile, 'res', 'cfg');
figure('visible', 'off');
shownFloat = res.berFloat;  noF = res.errorsFloat == 0;  shownFloat(noF) = res.ubFloat(noF);
shownFixed = res.berFixed;  noX = res.errorsFixed == 0;  shownFixed(noX) = res.ubFixed(noX);
semilogy(res.snr, shownFloat, 'ko--', res.snr, shownFixed, 'bs-');
grid on;  xlabel('SNR (dB)');
ylabel('BER (zero-error points show approximate 95% upper bound)');
legend('floating point', 'fully fixed point', 'Location', 'southwest');
title('Complete receiver: floating vs fully fixed point');
print(pngFile, '-dpng');
fprintf('Saved full-receiver fixed-vs-float results to %s\n', matFile);
end