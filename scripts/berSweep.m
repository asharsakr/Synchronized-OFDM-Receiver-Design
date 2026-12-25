function res = berSweep(snrList, cfg)
% BER versus SNR for the complete receiver (detection to Viterbi). A lost packet
% (not detected, or the receiver stops with an error) counts as half its bits wrong.
%   snrList : SNR in dB = mean signal power / noise variance per time-domain sample
%             (per-subcarrier SNR is 10*log10(64/52) = 0.9 dB higher)
%   cfg.taps         channel taps (default 1, AWGN only)
%   cfg.method       'zf' or 'mmse'
%   cfg.minErrors    stop an SNR point after this many bit errors   (default 100)
%   cfg.minPackets   but not before this many packets             (default 10)
%   cfg.maxPackets   ... or after this many packets                  (default 50)
%   cfg.cfoHz        residual CFO applied by the channel              (default 0)
%   cfg.seed         random seed
% Packets are random, with a random delay of 0..300 samples. Timing and CFO are estimated.
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
if nargin < 2, cfg = struct(); end
d = struct('taps', 1, 'method', 'zf', 'minErrors', 100, 'maxPackets', 50, 'minPackets', 10, 'cfoHz', 0, 'seed', 1);
f = fieldnames(d);
for i = 1:numel(f), if ~isfield(cfg, f{i}), cfg.(f{i}) = d.(f{i}); end, end
rng(cfg.seed);
nS = numel(snrList);
res.snr = snrList(:);  res.bits = zeros(nS,1);  res.errors = zeros(nS,1);
res.packets = zeros(nS,1);  res.badPackets = zeros(nS,1);  res.ber = zeros(nS,1);  res.ub = zeros(nS,1);
for k = 1:nS
    while res.packets(k) < cfg.maxPackets && (res.errors(k) < cfg.minErrors || res.packets(k) < cfg.minPackets)
        bits = randi([0 1], 8*p.psduBytes, 1);
        tx = transmitter(bits, p);
        c = struct('delay', randi([0 300]), 'taps', cfg.taps, 'snrDb', snrList(k), 'cfoHz', cfg.cfoHz);
        r = channel(tx, p, c);
        try
            b = receiver(r, p, struct('method', cfg.method));
        catch
            b = [];                          % e.g. false detection near the end
        end
        if numel(b) == numel(bits), ne = sum(b ~= bits);
        else, ne = numel(bits)/2; end
        res.errors(k)  = res.errors(k) + ne;
        res.bits(k)    = res.bits(k) + numel(bits);
        res.packets(k) = res.packets(k) + 1;
        res.badPackets(k) = res.badPackets(k) + (ne > 0);
    end
    res.ber(k) = res.errors(k) / res.bits(k);
    res.ub(k)  = berUpperBound(res.bits(k), res.errors(k));
    if res.errors(k) == 0
        fprintf('SNR %5.1f dB: %8d bits, %5d errors, BER < %.2e (95%% upper bound), %d/%d packets bad\n', snrList(k), res.bits(k), res.errors(k), res.ub(k), res.badPackets(k), res.packets(k));
    else
        fprintf('SNR %5.1f dB: %8d bits, %5d errors, BER = %.2e, %d/%d packets bad\n', snrList(k), res.bits(k), res.errors(k), res.ber(k), res.badPackets(k), res.packets(k));
    end
end
end
