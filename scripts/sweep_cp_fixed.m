function res = sweep_cp_fixed(nTrials)
% Word-length sweeps for the fixed-point CP timing (cpTimingFixed) against cpTiming.
% Channel: 5-tap multipath (valid FFT window shifts are -12 ... 0), random delay, known dLTF.
% For each setting and SNR the table gives
%   out   = trials whose chosen shift lies outside the ISI-free range -12...0
%   dctr  = mean |centre(fixed) - centre(float)| in samples (accuracy of the timing metric)
if nargin < 1, nTrials = 100; end
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();  rng(31);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
snrs = [0 5 10];
[tx, info] = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
sig = cell(numel(snrs), nTrials);  dL = zeros(numel(snrs), nTrials);
ctrF = zeros(numel(snrs), nTrials);  outF = zeros(1, numel(snrs));
for s = 1:numel(snrs)
    for t = 1:nTrials
        dly = randi([0 300]);
        sig{s,t} = tempChannel(tx, p, struct('delay', dly, 'taps', taps5, 'snrDb', snrs(s)));
        dL(s,t) = dly + info.ltfStart;
        [~, sh, ci] = cpTiming(sig{s,t}, dL(s,t), p);
        ctrF(s,t) = ci.center;  outF(s) = outF(s) + (sh < -12 || sh > 0);
    end
end
fprintf('Floating point: shifts outside -12...0 of %d:  0 dB: %d   5 dB: %d   10 dB: %d\n\n', nTrials, outF);

res = struct();
hdr = @(t, v) fprintf('--- %s ---\n  %-6s | out at 0/5/10 dB | dctr at 0/5/10 dB | overflows/run\n', t, v);
row = @(lab, o, dc, ov) fprintf('  %-6s | %4d %4d %4d    | %.2f %.2f %.2f     | %.0f\n', lab, o, dc, ov);

hdr('Input fractional bits (input s3.F); everything else default', 'F');
for F = [0 1 2 4 8]
    [o, dc, ov] = evalCfg(struct('inF', F), sig, dL, ctrF, p);  row(sprintf('%d', F), o, dc, ov);
end
fprintf('\n');
hdr('Correlator fractional bits (P and E, s7.F / s8.F): truncation (floor) versus rounding (nearest)', 'F');
for F = [0 2 4 8]
    [o1, d1, v1] = evalCfg(struct('pF', F, 'eF', F, 'accRnd', 'floor'), sig, dL, ctrF, p);
    [o2, d2, v2] = evalCfg(struct('pF', F, 'eF', F, 'accRnd', 'nearest'), sig, dL, ctrF, p);
    row(sprintf('%d fl', F), o1, d1, v1);  row(sprintf('%d nr', F), o2, d2, v2);
end
fprintf('\n');
hdr('Correlator integer bits (P: s I, E: s I+1): saturate versus wrap', 'I');
for I = [4 5 6 7]
    [o1, d1, v1] = evalCfg(struct('pI', I, 'eI', I+1, 'ovf', 'saturate'), sig, dL, ctrF, p);
    [o2, d2, v2] = evalCfg(struct('pI', I, 'eI', I+1, 'ovf', 'wrap'), sig, dL, ctrF, p);
    row(sprintf('%d sat', I), o1, d1, v1);  row(sprintf('%d wrap', I), o2, d2, v2);
end
fprintf('\n');
hdr('Normalization: quotient fractional bits (s1.F), or no normalization', 'divF');
for F = [1 2 4 8]
    [o, dc, ov] = evalCfg(struct('divF', F), sig, dL, ctrF, p);  row(sprintf('%d', F), o, dc, ov);
end
[o, dc, ov] = evalCfg(struct('norm', 'none', 'sumI', 14), sig, dL, ctrF, p);  row('none', o, dc, ov);
fprintf('\n');
hdr('Metric with ideal word lengths: exact magnitude versus |Re|+|Im|', 'metric');
big = struct('inF',40,'pF',40,'eF',40,'divF',40,'sumF',40,'pI',12,'eI',12,'sumI',12);
c1 = big;  c1.metric = 'abs';  c2 = big;  c2.metric = 'l1';
[o, dc, ov] = evalCfg(c1, sig, dL, ctrF, p);  row('abs', o, dc, ov);
[o, dc, ov] = evalCfg(c2, sig, dL, ctrF, p);  row('l1', o, dc, ov);
end

function [out, dctr, ovf] = evalCfg(cfg, sig, dL, ctrF, p)
[nS, nT] = size(sig);  out = zeros(1,nS);  dctr = zeros(1,nS);  ovf = 0;
for s = 1:nS
    for t = 1:nT
        [~, sh, ci] = cpTimingFixed(sig{s,t}, dL(s,t), p, cfg);
        out(s) = out(s) + (sh < -12 || sh > 0);
        dctr(s) = dctr(s) + abs(ci.center - ctrF(s,t)) / nT;
        ovf = ovf + ci.nOvf / (nS*nT);
    end
end
end
