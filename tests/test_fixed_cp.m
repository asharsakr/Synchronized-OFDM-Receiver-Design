function test_fixed_cp()
% Unit tests for the fixed-point CP timing (cpTimingFixed) against cpTiming.
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();  rng(12);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
[tx, info] = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
ideal = struct('inF',40,'pF',40,'eF',40,'divF',40,'sumF',40,'pI',12,'eI',12,'sumI',12,'metric','abs');

fprintf('\n== cpTimingFixed ==\n');
r = tempChannel(tx, p, struct('delay', 37));  dL = 37 + info.ltfStart;
[ds, sh, ci] = cpTiming(r, dL, p);
[dsx, shx, cix] = cpTimingFixed(r, dL, p, ideal);
check('ideal word lengths reproduce the floating-point result (flat, noise-free)', ...
      abs(cix.center - ci.center) < 1e-9 && shx == sh && isequal(dsx, ds));
r5 = tempChannel(tx, p, struct('delay', 60, 'taps', taps5, 'snrDb', 10));  dL5 = 60 + info.ltfStart;
[~, sh5, ci5] = cpTiming(r5, dL5, p);
[~, sh5x, ci5x] = cpTimingFixed(r5, dL5, p, ideal);
check('ideal word lengths reproduce the floating-point result (5-tap, 10 dB)', abs(ci5x.center - ci5.center) < 1e-9 && sh5x == sh5);

[dsb, shb, cib] = cpTimingFixed(r, dL, p);
check('baseline (s3.4, s7.8, s8.8, s1.8, s7.10, |Re|+|Im|): shift -5 on a clean flat channel', shb == -5);
check('baseline: window starts equal the floating-point ones', isequal(dsb, ds));
check('baseline: no overflow on a clean packet', cib.nOvf == 0);
rc = tempChannel(tx, p, struct('delay', 60, 'taps', taps5));
[~, shc] = cpTimingFixed(rc, dL5, p);
check('baseline: 5-tap noise-free, chosen shift lies in the ISI-free range -12...0', shc >= -12 && shc <= 0);

fprintf('      AWGN, 5-tap channel, 40 trials per SNR:\n');
allOk = true;
for snr = [0 5 10]
    dc = 0;  out = 0;
    for t = 1:40
        dly = randi([0 300]);
        r = tempChannel(tx, p, struct('delay', dly, 'taps', taps5, 'snrDb', snr));  d0 = dly + info.ltfStart;
        [~, ~, cf] = cpTiming(r, d0, p);  [~, sx, cx] = cpTimingFixed(r, d0, p);
        dc = dc + abs(cx.center - cf.center) / 40;  out = out + (sx < -12 || sx > 0);
    end
    fprintf('      SNR %2d dB: mean |centre difference| = %.2f samples, shifts outside -12...0: %d\n', snr, dc, out);
    allOk = allOk && dc < 0.5 && out == 0;
end
check('baseline: mean centre difference < 0.5 sample and every shift valid at 0, 5, 10 dB', allOk);

[~, sn, cn] = cpTimingFixed(r5, dL5, p, struct('norm', 'none', 'sumI', 14));
check('without normalization (no division), the shift is still valid', sn >= -12 && sn <= 0 && cn.nOvf == 0);

[~, ss, cs] = cpTimingFixed(r5, dL5, p, struct('pI', 4, 'eI', 5, 'ovf', 'saturate'));
[~, sw, cw] = cpTimingFixed(r5, dL5, p, struct('pI', 4, 'eI', 5, 'ovf', 'wrap'));
fprintf('      too few integer bits (P +/-16, E +/-32): saturate -> shift %d, wrap -> shift %d (float %d)\n', ss, sw, sh5);
check('too few integer bits are caught by the overflow counter', cs.nOvf > 0 && cw.nOvf > 0);
fprintf('\n');
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
