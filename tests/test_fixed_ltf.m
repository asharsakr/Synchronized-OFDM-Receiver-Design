function test_fixed_ltf()
% Unit tests for the quantizer and the fixed-point LTF correlator.
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();  rng(9);

fprintf('\n== quantize ==\n');
check('0.3 in s3.2 (step 0.25) rounds to 0.25', quantize(0.3,3,2) == 0.25);
check('-0.3 rounds to -0.25', quantize(-0.3,3,2) == -0.25);
check('floor mode truncates 0.49 to 0.25', quantize(0.49,3,2,'floor') == 0.25 && quantize(-0.01,3,2,'floor') == -0.25);
check('range of s3.2 is -8 ... 7.75', quantize(-100,3,2) == -8 && quantize(100,3,2) == 7.75);
check('wrap: 8 becomes -8, 9 becomes -7', quantize(8,3,2,'nearest','wrap') == -8 && quantize(9,3,2,'nearest','wrap') == -7);
[~, n] = quantize([1 9 -9 3], 3, 2);
check('overflow counter counts values outside the range', n == 2);
z = quantize(0.3 - 9j, 3, 2);
check('complex values are quantized in both parts', real(z) == 0.25 && imag(z) == -8);
x = randn(1, 1e5);  e = quantize(x, 3, 8) - x;
check('quantization noise power equals step^2/12 within 5%', abs(mean(e.^2) / (2^-16/12) - 1) < 0.05);

fprintf('\n== ltfTimingFixed ==\n');
[tx, info] = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
ideal = struct('inF',40,'refF',40,'accF',40,'accI',10,'metric','abs');
ok = true;  ok2 = true;  ok3 = true;  ovfTotal = 0;
for dly = [0 7 100 299]
    r = tempChannel(tx, p, struct('delay', dly));  r = r(1:800);
    d0 = ltfTiming(r, p);
    [d1, i1] = ltfTimingFixed(r, p, ideal);
    [d2, i2] = ltfTimingFixed(r, p);
    ok = ok && d1 == d0;  ok2 = ok2 && d2 == dly + info.ltfStart;  ovfTotal = ovfTotal + i2.nOvf;
end
check('ideal word lengths and |c| metric reproduce the floating-point result', ok);
check('baseline (s3.8, s1.8, s7.16, |Re|+|Im|) is exact without noise', ok2);
check('baseline accumulator never overflows on a clean packet', ovfTotal == 0);

fprintf('      AWGN comparison, 200 trials each (delay random 0..300):\n');
snrs = [0 5 10];  okN = true;
for s = snrs
    wf = 0;  wx = 0;
    for t = 1:200
        dly = randi([0 300]);
        r = tempChannel(tx, p, struct('delay', dly, 'snrDb', s));  r = r(1:800);
        truth = dly + info.ltfStart;
        wf = wf + (ltfTiming(r, p) ~= truth);
        wx = wx + (ltfTimingFixed(r, p) ~= truth);
    end
    fprintf('      SNR %2d dB: floating %d wrong, fixed %d wrong\n', s, wf, wx);
    okN = okN && (wx <= wf + 2);
end
check('baseline fixed point is within 2 errors of floating point at 0, 5, 10 dB', okN);

fprintf('      Overflow: accumulator with 4 integer bits (range +/-16, peak is about 65):\n');
r = tempChannel(tx, p, struct('delay', 80));  r = r(1:800);
[ds, is] = ltfTimingFixed(r, p, struct('accI', 4, 'ovf', 'saturate'));
[dw, iw] = ltfTimingFixed(r, p, struct('accI', 4, 'ovf', 'wrap'));
fprintf('      saturate: dLTF %d (truth %d), %d overflows;  wrap: dLTF %d, %d overflows\n', ds, 80 + info.ltfStart, is.nOvf, dw, iw.nOvf);
check('too few integer bits are detected by the overflow counter', is.nOvf > 0 && iw.nOvf > 0);
fprintf('\n');
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
