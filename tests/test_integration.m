% System tests 1, 3, 4, 5 and 7 on the integrated receiver (no noise).
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();
rng(5);
res = {'FAIL', 'PASS'};
nBits = 8*p.psduBytes;

%        test  delay  CFO (Hz)
cases = [1        0        0
         3      137        0
         3      912        0
         4        0   200e3
         4        0  -200e3
         5      421   232e3
         5      421  -232e3
         7      300   600e3
         7      300  -600e3];

for k = 1:size(cases,1)
    t = cases(k,1);  delay = cases(k,2);  f = cases(k,3);
    tb = randi([0 1], nBits, 1);
    r = channel(transmitter(tb, p), p, struct('delay', delay, 'cfoHz', f));
    [bits, out] = receiver(r, p);
    if ~out.found
        fprintf('FAIL  test %d: delay %4d, CFO %6.0f kHz: not detected\n', t, delay, f/1e3);
        continue;
    end
    errs = sum(bits(:) ~= tb);
    fprintf('%s  test %d: delay %4d, CFO %6.0f kHz: LTF %4d (true %4d), CFO error %.1f Hz, bit errors %d/%d\n', ...
        res{(errs == 0)+1}, t, delay, f/1e3, out.dLTF, delay+193, out.cfoHz - f, errs, nBits);
end
