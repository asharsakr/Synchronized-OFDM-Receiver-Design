function test_fixed_nco()
% Check NCO sign, phase accumulation, quantization, and overflow reporting.
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(root, fullfile(root,'fixed'));
p = params();
ideal = struct('phaseBits',32,'inI',4,'inF',32, ...
               'oscI',1,'oscF',32,'outI',4,'outF',32);
n = (0:1023).';

fprintf('\n== ncoFixed ==\n');
for cfo = [250e3 -125e3]
    x = exp(1j*2*pi*cfo*n/p.fs);
    [y, phase, info] = ncoFixed(x, cfo, p, ideal);
    check(sprintf('CFO %+g Hz is removed with the correct sign', cfo), ...
          max(abs(y - 1)) < 1e-6);
    check(sprintf('phase accumulator wraps and stays in [0,1) for %+g Hz', cfo), ...
          all(phase >= 0 & phase < 1) && info.phaseIncrementCycles >= 0);
    check(sprintf('ideal NCO has no overflow for %+g Hz', cfo), info.nOvf == 0);
end

x = [10; 0; -10];
[~, ~, ov] = ncoFixed(x, 0, p, struct('inI',1,'inF',4));
check('input saturation is counted', ov.nOvf > 0);
fprintf('\n');
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
