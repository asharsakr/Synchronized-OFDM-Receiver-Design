% Fixed point step 4: CORDIC phase estimation.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(fullfile(root,'fixed'));
fs = 20e6;
th = linspace(-pi, pi, 2001);  th = th(2:end-1);
res = {'FAIL', 'PASS'};
fprintf('%s  zero input gives zero\n', res{(fxAngle(0) == 0)+1});
fprintf('\nMaximum error over all angles\n   K  Wa  angle(deg)  coarse(Hz)  fine(Hz)\n');
for Wa = [12 16]
    for K = [6 8 10 12 14]
        e = 0;
        for t = th
            d = fxAngle(1000*exp(1j*t), K, Wa) - t;
            e = max(e, abs(angle(exp(1j*d))));
        end
        fprintf('%4d %3d %10.4f %11.1f %9.1f\n', K, Wa, e*180/pi, e*fs/(2*pi*16), e*fs/(2*pi*64));
    end
end
