% Fixed point step 3: coarse and fine CFO correlators (angle still floating point).
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();
rng(8);
tx = transmitter(randi([0 1], 8*p.psduBytes, 1), p);
tx = tx(1:800);
delay = 300;  d0 = delay + 1;                 % known start
Wps = [0 6 8 10 12 14 16];                    % 0 = floating point
snrs = [5 10 20 Inf];  trials = 500;
names = {'Coarse (96 terms, lag 16)', 'Fine (64 terms, lag 64)'};
start = [d0+32, d0+192];  len = [96 64];  lag = [16 64];  cfo = [232e3 20e3];

for j = 1:2
    fprintf('\n%s, CFO = %g kHz: RMS error (kHz)\n', names{j}, cfo(j)/1e3);
    fprintf('  Wp  Wacc     5 dB    10 dB    20 dB  noiseless\n');
    e = zeros(numel(Wps), numel(snrs));
    for s = 1:numel(snrs)
        for t = 1:trials
            r = channel(tx, p, struct('delay', delay, 'cfoHz', cfo(j), 'snrDb', snrs(s)));
            i = start(j) + (0:len(j)-1).';
            for k = 1:numel(Wps)
                if Wps(k) == 0, P = sum(r(i+lag(j)) .* conj(r(i)));
                else,           P = fxCorr(r, start(j), len(j), lag(j), 10, Wps(k)); end
                est = p.fs/(2*pi*lag(j)) * angle(P);
                e(k,s) = e(k,s) + (est - cfo(j))^2;
            end
        end
    end
    e = sqrt(e/trials)/1e3;
    for k = 1:numel(Wps)
        if Wps(k) == 0, fprintf('float    -'); else, fprintf('%4d  %4d', Wps(k), Wps(k)+ceil(log2(len(j)))); end
        fprintf('  %7.3f', e(k,:));  fprintf('\n');
    end
end
