% Unit tests for channel.m, one impairment at a time.
root = fullfile(fileparts(mfilename('fullpath')), '..');
addpath(root, fullfile(root,'channel'));
p = params();
rng(1);
N = 20000;
s = (randn(N,1) + 1j*randn(N,1)) / sqrt(2);     % known test signal
res = {'FAIL', 'PASS'};

% 1. No impairments
r = channel(s, p, struct('tail', 0));
ok = max(abs(r - s)) < 1e-12;
fprintf('%s  ideal: output equals input\n', res{ok+1});

% 2. Delay
r = channel(s, p, struct('delay', 137, 'tail', 0));
ok = numel(r) == N+137 && all(r(1:137) == 0) && max(abs(r(138:end) - s)) < 1e-12;
fprintf('%s  delay: packet starts at sample 138\n', res{ok+1});

% 3. CFO (positive and negative)
for cfo = [100e3 -100e3]
    r = channel(s, p, struct('cfoHz', cfo, 'tail', 0));
    est = angle(sum((r(2:end)./s(2:end)) .* conj(r(1:end-1)./s(1:end-1)))) * p.fs/(2*pi);
    ok = abs(est - cfo) < 1;
    fprintf('%s  CFO: set %.0f Hz, measured %.1f Hz\n', res{ok+1}, cfo, est);
end

% 4. SNR
for snr = [0 10 20]
    r = channel(s, p, struct('snrDb', snr, 'tail', 0));
    meas = 10*log10(mean(abs(s).^2) / mean(abs(r - s).^2));
    ok = abs(meas - snr) < 0.2;
    fprintf('%s  SNR: set %d dB, measured %.2f dB\n', res{ok+1}, snr, meas);
end

% 5. Multipath
h = [1; 0.5j; 0.25];
r = channel([1; zeros(9,1)], p, struct('taps', h, 'tail', 0));
ok = max(abs(r(1:3) - h)) < 1e-12 && all(abs(r(4:end)) < 1e-12);
fprintf('%s  multipath: impulse returns the taps\n', res{ok+1});
