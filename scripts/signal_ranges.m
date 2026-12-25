% Largest and smallest values of the signals that will become fixed point (Student B).
% Run:  signal_ranges      Prints one table per test condition. Use it to choose word lengths.
here = fileparts(mfilename('fullpath'));  root = fullfile(here, '..');
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'));
p = params();  rng(5);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];
cases = {struct('delay',50,'taps',taps5,'snrDb',30), struct('delay',50,'taps',taps5,'snrDb',10), ...
         struct('delay',50,'taps',1,'snrDb',10)};
names = {'5-tap channel, 30 dB', '5-tap channel, 10 dB', 'flat channel, 10 dB'};
used = p.toBin([-26:-1, 1:26]);  binD = p.toBin(p.dataSc);

fprintf('NCO: phase step per sample at +/-625 kHz = %.4f rad (%.4f of a full turn)\n', 2*pi*625e3/p.fs, 625e3/p.fs);
fprintf('     at +/-100 kHz = %.4f rad; at 1 kHz = %.2e rad\n\n', 2*pi*100e3/p.fs, 2*pi*1e3/p.fs);

for k = 1:numel(cases)
    bits = randi([0 1], 8*p.psduBytes, 1);
    [tx, info] = transmitter(bits, p);
    r = tempChannel(tx, p, cases{k});
    [~, o] = backEnd(r, p);
    dLTF = o.dLTF;  N = p.numSymbols;

    % received samples
    pk = max([abs(real(r)); abs(imag(r))]);
    % LTF correlator (peak and noise floor)
    [~, li] = ltfTiming(r, p);
    cPeak = li.peak/2;  cFloor = median(li.metric)/2;
    % CP correlator at the nominal CP positions
    Pm = zeros(N,1);  Em = zeros(N,1);
    for m = 1:N
        d = dLTF + 2*p.Nfft + p.Nsym*(m-1) + (0:p.Ncp-1);
        a = r(d);  b = r(d + p.Nfft);
        Pm(m) = abs(sum(b .* conj(a)));  Em(m) = 0.5*(sum(abs(a).^2) + sum(abs(b).^2));
    end
    % FFT output, channel estimate, equalizer output
    Y = zeros(numel(binD), N);
    for m = 1:N, F = fft(r(o.dSym(m) + (0:63))) / p.scale;  Y(:,m) = F(binD); end
    Hm = abs(o.H(used));
    eq = o.eq(:);

    fprintf('=== %s ===\n', names{k});
    fprintf('%-34s %12s %12s\n', 'signal', 'largest', 'smallest');
    row = @(n, hi, lo) fprintf('%-34s %12.4g %12.4g\n', n, hi, lo);
    row('received sample, max(|I|,|Q|)', pk, 0);
    row('received sample power (mean |r|^2)', mean(abs(r).^2), 0);
    row('LTF correlation |c| (peak / noise median)', cPeak, cFloor);
    row('CP correlation |P| (largest / smallest)', max(Pm), min(Pm));
    row('CP window energy E (largest / smallest)', max(Em), min(Em));
    row('FFT output, max(|Re|,|Im|)', max([abs(real(Y(:))); abs(imag(Y(:)))]), 0);
    row('channel estimate |H| (largest / smallest)', max(Hm), min(Hm));
    row('1/|H| (largest / smallest)', 1/min(Hm), 1/max(Hm));
    row('equalizer output, max(|Re|,|Im|)', max([abs(real(eq)); abs(imag(eq))]), 0);
    w = abs(o.H(binD)).^2;  soft = real(o.eq) .* w;
    row('soft value Re(x)*|H|^2 (largest)', max(abs(soft(:))), 0);
    fprintf('\n');
end
fprintf('Rule of thumb: integer bits = ceil(log2(largest)) plus 1 sign bit;\n');
fprintf('quantization SNR is about 6.02 dB per fractional-bit-limited bit, so 10 fractional bits give about 60 dB.\n');
