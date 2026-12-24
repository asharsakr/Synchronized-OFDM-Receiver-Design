function [H, noiseVar] = estimateChannel(r, dLTF, p, shift)
% LTF channel estimate: average the FFTs of the two identical LTF symbols and divide by
% the known LTF.  H is a 64x1 vector indexed by FFT bin, p.toBin(k) for subcarrier k;
% unused subcarriers are zero.  shift moves the FFT windows (use the value from cpTiming
% so the LTF and the data symbols use the same window).  noiseVar is the per-subcarrier
% noise variance estimated from the difference of the two LTF symbols.
if nargin < 4, shift = 0; end
r = r(:);
i1 = dLTF + shift + (0:p.Nfft-1).';
assert(i1(1) >= 1 && i1(end) + p.Nfft <= numel(r), 'estimateChannel: LTF window outside the signal');
Y1 = fft(r(i1)) / p.scale;
Y2 = fft(r(i1 + p.Nfft)) / p.scale;
Lf = zeros(p.Nfft,1);  Lf(p.toBin(-26:26)) = p.L;
used = p.toBin([-26:-1, 1:26]);
H = zeros(p.Nfft,1);
H(used) = 0.5*(Y1(used) + Y2(used)) ./ Lf(used);
noiseVar = mean(abs(Y1(used) - Y2(used)).^2) / 2;
end
