function [rxf, cfoF] = fineCFO(rxc, dLTF, p)
% Fine (residual) CFO estimate from the two LTF symbols, and compensation.
%   rxc    signal after coarse CFO correction
%   dLTF   first sample of LTF symbol 1 (not of its guard interval)
%   cfoF   estimate in Hz, unambiguous within +/- fs/128 = 156.25 kHz
rxc = rxc(:);  N = p.Nfft;
assert(dLTF >= 1 && dLTF + 2*N - 1 <= numel(rxc), 'fineCFO: LTF outside signal');
i = (dLTF + (0:N-1)).';
P = sum(rxc(i+N) .* conj(rxc(i)));
cfoF = p.fs/(2*pi*N) * angle(P);

n = (0:numel(rxc)-1).';
rxf = rxc .* exp(-1j*2*pi*cfoF*n/p.fs);
end
