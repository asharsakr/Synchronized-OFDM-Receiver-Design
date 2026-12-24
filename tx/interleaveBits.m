function out = interleaveBits(bits, Ncbps, Nbpsc)
% Block interleaver for one OFDM symbol (Clause 17.3.5.6, Eq. 15-17).
bits = bits(:);
assert(numel(bits) == Ncbps, 'interleaveBits: input must hold exactly Ncbps bits');
k = (0:Ncbps-1).';
i = (Ncbps/16) * mod(k, 16) + floor(k/16);
s = max(Nbpsc/2, 1);
j = s*floor(i/s) + mod(i + Ncbps - floor(16*i/Ncbps), s);
out = zeros(Ncbps, 1);
out(j+1) = bits(k+1);
end
