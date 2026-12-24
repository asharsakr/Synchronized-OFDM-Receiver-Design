function out = deinterleaveBits(x, Ncbps, Nbpsc)
% Inverse of interleaveBits; works on bits or soft values.
x = x(:);
k = (0:Ncbps-1).';
i = (Ncbps/16) * mod(k, 16) + floor(k/16);
s = max(Nbpsc/2, 1);
j = s*floor(i/s) + mod(i + Ncbps - floor(16*i/Ncbps), s);
out = x(j+1);
end
