function d = mapBits(bits, Nbpsc)
% Gray-coded constellation mapping with normalization (Clause 17.3.5.7, Tables 81-84).
% b0 is the earliest bit and sets I; the next bits set Q. Nbpsc = 1, 2 or 4.
bits = double(bits(:));
assert(mod(numel(bits), Nbpsc) == 0, 'mapBits: bit count must be a multiple of Nbpsc');
B = reshape(bits, Nbpsc, []).';
switch Nbpsc
    case 1                                   % BPSK
        d = 2*B(:,1) - 1;
    case 2                                   % QPSK, Kmod = 1/sqrt(2)
        d = ((2*B(:,1) - 1) + 1j*(2*B(:,2) - 1)) / sqrt(2);
    case 4                                   % 16-QAM, Kmod = 1/sqrt(10)
        lut = [-3; -1; 3; 1];                % index 2*b0+b1+1: 00,01,10,11
        d = (lut(2*B(:,1) + B(:,2) + 1) + 1j*lut(2*B(:,3) + B(:,4) + 1)) / sqrt(10);
    otherwise
        error('mapBits: Nbpsc must be 1, 2 or 4');
end
end
