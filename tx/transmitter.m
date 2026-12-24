function [tx, info] = transmitter(bits, p)
% IEEE 802.11a transmitter without a SIGNAL symbol.
%   bits : p.psduBytes*8 payload bits
%   tx   : column vector, STF (160) + LTF (160) + p.numSymbols * 80 samples, unit average power
%   info : ground truth for tests (1-based sample positions)
bits = double(bits(:));
assert(numel(bits) == 8*p.psduBytes, 'transmitter: expected %d payload bits', 8*p.psduBytes);

% DATA field: SERVICE + PSDU + tail + pad (17.3.5.3)
nPayloadEnd = p.serviceBits + 8*p.psduBytes;
data = [zeros(p.serviceBits,1); bits; zeros(p.tailBits + p.padBits, 1)];

% Scramble, then force the 6 tail bits back to zero (17.3.5.4)
scr = scrambleBits(data, p.scramblerInit);
scr(nPayloadEnd + (1:p.tailBits)) = 0;

% Encode and interleave symbol by symbol
coded  = convEncode(scr);
cbits  = reshape(coded, p.Ncbps, p.numSymbols);
ibits  = zeros(size(cbits));
for n = 1:p.numSymbols
    ibits(:,n) = interleaveBits(cbits(:,n), p.Ncbps, p.Nbpsc);
end

% Map to constellation points: 48 per OFDM symbol
dsym = reshape(mapBits(ibits(:), p.Nbpsc), numel(p.dataSc), p.numSymbols);

% Data OFDM symbols with cyclic prefix; pilot polarity p_n uses p.pilotPolarity(n+1)
dataSamples = zeros(p.Nsym * p.numSymbols, 1);
for n = 1:p.numSymbols
    X = zeros(p.Nfft, 1);
    X(p.toBin(p.dataSc)) = dsym(:,n);
    X(p.toBin(p.pilotSc)) = p.pilotVal(:) * p.pilotPolarity(n+1);
    x = ifft(X) * p.scale;
    dataSamples((n-1)*p.Nsym + (1:p.Nsym)) = [x(end-p.Ncp+1:end); x];
end

% Preamble (17.3.3)
Xs = zeros(p.Nfft,1);  Xs(p.toBin(-26:26)) = p.S;
xs = ifft(Xs) * p.scale;
stf = [xs; xs; xs(1:32)];                         % 10 short symbols of 16 samples

Xl = zeros(p.Nfft,1);  Xl(p.toBin(-26:26)) = p.L;
xl = ifft(Xl) * p.scale;
ltf = [xl(end-p.Ngi2+1:end); xl; xl];             % GI2 (32) + two 64-sample symbols

tx = [stf; ltf; dataSamples];

% Ground truth
info.payloadBits  = bits;
info.scrambled    = scr;
info.coded        = coded;
info.dataSymbols  = dsym;                         % 48 x numSymbols
info.stfStart     = 1;
info.ltfStart     = p.Nstf + p.Ngi2 + 1;          % first 64-sample LTF symbol (193)
info.dataStart    = p.Nstf + p.Nltf + 1;          % start of CP of data symbol 1 (321)
info.fftStarts    = info.dataStart + p.Ncp + p.Nsym*(0:p.numSymbols-1).';  % first FFT sample of each symbol
info.length       = numel(tx);
end
