function p = params()
% Shared parameters. Clause and table numbers refer to the IEEE 802.11a supplement.

% Timing (Table 79)
p.fs = 20e6;  p.Nfft = 64;  p.Ncp = 16;  p.Nsym = 80;
p.Ngi2 = 32;  p.Nshort = 16;  p.Nstf = 160;  p.Nltf = 160;

% Subcarriers (17.3.5.8, 17.3.5.9)
p.pilotSc  = [-21 -7 7 21];
p.pilotVal = [1 1 1 -1];
p.dataSc   = setdiff(-26:26, [p.pilotSc 0]);
p.toBin    = @(k) mod(k, p.Nfft) + 1;          % MATLAB FFT index
p.scale    = p.Nfft / sqrt(52);                % use ifft(X)*p.scale

% STF, subcarriers -26..26 (17.3.3, Eq. 6)
S = zeros(1,53);
k = [-24 -20 -16 -12 -8 -4 4 8 12 16 20 24];
s = [  1  -1   1  -1 -1  1 -1 -1 1  1  1  1];
S(k+27) = sqrt(13/6) * s * (1+1j);
p.S = S;

% LTF, subcarriers -26..26 (17.3.3, Eq. 8)
p.L = [1 1 -1 -1 1 1 -1 1 -1 1 1 1 1 1 1 -1 -1 1 1 -1 1 -1 1 1 1 1 0 ...
       1 -1 -1 1 1 -1 1 -1 1 -1 -1 -1 -1 -1 1 1 -1 -1 1 -1 1 -1 1 1 1 1];

% Data rate: 12 Mb/s (Table 78) -- our choice
p.Nbpsc = 2;  p.Ncbps = 96;  p.Ndbps = 48;  p.Kmod = 1/sqrt(2);

% Coding (17.3.5.5)
p.constraintLength = 7;  p.generators = [133 171];   % octal

% Packet (17.3.5) -- length is our choice
p.psduBytes = 597;
p.serviceBits = 16;  p.tailBits = 6;
p.numSymbols = ceil((p.serviceBits + 8*p.psduBytes + p.tailBits) / p.Ndbps);
p.padBits = p.numSymbols*p.Ndbps - (p.serviceBits + 8*p.psduBytes + p.tailBits);

% Scrambler x^7 + x^4 + 1 (17.3.5.4); fixed all-ones start for testing
p.scramblerInit = ones(1,7);
state = ones(1,7);  seq = zeros(1,127);
for n = 1:127
    seq(n) = xor(state(7), state(4));
    state = [seq(n) state(1:6)];
end
p.scramblerSeq = seq;
p.pilotPolarity = 1 - 2*seq;   % Eq. 25; first element is for SIGNAL
end
