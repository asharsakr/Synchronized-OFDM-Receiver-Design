function test_transmitter()
% Unit tests for the transmitter blocks, checked against Annex G of IEEE 802.11a.
% Run from anywhere:  test_transmitter   (needs tx/ and tests/annexG/ in the project folder)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'), fullfile(here, '..', 'tx'));
p = params();

d = fullfile(here, 'annexG');
g13 = load(fullfile(d,'G13.txt')).';   g15 = load(fullfile(d,'G15.txt')).';
g16 = load(fullfile(d,'G16.txt')).';   g18 = load(fullfile(d,'G18.txt')).';
g21 = load(fullfile(d,'G21.txt')).';
G3  = load(fullfile(d,'G3.csv'));      G6  = load(fullfile(d,'G6.csv'));
G22 = load(fullfile(d,'G22.csv'));

% --- Scrambler -------------------------------------------------------------
std127 = '00001110111100101100100100000010001001100010111010110110000011001101010011100111101101000010101011111010010100011011100011111111';
std127 = double(std127(1:127) - '0');
check('scrambler: all-ones sequence equals the 127-bit sequence in 17.3.5.4', isequal(p.scramblerSeq(:), std127(:)));
check('scrambler: seed 1011101 matches Table G.15', isequal(scrambleBits(zeros(127,1), [1 0 1 1 1 0 1]), g15));
check('scrambler: Table G.13 -> Table G.16', isequal(scrambleBits(g13, [1 0 1 1 1 0 1]), g16));
check('scrambler: descrambling returns the input', isequal(scrambleBits(g16, [1 0 1 1 1 0 1]), g13));

% --- Convolutional encoder (checked through the rate 3/4 puncturing in Annex G) ---
check('encoder: Table G.16 -> Table G.18 (rate 3/4)', isequal(convEncode(g16, '3/4'), g18));
check('encoder: rate 1/2 doubles the length', numel(convEncode(g16)) == 2*numel(g16));

% --- Interleaver (16-QAM, Ncbps = 192, as in Annex G) ----------------------
check('interleaver: Table G.18 -> Table G.21', isequal(interleaveBits(g18, 192, 4), g21));
for nb = [1 2 4]
    perm = interleaveBits((0:48*nb-1).', 48*nb, nb);
    check(sprintf('interleaver: Nbpsc=%d is a permutation', nb), isequal(sort(perm), (0:48*nb-1).'));
end
% QPSK interleaver: first permutation moves bit 1 to position 6 (Ncbps/16 = 6)
q = interleaveBits((0:95).', 96, 2);
check('interleaver: QPSK, bit k=1 goes to j=6', q(7) == 1);

% --- Mapping and subcarrier placement: Table G.21 -> Table G.22 -------------
dm = mapBits(g21, 4);
X = zeros(64,1);
X(p.toBin(p.dataSc)) = dm;
X(p.toBin(p.pilotSc)) = p.pilotVal(:) * p.pilotPolarity(2);      % first data symbol uses p1
ref = zeros(64,1);
for r = 1:size(G22,1), k = G22(r,1); ref(mod(k,64)+1) = G22(r,2) + 1j*G22(r,3); end
check('mapping + data/pilot placement matches Table G.22 (max error < 2e-3)', max(abs(X - ref)) < 2e-3);
check('QPSK points have unit average power', abs(mean(abs(mapBits(randi([0 1],4000,1),2)).^2) - 1) < 1e-12);
check('QPSK Table 83: bits 00 -> (-1-1j)/sqrt2, 11 -> (1+1j)/sqrt2', ...
      abs(mapBits([0 0],2) - (-1-1j)/sqrt(2)) < 1e-12 && abs(mapBits([1 1],2) - (1+1j)/sqrt(2)) < 1e-12);

% --- Full packet --------------------------------------------------------
rng(1);
bits = randi([0 1], 8*p.psduBytes, 1);
[tx, info] = transmitter(bits, p);
check('packet length = 320 + 80*numSymbols = 8320', numel(tx) == 160 + 160 + 80*p.numSymbols && numel(tx) == 8320);
check('numSymbols = 100 and padBits = 2', p.numSymbols == 100 && p.padBits == 2);
check('average power close to 1', abs(mean(abs(tx).^2) - 1) < 0.02);
check('ltfStart = 193 and dataStart = 321', info.ltfStart == 193 && info.dataStart == 321);

% STF vs Annex G Table G.3 (one 64-sample period; samples 0-15 skipped: the standard's table has typos there)
ref3 = G3(:,2) + 1j*G3(:,3);
idx = 16:63;
check('STF: matches Table G.3 (max error < 2e-3)', max(abs(tx(idx+1)/p.scale - ref3(idx+1))) < 2e-3);
check('STF: period is 16 samples', max(abs(tx(1:144) - tx(17:160))) < 1e-12);

% LTF vs Annex G Table G.6 (index n of the table = tx sample 160+n+1; first sample is windowed there)
ref6 = G6(:,2) + 1j*G6(:,3);
n = 1:159;
check('LTF: GI2 + two symbols match Table G.6 (max error < 2e-3)', max(abs(tx(160+n+1)/p.scale - ref6(n+1))) < 2e-3);
check('LTF: second 64-sample symbol equals the first', max(abs(tx(193:256) - tx(257:320))) < 1e-12);
check('LTF: guard interval is the last 32 samples of the symbol', max(abs(tx(161:192) - tx(225:256))) < 1e-12);

% Tail bits and cyclic prefix
tailPos = p.serviceBits + 8*p.psduBytes + (1:p.tailBits);
check('scrambled tail bits are zero', all(info.scrambled(tailPos) == 0));
cpErr = 0;
for m = 1:p.numSymbols
    s0 = info.dataStart + (m-1)*80;
    cpErr = max(cpErr, max(abs(tx(s0:s0+15) - tx(s0+64:s0+79))));
end
check('every data symbol: CP equals the last 16 samples', cpErr < 1e-12);

% FFT round trip: data points and pilots come back out
maxErr = 0;
for m = 1:p.numSymbols
    Y = fft(tx(info.fftStarts(m) + (0:63))) / p.scale;
    maxErr = max(maxErr, max(abs(Y(p.toBin(p.dataSc)) - info.dataSymbols(:,m))));
    maxErr = max(maxErr, max(abs(Y(p.toBin(p.pilotSc)) - p.pilotVal(:)*p.pilotPolarity(m+1))));
    maxErr = max(maxErr, abs(Y(1)));                     % DC unused
end
check('FFT of every data symbol returns the data points and pilots (DC empty)', maxErr < 1e-12);
Ytrain = fft(tx(info.ltfStart + (0:63))) / p.scale;
check('FFT of the LTF returns the standard LTF', max(abs(Ytrain(p.toBin(-26:26)) - p.L(:))) < 1e-12);
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
