function [bits, diag] = recoverData(r, dSym, H, p, opts)
% Data recovery: FFT, equalization, pilot phase correction, soft demapping,
% deinterleaving, Viterbi decoding, descrambling.
%   dSym : first FFT sample of each data symbol (from cpTiming)
%   H    : 64x1 channel estimate from estimateChannel (indexed by FFT bin)
%   opts.method   'zf' (default) or 'mmse';  opts.noiseVar needed for 'mmse'
%   opts.pilots   true (default) applies the common phase correction from the 4 pilots
% Returns the p.psduBytes*8 payload bits; diag.eq holds the equalized data points (48 x N).
if nargin < 5, opts = struct(); end
if ~isfield(opts,'method'),  opts.method = 'zf';  end
if ~isfield(opts,'pilots'),  opts.pilots = true;  end
if ~isfield(opts,'noiseVar'), opts.noiseVar = 0;  end
r = r(:);  N = p.numSymbols;
nd = numel(p.dataSc);
binD = p.toBin(p.dataSc);  binP = p.toBin(p.pilotSc);
Hd = H(binD);  Hp = H(binP);
assert(all(abs(Hd) > 0), 'recoverData: zero channel estimate on a data subcarrier');

llr = zeros(p.Ncbps, N);
eq  = zeros(nd, N);  phase = zeros(1, N);
pad = max(0, max(dSym) + p.Nfft - 1 - numel(r));
rp  = [r; zeros(pad,1)];                               % zero-pad if a window runs past the end
for m = 1:N
    Y = fft(rp(dSym(m) + (0:p.Nfft-1))) / p.scale;
    switch opts.method
        case 'zf'
            Xd = Y(binD) ./ Hd;   Xp = Y(binP) ./ Hp;
        case 'mmse'
            Xd = conj(Hd).*Y(binD) ./ (abs(Hd).^2 + opts.noiseVar);
            Xp = conj(Hp).*Y(binP) ./ (abs(Hp).^2 + opts.noiseVar);
        otherwise
            error('recoverData: unknown method %s', opts.method);
    end
    if opts.pilots
        z = Xp .* (p.pilotVal(:) * p.pilotPolarity(m+1));      % pilots are real, so this divides by them
        phase(m) = angle(sum(z .* abs(Hp).^2));
        Xd = Xd * exp(-1j*phase(m));
    end
    eq(:,m) = Xd;
    w = abs(Hd).^2;                                    % channel-state weighting of the soft values
    li = real(Xd).*w;  lq = imag(Xd).*w;               % QPSK: b0 -> I, b1 -> Q, 1 -> positive
    llr(:,m) = deinterleaveBits(reshape([li.'; lq.'], [], 1), p.Ncbps, p.Nbpsc);
end

dec = viterbiDecode(llr(:));
dec = scrambleBits(dec, p.scramblerInit);              % descramble (same operation)
bits = dec(p.serviceBits + (1:8*p.psduBytes));
diag.eq = eq;  diag.pilotPhase = phase;
end
