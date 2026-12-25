# CIE 478 OFDM receiver: Student B package

## Layout
params.m            shared settings (do not edit without telling your teammate)
tx/                 transmitter and its stages
rx/                 ltfTiming, cpTiming, estimateChannel, recoverData, backEnd, viterbiDecode, deinterleaveBits
channel/tempChannel.m   TEMPORARY test channel; Student A's channel.m replaces it
fixed/              quantize.m (fixed-point emulation), fixed LTF/CP timing, channel estimation, and data recovery
tests/              test_transmitter.m (Annex G checks), test_back_end.m (block tests), and fixed-point block tests
scripts/            berSweep.m, run_ber.m, berUpperBound.m, make_plots.m, signal_ranges.m, sweep_ltf_fixed.m, sweep_cp_fixed.m
results/            output of run_ber

## Run
From MATLAB with this folder as the current folder:
    cd tests; test_transmitter; test_back_end     % every line should say PASS
    test_fixed_ltf; test_fixed_cp; test_fixed_backend
    cd ../scripts; run_ber                        % BER curves, takes a few minutes

## Interfaces (they differ slightly from the first draft)
[tx, info]        = transmitter(bits, p)
dLTF              = ltfTiming(r, p)                 % first sample of LTF symbol 1
[dSym, shift]     = cpTiming(r, dLTF, p)            % FFT window start of every data symbol
[H, noiseVar]     = estimateChannel(r, dLTF, p, shift)   % same shift as the data windows
[bits, diag]      = recoverData(r, dSym, H, p, opts)     % opts.method 'zf' | 'mmse'
[bits, out]       = backEnd(r, p, opts)             % chains the four blocks

The shift output is new: the FFT window is placed in the middle of the CP, and the LTF
window must move by the same amount, otherwise the channel estimate has the wrong phase slope.

## Handoff to Student A
Replace tempChannel with channel.m (same call: r = channel(tx, p, c)) and feed backEnd with the
output of fineCFO (rxf).  The agreed SNR definition is mean packet power / noise variance per sample.
