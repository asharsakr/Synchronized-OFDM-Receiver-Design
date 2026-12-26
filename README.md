# CIE 478 OFDM receiver: Student B package

## Layout
params.m            shared settings (do not edit without telling your teammate)
tx/                 transmitter and its stages
rx/                 ltfTiming, cpTiming, estimateChannel, recoverData, backEnd, viterbiDecode, deinterleaveBits
channel/channel.m   channel model: multipath, delay, CFO, AWGN
fixed/              quantize.m, fixed-point NCO, LTF/CP timing, channel estimation, and data recovery
tests/              transmitter, back-end, and fixed-point block tests
scripts/            BER scripts/plots and fixed-point timing/backend sweeps
results/            BER plots/data, fixed-point sweep results, and Student B report

<<<<<<< HEAD

=======
## Run
From MATLAB with this folder as the current folder:
    cd tests; test_transmitter; test_back_end     % every line should say PASS
    test_fixed_ltf; test_fixed_cp; test_fixed_nco; test_fixed_backend
    test_integration                              % full receiver; includes noisy tests 2 and 6
    cd ../scripts; run_ber                        % BER curves, takes a few minutes
    sweep_backend_fixed(20)                        % backend word lengths 8..16

## Interfaces (they differ slightly from the first draft)
[tx, info]        = transmitter(bits, p)
dLTF              = ltfTiming(r, p)                 % first sample of LTF symbol 1
[dSym, shift]     = cpTiming(r, dLTF, p)            % FFT window start of every data symbol
[H, noiseVar]     = estimateChannel(r, dLTF, p, shift)   % same shift as the data windows
[bits, diag]      = recoverData(r, dSym, H, p, opts)     % opts.method 'zf' | 'mmse'
[bits, out]       = backEnd(r, p, opts)             % chains the four blocks

The shift output is new: the FFT window is placed in the middle of the CP, and the LTF
window must move by the same amount, otherwise the channel estimate has the wrong phase slope.
>>>>>>> parent of 138a30f (Revise README for synchronized OFDM receiver)

The backend fixed-point sweep uses known timing and a 5-tap channel to isolate
channel estimation/equalization. It saves BER, bit counts, EVM, channel MSE,
overflow counts, and the BER plot under `results/`. It does not replace the
integrated timing/CFO tests.

## Handoff to Student A
Replace tempChannel with channel.m (same call: r = channel(tx, p, c)) and feed backEnd with the
output of fineCFO (rxf).  The agreed SNR definition is mean packet power / noise variance per sample.
