# Synchronized OFDM Receiver Design

A synchronized OFDM receiver based on the IEEE 802.11a physical layer, written in MATLAB, in both floating-point and fixed-point versions.


## Features

- Automatic gain control (AGC)
- Packet detection on the short training field (STF)
- Coarse (STF) and fine (LTF) carrier frequency offset (CFO) correction
- LTF packet timing and cyclic-prefix symbol timing
- Channel estimation with zero-forcing or MMSE equalization
- Pilot phase correction, soft-decision Viterbi decoding and descrambling
- Channel model with multipath, delay, CFO and AWGN
- Fixed-point receiver with configurable word lengths and overflow counting

This is not a complete 802.11a implementation. No SIGNAL symbol is sent, so the rate and packet length are fixed.

## System parameters

| Parameter | Value |
|---|---|
| Sampling rate | 20 MHz |
| FFT / cyclic prefix | 64 / 16 samples |
| Data / pilot subcarriers | 48 / 4 (pilots at ±7, ±21) |
| Modulation | QPSK |
| Coding | Convolutional, rate 1/2, K = 7, (133, 171) octal |
| Data rate | 12 Mbit/s |
| Payload | 597 bytes (4776 bits) |
| Packet length | 8320 samples (STF 160, LTF 160, 100 data symbols) |

Shared settings are in `params.m`.

## Receiver chain

```
AGC → STF detection → Coarse CFO → LTF timing → Fine CFO
    → CP timing → FFT → Channel estimate and equalizer
    → Demapping → Viterbi → Descrambling
```

## Repository layout

| Path | Contents |
|---|---|
| `params.m` | Shared system parameters |
| `tx/` | Transmitter: scrambler, encoder, interleaver, mapper |
| `channel/` | Channel model |
| `rx/` | Floating-point receiver |
| `fixed/` | Fixed-point blocks and receiver |
| `tests/` | Block tests, system tests and IEEE Annex G reference vectors |
| `scripts/` | BER sweeps, fixed-point sweeps and plotting |
| `results/` | Saved logs, data files and figures |

## Requirements

MATLAB. The coding, interleaving, mapping and Viterbi decoding blocks are implemented in this repository.

## Quick start

```bash
git clone https://github.com/asharsakr/Synchronized-OFDM-Receiver-Design.git
```

In MATLAB, from the project root:

```matlab
addpath('tx', 'rx', 'channel', 'fixed');
p    = params();
bits = randi([0 1], 8*p.psduBytes, 1);
tx   = transmitter(bits, p);
r    = channel(tx, p, struct('delay', 137, 'cfoHz', 232e3, 'snrDb', 15));

[rxBits, out] = receiver(r, p);          % or receiverFixed(r, p)
if out.found
    fprintf('Bit errors: %d, estimated CFO: %.1f kHz\n', ...
            nnz(rxBits(:) ~= bits), out.cfoHz/1e3);
else
    disp('Packet not detected');
end
```

## Main functions

| Call | Purpose |
|---|---|
| `[tx, info] = transmitter(bits, p)` | Build a packet and its ground truth |
| `r = channel(tx, p, c)` | Apply `c.delay`, `c.tail`, `c.taps`, `c.cfoHz`, `c.snrDb` |
| `[bits, out] = receiver(r, p, opts)` | Complete floating-point receiver |
| `[bits, out] = receiverFixed(r, p, opts)` | Complete fixed-point receiver |
| `[bits, out] = backEnd(r, p, opts)` | Timing, channel estimate and data recovery |
| `[bits, out] = backEndFixed(r, p, opts)` | Fixed-point back end |

Set `opts.method` to `'zf'` or `'mmse'` to choose the equalizer.

## Tests

From the project root, run `cd tests`, then:

| Area | Scripts |
|---|---|
| Transmitter and channel | `test_transmitter`, `test_channel` |
| Front end | `test_agc`, `test_detect`, `test_coarseCFO`, `test_fineCFO` |
| Back end | `test_back_end` |
| System tests 1–7 | `test_integration` |
| Fixed-point front end | `test_fxInput`, `test_fxDetect`, `test_fxCorr`, `test_fxAngle`, `test_fxReceiver` |
| Fixed-point back end | `test_fixed_ltf`, `test_fixed_cp`, `test_fixed_nco`, `test_fixed_backend`, `test_fixed_full` |

## Reproducing the results

From the project root, run `cd scripts`, then:

```matlab
run_ber                              % floating-point BER: AWGN and 5-tap channel
sweep_ltf_fixed; sweep_cp_fixed      % fixed-point timing sweeps
sweep_backend_fixed(20)              % back-end word lengths, 8 to 16 bits
berSweepFull([0 3 5 7 9 11])         % complete receiver, floating vs fixed
berSweepFull([3 5 7 9 11], struct('taps', 1, 'tag', 'flat')) % flat/AWGN
make_plots; make_front_plots         % report figures
```

These scripts write to `results/` and can overwrite the saved files. `make_plots` also
reads `full_fixed_ber.mat` and `full_fixed_ber_flat.mat` to generate the complete-receiver
floating-point BER plots. `make_front_plots` plots some values copied from earlier test
logs, so update them if you rerun those tests.

## Results

- All 27 transmitter checks against IEEE 802.11a Annex G passed.
- With no noise, system tests 1, 3, 4, 5 and 7 had exact LTF timing and no bit errors, with CFO up to ±600 kHz.
- System tests 2 and 6 had no errors in 47,760 bits per point at 10, 15 and 20 dB.
- The complete floating-point receiver was tested on a 5-tap channel and a flat AWGN
  channel. The corresponding BER plots report packet/bit counts and use a 95% upper
  bound at zero-error points.
- On the tested flat, 5-tap and sparse channels, the fixed-point receiver matched floating point from 5 dB upward within statistical variation. One run shows a possible small loss at 9 dB.

SNR is the mean packet power divided by the noise variance per time-domain sample.

| Complete receiver, 5-tap channel (floating point) | Complete receiver, flat/AWGN channel (floating point) |
|---|---|
| ![Complete-receiver BER, 5-tap](results/ber_complete_5tap_float.png) | ![Complete-receiver BER, flat AWGN](results/ber_complete_flat_float.png) |

## Fixed-point design

The FFT, AGC, Viterbi decoder and some short decision steps remain in floating point. A format sI.F has one sign bit, I integer bits and F fraction bits.

| Block | Format |
|---|---|
| Front-end input | 10 bits, 7 fraction, range ±4 |
| Front-end correlator products | 12 bits, 5 fraction |
| CFO angle | CORDIC, 12 iterations, 16-bit angle |
| LTF timing | Input s3.8, reference s1.8, accumulator s7.16 |
| NCO | 16-bit phase; s3.12 input and output, s1.14 oscillator |
| Equalizer | 12 bits, s5.6 |

## Limitations

- Packet detection is unreliable at 3 dB and below.
- Rate and packet length are fixed (no SIGNAL symbol).
- The channel model uses integer delays and static taps, with no sampling clock offset or phase noise.
- MMSE was compared with zero-forcing only in floating point.

## Submission clarifications

- **Detection design:** The STF detector uses `L = 32` samples, threshold `0.4`, and a
  `32`-sample consecutive-run requirement. `test_detect.m` reports the missed and
  misplaced packet counts and the noise-only false-alarm bound.
- **LTF spacing:** `test_back_end.m` now independently verifies that the two transmitted
  64-sample LTF symbols are identical and that the second starts exactly 64 samples
  after the first. `test_transmitter.m` also checks this against the generated preamble.
- **Fixed-point scope:** The fixed-point chain covers received-sample representation,
  correlation, CFO estimation and NCO compensation, LTF/CP timing, channel estimation,
  equalization, and data recovery. The FFT, AGC, and Viterbi decoder remain in
  floating point, as permitted in the project; the selected formats and overflow behavior
  are documented in the report.
- **MMSE limitation:** Floating-point ZF and MMSE equalization are compared in
  `test_back_end.m` and the BER sweeps. MMSE is not converted to a separate fixed-point
  equalizer. The fixed-point `recoverDataFixed.m` implementation does support a selectable
  `'mmse'` method, but the fixed-point BER and word-length sweeps use ZF and therefore
  do not claim a separate fixed-point MMSE performance comparison.
