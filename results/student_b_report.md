# Student B: back-end results and decision matrix

## Conditions

- IEEE 802.11a OFDM, 20 MHz, 64-point FFT, QPSK, rate 1/2, 4,776 payload bits.
- The channel SNR is mean packet power divided by time-domain noise variance.
- Integrated noise tests used 10 packets per SNR and a flat channel. Test 6 used
  137 samples of delay and +232 kHz CFO.
- The fixed-point back-end sweep used a 5-tap channel
  `[1, 0.6+0.2j, 0.4, -0.3j, 0.2]`, known timing, FFT shift -5, 20 packets per
  SNR, SNRs 0/5/10 dB, nearest rounding, and saturation. This isolates channel
  estimation and recovery from synchronization. The initial 8–16-bit sweep kept
  the equalizer at `eqI=3` and increased its fractional bits with total width.

## Integrated receiver tests

Tests 1, 3, 4, 5, and 7 passed without noise: all packets were detected, LTF
timing matched the expected sample, CFO error printed as 0.0 Hz, and there were
zero payload bit errors (4,776 bits per case).

| Test | SNR | Detected | Max LTF error | Max CFO error | Errors / bits |
|---|---:|---:|---:|---:|---:|
| 2: noise only | 10 dB | 10/10 | 0 samples | 2,900.4 Hz | 0 / 47,760 |
| 2: noise only | 15 dB | 10/10 | 0 samples | 1,887.1 Hz | 0 / 47,760 |
| 2: noise only | 20 dB | 10/10 | 0 samples | 1,248.1 Hz | 0 / 47,760 |
| 6: noise, delay, CFO | 10 dB | 10/10 | 0 samples | 4,457.4 Hz | 0 / 47,760 |
| 6: noise, delay, CFO | 15 dB | 10/10 | 0 samples | 2,011.4 Hz | 0 / 47,760 |
| 6: noise, delay, CFO | 20 dB | 10/10 | 0 samples | 1,660.6 Hz | 0 / 47,760 |

With zero errors, report the approximate 95% BER upper bound `3/N`, not BER=0.
For these rows the bound is about `6.28e-5`. The estimate is approximate because
Viterbi errors are correlated. Test 6 here covers one delay/CFO combination and
does not include multipath.

## BER and fixed-point sweep

The floating-point `run_ber` results are saved in [ber_results.mat](./ber_results.mat)
and plotted in [ber_vs_snr.png](./ber_vs_snr.png). Error/bit counts from that run:

| SNR | AWGN ZF errors / bits |
|---:|---:|
| 0 dB | 2,014 / 4,776 |
| 1 dB | 1,671 / 4,776 |
| 2 dB | 486 / 4,776 |
| 3 dB | 115 / 9,552 |
| 4 dB | 110 / 14,328 |
| 5 dB | 117 / 19,104 |
| 6 dB | 104 / 76,416 |
| 7 dB | 0 / 238,800 |
| 8 dB | 0 / 238,800 |

| SNR | 5-tap ZF errors / bits | 5-tap MMSE errors / bits |
|---:|---:|---:|
| 2 dB | 1,378 / 4,776 | 1,513 / 4,776 |
| 4 dB | 338 / 4,776 | 618 / 4,776 |
| 6 dB | 101 / 14,328 | 152 / 14,328 |
| 8 dB | 110 / 171,936 | 128 / 109,848 |
| 10 dB | 0 / 238,800 | 5 / 238,800 |
| 12 dB | 0 / 238,800 | 0 / 238,800 |
| 14 dB | 0 / 238,800 | 0 / 238,800 |

This is one finite, unpaired simulation run; it is evidence for these
conditions, not a universal claim that ZF is better.

Representative fixed-point results from [backend_fixed_sweep.mat](./backend_fixed_sweep.mat):

| Format | Errors / bits at 0 / 5 / 10 dB | H-MSE at 0 / 5 / 10 dB | Recovery overflows at 0 / 5 / 10 dB |
|---:|---|---|---|
| Float | 44,682/95,520; 3,217/95,520; 0/95,520 | — | — |
| 8-bit | 44,864/95,520; 3,588/95,520; 0/95,520 | 0.7336 / 0.2322 / 0.06947 | 2,676 / 601 / 195 |
| 12-bit | 44,768/95,520; 3,216/95,520; 0/95,520 | 0.7320 / 0.2304 / 0.06855 | 2,668 / 513 / 351 |
| 16-bit | 44,696/95,520; 3,220/95,520; 0/95,520 | 0.7322 / 0.2304 / 0.06853 | 2,678 / 513 / 366 |

At 10 dB, zero errors in 95,520 bits corresponds to an approximate 95% upper
bound of `3.14e-5`.

The channel estimator reported zero overflows. At 12 bits, recovery overflow
counts by stage were:

| SNR | Data equalizer | Pilot equalizer | Pilot phase correction | Soft metrics | Total recovery |
|---:|---:|---:|---:|---:|---:|
| 0 dB | 1,623 | 102 | 942 | 1 | 2,668 |
| 5 dB | 278 | 101 | 134 | 0 | 513 |
| 10 dB | 142 | 133 | 76 | 0 | 351 |

Input, channel, and FFT overflows were zero. Most saturation is therefore in
equalized data and pilot-corrected symbols, not channel estimation or soft
metrics. More total bits alone did not help because the first sweep held
integer-bit allocations constant while adding fractional bits. The updated
sweep compared three 12-bit equalizer allocations (`eqI` 3/4/5, with
fractional bits adjusted to keep 12 total bits):

| Equalizer format | Errors / 95,520 bits at 0 / 5 / 10 dB | EVM at 0 / 5 / 10 dB | Recovery overflows at 0 / 5 / 10 dB |
|---|---|---|---|
| `eqI=3, eqF=8` | 44,768; 3,216; 0 | 2.045 / 1.307 / 0.8584 | 2,668 / 513 / 351 |
| `eqI=4, eqF=7` | 44,630; 3,190; 0 | 2.376 / 1.371 / 0.9544 | 619 / 26 / 110 |
| `eqI=5, eqF=6` | 44,743; 3,185; 0 | 2.620 / 1.379 / 1.057 | 101 / 0 / 14 |

Select `eqI=5, eqF=6` (12 total bits) for the fixed equalizer: it greatly
reduces saturation while keeping BER close to the floating-point results.
There are still 101 recovery overflows at 0 dB and 14 at 10 dB; report these
as residual clipping, not as zero-overflow operation. This choice is based on
the tested channel/SNR range, not a guarantee for other channels.

## Draft decision matrix

Weights below are proposed and should be agreed with the team before submission.
Scores are qualitative; use the measurements above as evidence and record any
team-approved changes.

| Decision | Alternatives | Criteria and weights | Draft selection | Evidence and limitation |
|---|---|---|---|---|
| LTF timing | Full-vector search; search bounded around `dSTF` | Timing accuracy 50%; noise reliability 30%; computation 20% | Bounded search | Exact LTF index for all reported clean cases and all noisy test packets; tested delay range is finite. |
| CP timing | Fixed -5 shift; CP-correlation-selected shift | ISI-free multipath window 45%; EVM 35%; computation 20% | CP correlation | Existing CP tests and EVM-vs-shift plot support adaptive placement; validate chosen window for the tested delay spreads. |
| Equalizer | ZF; MMSE | BER 50%; deep-fade/numeric robustness 30%; complexity 20% | ZF for the measured floating-point baseline; fixed-point choice remains open | Saved 5-tap run favors ZF at measured points, but the fixed ZF recovery still saturates. MMSE needs a fixed-point comparison with the estimated noise variance. |
| Back-end format | 8–16 total bits; 12-bit equalizer splits with `eqI` 3/4/5 | BER 35%; channel/EVM error 25%; overflow 30%; implementation cost 10% | 12-bit equalizer, `eqI=5`, `eqF=6` | Measured split sweep reduces recovery overflow to 0 at 5 dB and 14 at 10 dB with no observed bit errors at 10 dB; 101 overflows remain at 0 dB. |

## Remaining validation

1. Rerun `test_fixed_backend` after the default equalizer format change.
2. Keep the saved `.mat` files and plots with the report; increase packet count
   if time permits because zero-error BER bounds are approximate.
