# ECG Signal Denoising

A MATLAB digital signal processing project that compares FIR and IIR filter banks for ECG denoising using MIT-BIH Arrhythmia Database record 100.

## Overview

The main script loads an ECG segment, optionally adds simulated baseline wander, 50 Hz power-line interference and muscle noise, then evaluates three filtering approaches:

| Method | Design |
| --- | --- |
| FIR | Hamming-window high-pass, notch and low-pass filters |
| Butterworth IIR | High-pass, notch and low-pass filters |
| Chebyshev Type II IIR | High-pass, notch and low-pass filters |

The script reports input and output SNR and SNR improvement. Figures show time-domain signals, power spectral density and spectrograms. Filter design routines also plot filter responses.

## Requirements

- MATLAB
- Signal Processing Toolbox (for functions including `butter`, `cheby2`, `freqz`, `filtfilt` and `sosfilt`)

## Run

1. Open this folder in MATLAB and set it as the Current Folder.
2. Ensure `100.dat` is present. The loader also supports `100m.mat` or `100.csv` with the layouts expected by `load_mitbih_ecg` in `ECGfilter.m`.
3. Run `ECGfilter` from the Command Window.

The default configuration uses a 360 Hz sampling rate and a 15-second segment. Set `add_test_noise = false` in `ECGfilter.m` to process the loaded signal without adding synthetic noise. SNR is measured against the loaded reference, which may itself contain noise.

## Files

- `ECGfilter.m` — main workflow, data loading and evaluation.
- `FIR_hamming.m` — Hamming-window FIR design and coefficient export.
- `Butterworth_highpass.m`, `Butterworth_Notch.m`, `Butterworth_Lowpass.m` — Butterworth designs.
- `chebyshevHighPassFilter.m`, `chebyshevNotchFilter.m`, `chebyshevLowPassFilter.m` — Chebyshev Type II designs and filtering.
- `plot_filter.m`, `plotFilterAnalysis.m` — filter visualization helpers.
- `100.dat` — ECG record data.
- `fir_filter_coefficients.mat` — FIR coefficients, regenerated when `FIR_hamming` runs.

## Data

The binary loader assumes MIT-BIH format 212 and uses the first channel with a baseline of 1024 and a gain of 200 ADU/mV. Verify the record header before using another record or dataset. The project is intended for DSP study and is not a clinical diagnostic tool.
