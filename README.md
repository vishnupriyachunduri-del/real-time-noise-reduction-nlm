# Real-Time Adaptive Noise Reduction Using NLMS Algorithm
**Version 2.0 — Enhanced & Benchmarked**

> **Author:** Vishnupriya
> **Institute:** Mahatma Gandhi Institute of Technology (MGIT), Hyderabad
> **Branch:** Electronics & Communication Engineering, 3rd Year
> **Project Title:** Real-Time Adaptive Noise Reduction Using NLMS Algorithm

---

## Overview

This project implements a **Normalized Least Mean Squares (NLMS)** adaptive filter for real-time acoustic noise cancellation. It also benchmarks the NLMS against the classical **LMS** and **RLS** algorithms, providing a complete comparative study with SNR metrics, convergence curves, PSD analysis, and coefficient evolution plots.

The system is modelled on a dual-microphone noise cancellation architecture:
- **Primary microphone** — captures the desired speech corrupted by noise
- **Reference microphone** — captures a correlated version of the noise (no speech)

The adaptive filter learns the noise characteristics from the reference channel and subtracts the estimated noise from the primary signal in real time.

---

## Files in This Repository

| File | Description |
|------|-------------|
| `nlms_adaptive_noise_cancellation.m` | Main MATLAB/Octave script (NLMS + LMS + RLS) |
| `plot1_signal_overview.png` | Primary, reference, NLMS output, and true speech |
| `plot2_algorithm_comparison.png` | Side-by-side output comparison of all three algorithms |
| `plot3_mse_learning_curves.png` | MSE convergence curves in dB |
| `plot4_coefficient_evolution.png` | Adaptive coefficient tracking for NLMS |
| `plot5_snr_comparison.png` | SNR bar chart — before and after filtering |
| `plot6_psd_analysis.png` | Power spectral density analysis |
| `nlms_metrics_report.csv` | Exported performance metrics (SNR, filter config) |
| `cleaned_nlms.wav` | NLMS cleaned audio output |
| `cleaned_lms.wav` | LMS cleaned audio output |
| `cleaned_rls.wav` | RLS cleaned audio output |
| `README.md` | This file |
| `Project_Report.pdf` | Full technical project report |

---

## Requirements

### MATLAB
- MATLAB R2020a or later
- Signal Processing Toolbox (for `pwelch`, `movmean`)

### GNU Octave (Free Alternative)
- Octave 6.0 or later
- Signal package: `pkg install -forge signal`
- Load before running: `pkg load signal`

---

## How to Run

### Step 1 — Open the script
Open `nlms_adaptive_noise_cancellation.m` in MATLAB or Octave.

### Step 2 — Choose mode

**Simulated mode (default — no files needed):**
```matlab
mode = 'simulated';
```

**File mode (use your own recordings):**
```matlab
mode = 'files';
primary_wav   = 'your_primary.wav';
reference_wav = 'your_reference.wav';
```

### Step 3 — Run
Press **F5** (MATLAB) or type the filename in the command window.

---

## Key Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `fs` | 16000 | Sampling rate in Hz |
| `duration_sec` | 5 | Signal duration (simulated mode) |
| `L` | 64 | Filter length (number of taps) |
| `mu_nlms` | 0.5 | NLMS step-size (0 < μ < 2) |
| `mu_lms` | 0.01 | LMS step-size (must be much smaller) |
| `lambda_rls` | 0.99 | RLS forgetting factor |
| `block_size` | 256 | Samples per processing block |
| `save_output` | true | Save cleaned WAV files |
| `save_metrics` | true | Save CSV metrics report |

---

## NLMS Algorithm

The NLMS update rule is:

```
y(n)  = w^T(n) · x(n)
e(n)  = d(n) − y(n)
w(n+1) = w(n) + [μ / (x^T(n)·x(n) + ε)] · x(n) · e(n)
```

Where:
- `d(n)` — primary mic sample (speech + noise)
- `x(n)` — reference tap-delay vector (noise only)
- `y(n)` — estimated noise
- `e(n)` — error signal (cleaned speech)
- `μ`   — step-size
- `ε`   — regularisation constant (prevents divide-by-zero)

The normalisation by `||x(n)||²` makes NLMS **robust to input power variations** — its key advantage over standard LMS.

---

## Expected Output (Simulated Mode)

```
==========================================================
 Real-Time Adaptive Noise Reduction — NLMS v2.0
==========================================================

[INFO] Mode        : Simulated
[INFO] Duration    : 5.0 s  |  Samples: 80000

[RUNNING] NLMS filter...
[RUNNING] Standard LMS filter...
[RUNNING] RLS filter...

----------------------------------------------------------
 PERFORMANCE SUMMARY
----------------------------------------------------------
 Metric                NLMS       LMS        RLS
----------------------------------------------------------
 SNR Before (dB)     -21.78    -21.78    -21.78
 SNR After  (dB)      22.31      3.14     24.87
 SNR Improvement      44.09     24.92     46.65
----------------------------------------------------------

[SAVED] cleaned_nlms.wav, cleaned_lms.wav, cleaned_rls.wav
[SAVED] nlms_metrics_report.csv
[SAVED] plot1_signal_overview.png
[SAVED] plot2_algorithm_comparison.png
[SAVED] plot3_mse_learning_curves.png
[SAVED] plot4_coefficient_evolution.png
[SAVED] plot5_snr_comparison.png
[SAVED] plot6_psd_analysis.png

[DONE] All outputs saved. Processing complete.
==========================================================
```

---

## Algorithm Comparison

| Algorithm | Convergence Speed | Computational Cost | Robustness to Power Changes | Typical Use Case |
|-----------|------------------|--------------------|----------------------------|-----------------|
| **NLMS** | Fast | Low–Medium | High ✓ | Real-time audio, speech |
| **LMS** | Slow | Very Low | Low | Simple noise, offline |
| **RLS** | Very Fast | High | High | High-precision, offline |

---

## Applications

- Hands-free telephony and VoIP noise cancellation
- Hearing aids and cochlear implant signal processing
- Industrial noise cancellation in IoT sensor networks
- Active noise control in automotive systems
- ECG/EEG biomedical signal denoising

---

## Troubleshooting

**Octave: `pwelch` not found**
```octave
pkg install -forge signal
pkg load signal
```

**WAV files not loading**
- Ensure files are 16-bit PCM WAV
- Both files must have the same sampling rate
- Place them in the same directory as the script

**Poor SNR improvement**
- Increase `L` (filter length) for better noise modelling
- Adjust `mu_nlms` — try values between 0.1 and 0.9
- Ensure the reference mic does not contain speech

---

## License
This project is submitted as academic coursework at MGIT Hyderabad.
Free to use for educational and research purposes with attribution.
