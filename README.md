# Speech Analysis Lab

A MATLAB research and teaching workbench for speech signal processing.
MATLAB

R2025b


Methods

29


Version

1.0.0


Platform

Windows tested



Speech Analysis Lab provides 29 speech signal analysis methods across five families, with an interactive GUI, a reusable MATLAB analysis engine, comparative plots and exportable numerical reports.
Analysis methods
Family	Methods
Time Domain	STE, ZCR, ACF, AMDF, TEO
Frequency Domain	FT, DFT, FFT, DCT, PSD
Time-Frequency	STFT, CWT, DWT, WPT, ST, GST, CQT, SFF
Cepstral and Parametric	MFCC, LPC, LPCC, PLP, RASTA
Subspace Analysis	SSA, SVD, PCA, ICA, KLT, EMD


**A MATLAB research and teaching workbench for speech signal processing.**

Speech Analysis Lab v1.0 provides 29 analysis methods across five families, with an interactive GUI, a reusable MATLAB analysis engine, comparative plots and exportable numerical reports. It was developed for an academic seminar on speech signal analysis and feature extraction. The interface was inspired by COLEA; no COLEA source code is included.

## Features

- Select a WAV file, listen to the selected interval, and configure the analysis window.
- Run a single method, a family of methods, or all 29 methods in one sequential execution.
- Inspect individual and family-level comparative plots.
- Export PNG figures (180 dpi), CSV metrics, MATLAB results, and an offline HTML report.
- Run a reproducible synthetic-signal self-test for selected numerical identities.
- CPU-based processing, with no external Python or CUDA dependency.

## Analysis methods

| Family | Methods |
| --- | --- |
| Time domain | STE, ZCR, ACF, AMDF, TEO |
| Frequency domain | FT, DFT, FFT, DCT, PSD |
| Time-frequency and time-scale | STFT, CWT, DWT, WPT, ST, GST, CQT, SFF |
| Cepstral and parametric | MFCC, LPC, LPCC, PLP, RASTA |
| Signal decomposition and subspace | SSA, SVD, PCA, ICA, KLT, EMD |

## Requirements

- MATLAB R2025b (development target; a Windows execution on this release reported all 29 methods computed successfully).
- A WAV audio file for real-speech analysis.
- No additional MATLAB toolbox is required by design. Signal Processing Toolbox `resample` is used when available; a base-MATLAB fallback is provided. A toolbox-free installation and other MATLAB releases have not been independently validated.

## Quick start

Download or clone this repository. Open its root folder in MATLAB as the Current Folder, then run:

```matlab
run_speech_lab
```

In the GUI, choose **Open WAV**, set the start time and duration, select the methods, and click **RUN SELECTED METHODS**. Open the HTML report or select an individual result for inspection.

### Programmatic use

```matlab
cfg = struct('startSec', 0, 'durationSec', 10, 'targetFs', 16000);
out = speech_lab_engine('your_audio.wav', speech_lab_catalog(), cfg);
```

To run selected methods:

```matlab
out = speech_lab_engine('your_audio.wav', ...
    {'STE','ACF','STFT','MFCC','PCA'}, cfg);
disp(out.metrics)
disp(out.comparisons)
```

### Reproducible self-test

```matlab
speech_lab_selftest
```

The self-test generates synthetic WAV inputs and a separate `SpeechLab_SelfTest_*` directory containing `selftest_checks.csv`. It checks selected numerical identities, including DFT/FFT agreement, Haar reconstruction, DCT energy conservation, PSD consistency, PCA/KLT eigenvalue agreement and EMD full reconstruction. Run this test in your own environment; a complete passing self-test report has not yet been supplied for the release.

## Outputs

| File | Purpose |
| --- | --- |
| `00_Waveform.png` and numbered method plots | Individual visual results |
| `Compare_01.png` to `Compare_05.png` | Family comparisons when corresponding methods are selected |
| `metrics.csv` | Per-method numerical metrics |
| `comparisons.csv` | Comparative metrics and interpretation notes |
| `method_status.csv` | Execution status, runtime and method notes |
| `analysis_results.mat` | Actual numerical arrays and selected audio segment |
| `metadata.json` | Analysis settings and input metadata |
| `report.html` | Offline descriptive report |
| `diagnostics.txt` | Environment and execution log |
| `review_bundle.zip` | Plots, tables, report and diagnostic information for review |

Output folders are generated locally and excluded from version control by default. **Do not publicly share raw audio, derived speech data, local paths or diagnostic logs without reviewing privacy and permission requirements.** The current diagnostic output may include a MATLAB license number. The share bundle does not include the original WAV or MAT file, but may contain sensitive derived data and metadata.

## Interpretation and limitations

- The FT is a numerical approximation. The matched DFT/FFT comparison uses at most the first 256 samples; the full-segment FFT is also retained. DCT uses at most the first 512 samples.
- ACF and AMDF produce candidate F0 estimates, not validated voicing labels. Agreement is not accuracy.
- CWT uses a finite-support, L1-normalized Morlet implementation. DWT and WPT use orthonormal Haar filters. ST/GST and other time-frequency outputs may use sampled grids; grid spacing is not effective resolution.
- PLP is an educational variant, not a bit-identical implementation of HTK or the original PLP. RASTA operates on log-Bark energy trajectories, not a complete RASTA-PLP pipeline.
- SVD, PCA and KLT use the same centered 26-band log-Mel matrix. Retained variance is not recognition accuracy.
- ICA on mono inputs uses delay embedding and is exploratory, not physical multi-speaker separation. The multi-channel implementation assumes instantaneous linear mixing.
- SSA and EMD use configurable short excerpts. A small full-reconstruction error does not establish correct source or mode separation.
- The default analysis is 10 seconds, with a target sampling-rate ceiling of 16 kHz, 25 ms frames and a 10 ms hop. Memory limits and decimated display grids are intentional.
- This project is an educational/research prototype, not a validated speech recognition, clinical analysis, or source separation system. No benchmark superiority is claimed.

## Repository structure

```text
Speech_Analysis_Lab.m    GUI
run_speech_lab.m         Entry point
speech_lab_engine.m      Numerical analysis and export engine
speech_lab_catalog.m     Method catalog and families
speech_lab_selftest.m    Synthetic-signal checks
README.md                English documentation
README_FA.txt            Persian documentation
CHANGELOG.md             Release history
.gitignore               Local output exclusions
```

## Selected references

- COLEA, P. C. Loizou: https://ecs.utdallas.edu/loizou/speech/colea.htm (interface inspiration)
- Stockwell et al. (1996), S-transform: https://doi.org/10.1109/78.492555
- Generalized S-transform (2025): https://doi.org/10.1371/journal.pone.0317362
- Davis & Mermelstein (1980), MFCC: https://doi.org/10.1109/TASSP.1980.1163420
- Hermansky (1990), PLP: https://doi.org/10.1121/1.399423
- Hermansky & Morgan (1994), RASTA: https://doi.org/10.1109/89.326616
- Golyandina (2020), SSA: https://doi.org/10.1002/wics.1487
- Jolliffe & Cadima (2016), PCA: https://doi.org/10.1098/rsta.2015.0202
- Hyvarinen (1999), FastICA: https://doi.org/10.1109/72.761722
- Huang et al. (1998), EMD: https://doi.org/10.1098/rspa.1998.0193

## Citation and licensing

When citing this software, use the repository owner, project title, release version, year, and repository URL. A formal citation record and software license should be added by the repository owner before inviting third-party reuse. No open-source license is granted by this README.
