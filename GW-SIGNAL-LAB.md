# GW Signal Lab

Interactive exploratory gravitational-wave strain analysis using public LIGO data from the Gravitational Wave Open Science Center (GWOSC).

## Quick start

Python 3.11 or 3.12 recommended.

```bash
python -m venv .venv
# macOS/Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python app.py --self-test
python -m streamlit run app.py
```

Open the local URL printed by Streamlit. Synthetic mode works offline after dependencies are installed. Real-data mode requires internet.

## Research question

How do frequency-band and analysis-window choices affect the apparent agreement and estimated relative delay between H1 and L1 strain records around GW150914?

1. Run the synthetic regression test and record the recovered delay. The synthetic chirp has a known +7 ms L1 delay and inverted polarity; it is not a general-relativistic waveform.
2. Select real GW150914 data (32 seconds at 4096 Hz). Inspect raw strain and the off-source amplitude spectral density.
3. Compare bands 35–150 Hz, 35–350 Hz and 50–250 Hz with a fixed analysis window.
4. Repeat with window durations 0.3, 0.6 and 1.0 seconds.
5. Record the signed peak correlation, lag and off-source control correlation. Export JSON, CSV and PNG plots for each run.
6. Discuss sensitivity to analyst choices, noise, finite time-frequency resolution and the distinction between correlation and detection significance.

## Methods

Strain h = ΔL/L is dimensionless. A one-sided noise PSD S(f) is estimated from the off-source interval −14 to −2 seconds using median Welch averaging. Approximate discrete whitening divides tapered FFT coefficients by sqrt(S(f) fs / 2). A small PSD floor avoids division by zero. Forward-backward Butterworth SOS filtering is noncausal and intended for offline analysis. The displayed waveform interval excludes segment edges.

ASD = sqrt(PSD), in strain / sqrt(Hz). The STFT spectrogram shows the whitened and filtered signal's PSD, not the original strain spectrum. Its 256-sample window with 224-sample overlap gives nominal frequency-bin spacing of 16 Hz at 4096 Hz.

Correlation compares H1(t) with L1(t + lag), after removing the respective means. Positive lag means L1 is later. The largest absolute Pearson correlation is selected, preserving its sign. The delay resolution is one sample (~0.244 ms). A single off-source window is a qualitative control, not a background distribution or a p-value.

## Validation and limitations

The core synthetic analysis was exercised locally with seed 42: recovered lag +7.080078125 ms from a +7 ms injection, signed correlation approximately −0.8554. The application includes a regression self-test. The full Streamlit interface and live GWOSC download have not been end-to-end verified in the development environment.

This is a student research prototype examining an already known event, not an independent discovery pipeline. Detector data-quality flags and calibration uncertainty have not been assessed. No template-bank matched filtering, calibrated SNR, false-alarm rate, parameter estimation or astrophysical inference is implemented. The peak lag is not an uncertainty interval or sky localization. Dependency versions are bounded but not fully locked; record actual installed versions with `python -m pip freeze`.

## Sources

- GWOSC: https://gwosc.org/
- GWpy documentation: https://gwpy.readthedocs.io/en/stable/
- LIGO/Virgo, Observation of Gravitational Waves from a Binary Black Hole Merger, Phys. Rev. Lett. 116, 061102 (2016): https://doi.org/10.1103/PhysRevLett.116.061102
- SciPy signal processing: https://docs.scipy.org/doc/scipy/reference/signal.html

Public strain data are retrieved at runtime, not redistributed. Follow GWOSC data-use and acknowledgement guidance when reporting results. This prototype was developed with AI coding assistance; independently verify the analysis and document your own experimental work before academic submission.
