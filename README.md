# GW Signal Lab

**Explore gravitational waves through real detector data and reproducible computational experiments.**

![Python](https://img.shields.io/badge/Python-3.11%20%7C%203.12-blue)
![Version](https://img.shields.io/badge/version-0.2-2ea44f)
![Data](https://img.shields.io/badge/data-GWOSC-orange)
![Status](https://img.shields.io/badge/status-research%20prototype-lightgrey)

GW Signal Lab is an interactive Python laboratory for investigating gravitational-wave strain from the LIGO Hanford (H1) and Livingston (L1) detectors. It combines open observational data, signal processing, synthetic validation and controlled parameter studies in a single interface.

> An educational and exploratory computational physics project. It analyzes known events; it is not an independent detection or astrophysical inference pipeline.

## Scientific workflow

```mermaid
flowchart LR
    A[GWOSC strain or synthetic injection] --> B[Off-source noise PSD]
    A --> C[Whitening]
    B --> C
    C --> D[Bandpass filter]
    D --> E[Waveforms and STFT]
    D --> F[Lag correlation]
    F --> G[Parameter sensitivity]
    E --> H[Export results]
    G --> H
```

## Capabilities

| Module | Purpose |
| --- | --- |
| Data acquisition | Retrieve public GW150914 H1/L1 strain or generate a seeded synthetic chirp |
| Noise characterization | Median Welch PSD and amplitude spectral density |
| Signal conditioning | Approximate FFT whitening and zero-phase Butterworth bandpass |
| Time-frequency analysis | STFT spectrogram and raw/conditioned waveform plots |
| Relative arrival time | Signed Pearson correlation over a ±10 ms lag search |
| Sensitivity study | Nine controlled trials: three frequency bands × three window durations |
| Reproducibility | Download PNG plots, CSV strain/sweep results and JSON settings with software versions |

## Getting started

Python 3.11 or 3.12 recommended.

```bash
git clone https://github.com/2010thomastu-sudo/gw-signal-lab.git
cd gw-signal-lab
python -m venv .venv
# macOS/Linux
source .venv/bin/activate
# Windows PowerShell instead: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python app.py --self-test
python -m unittest discover -s tests -v
python -m streamlit run app.py
```

Open the URL printed by Streamlit. Start with **Synthetic validation**, which does not need a live data connection after installation. Then select **GW150914** to download real strain from GWOSC.

## Research question

**How sensitive is the inferred relative arrival time of GW150914 to the analyst's choice of frequency band and correlation window?**

1. Verify the synthetic injection with a known +7 ms L1 delay and inverted polarity.
2. Inspect the detector noise spectra and raw strain.
3. Run the sensitivity study for bands 35–150, 35–350 and 50–250 Hz, using windows of 0.3, 0.6 and 1.0 s.
4. Export the sweep table and compare the best lag, signed correlation and off-source control across trials.
5. Discuss systematic variation, search-boundary effects and why correlation is not detection significance.

The synthetic chirp is a mathematical test signal, not a waveform derived from general relativity. A positive lag means L1 arrives later than H1; a negative lag means earlier.

## Documentation and validation

- [Research methodology and limitations](GW-SIGNAL-LAB.md)
- [Regression tests](tests/test_analysis.py)
- [Experimental protocol](docs/EXPERIMENT.md)

Tests are designed to run offline on deterministic synthetic data. Live GWOSC retrieval and the full UI still require separate end-to-end validation. The application does not assess detector data-quality flags, calibration uncertainty, statistical detection significance or astrophysical parameters. A single off-source window is a qualitative comparison only. Variation across the sweep is not a confidence interval.

## Roadmap

- [x] Real-data and synthetic workflows
- [x] Signal conditioning and visualization
- [x] Parameter-sensitivity experiments
- [ ] Multiple catalog events and detector data-quality checks
- [ ] Noise-weighted matched filtering with physical waveform templates
- [ ] Background estimation and uncertainty quantification
- [ ] Independent research report using recorded experimental results

## References

- [Gravitational Wave Open Science Center](https://gwosc.org/)
- [GWpy documentation](https://gwpy.readthedocs.io/en/stable/)
- [SciPy signal processing](https://docs.scipy.org/doc/scipy/reference/signal.html)
- LIGO Scientific Collaboration and Virgo Collaboration, *Observation of Gravitational Waves from a Binary Black Hole Merger*, PRL 116, 061102 (2016). [DOI](https://doi.org/10.1103/PhysRevLett.116.061102)

## Attribution

Developed as a student computational physics research prototype with AI coding assistance. Public strain data are retrieved from GWOSC at runtime; follow GWOSC acknowledgement and data-use guidance. Independently verify and document results before using them in academic work.
