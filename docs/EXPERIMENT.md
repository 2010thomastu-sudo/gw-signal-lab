# Experimental protocol: GW150914 time-delay sensitivity

## Aim

Determine how the chosen conditioning band and pre-event window affect the relative lag estimate. This is a robustness study of an existing event, not a discovery claim.

## Variables

- Independent: frequency band (35–150, 35–350, 50–250 Hz); window duration (0.3, 0.6, 1.0 s).
- Dependent: maximizing lag in milliseconds, signed Pearson correlation and peak absolute off-source correlation.
- Controlled: detector pair, strain segment, sample rate, PSD estimation interval, filter order, lag-search range and event reference.

## Procedure

1. Record the Git commit and dependency versions. Run offline tests.
2. Run the seeded synthetic example. Compare the estimated delay with the +7 ms injection.
3. Load the real event and confirm GWOSC data availability. Independently check data-quality metadata before interpreting results.
4. Run the nine-trial sweep and export its CSV. Save each experiment's JSON and relevant plots.
5. Compare lag range across bands and windows. Mark any peak at a search boundary. Do not remove inconvenient outcomes.
6. Repeat the synthetic experiment with several preselected seeds to study noise sensitivity. Do not treat results as real observations.

## Results log (fill in after running)

| Dataset | Band / Hz | Window / s | Lag / ms | Signed r | Off-source max abs(r) | Boundary peak? |
| --- | --- | --- | --- | --- | --- | --- |
| | | | | | | |

## Discussion prompts

- Why does whitening use an estimated noise spectrum rather than a constant gain?
- How can filter bandwidth change the shape and ambiguity of the correlation peak?
- Why is a 0.244 ms sampling interval not a statistical uncertainty?
- Why is choosing a peak after searching multiple lags different from a predefined single-lag test?
- Why can a single off-source control not estimate a false-alarm probability?
- What additional evidence would be needed for a quantitative astrophysical result?

## Report structure

Abstract; physical background; research question; methods; validation; results; discussion; limitations; conclusion; references. Attach exported metadata, commit hash and the complete results table. Distinguish observed values from expectations. No real-data result has been fabricated here.
