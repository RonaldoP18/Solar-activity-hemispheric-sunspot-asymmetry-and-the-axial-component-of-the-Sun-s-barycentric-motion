Full-record one-sided Hann periodograms; linear detrending; scipy.signal.periodogram scaling="spectrum".
Power is not a power spectral density. power_raw is in the square of the input unit; amplitude_rms_raw=sqrt(power_raw).
The square root of a spectrum-scaled periodogram is RMS spectral amplitude, not peak sinusoidal amplitude.
power_normalized=power_raw/max(power_raw in the displayed interval); amplitude_normalized=sqrt(power_normalized).
power_fraction_percent is the fraction of summed positive-frequency spectral-bin power, not the peak-normalized power.
Up to 20 local maxima per input series are ranked by raw power, separated by at least 3% in period.
No statistical significance is assigned to Fourier peaks. Weak peaks may be noise or spectral leakage.
Only up to five peaks per solar curve and three per axial curve are annotated to keep plots readable.
Colored markers identify up to five peaks per curve and the other curves' top-20 local maxima at those periods.
Overlapping markers are separated vertically and connected to their true peak positions; curve values are unchanged.
Each graph is exported as vector PDF and lossless 1000-dpi TIFF by default.
Period limits reproduce the article: MOS 0.15-140 yr; ARS 2.1-1500 yr; DRS 21-4500 yr.
Position unit: solar radii; velocity: m/s; acceleration: m/s^2; jerk: m/s^3. abs_ quantities are daily moduli before averaging/filtering.
See Dataset/SOURCES.csv for observational and reconstructed solar-data sources.