The 24 maps and 88 band summaries use the article's unchanged Morlet coherence and 999 solar Fourier-phase surrogates.
Mean coherence and its nominal p-value are separate from the percentage of locally significant valid cells.
Area denominator: valid time/log2(period) cells in the band, excluding COI and the additional 0/10/100-year edge margins.
Phase convention: orbital times conjugate(solar); positive principal phase means orbital lead; right=in phase, left=antiphase.
phase_mean_deg is the circular mean arg(mean(exp(i*phase))), with equal weights over selected cells.
phase_resultant ranges from 0 (dispersed phase) to 1 (concentrated phase). A small resultant makes a single mean phase unrepresentative.
lag_mean_yr is the arithmetic mean of cellwise principal lags phase*period/(2*pi), with phase in [-pi,pi].
The principal-lag mean can cancel around the phase wrap. lag_equivalent_yr instead converts the circular mean at sqrt(band_min*band_max).
These are descriptive, modulo-period summaries, not a unique physical delay, a fitted response time, or a causality test.
Suffix band: all valid cells. Suffix significant: only valid cells with nominal local p<=0.05. No significant cells yields blank phase/lag fields.
Band p-values come from the distribution of surrogate band means, not an average of local p-values. No multiplicity correction was applied.
Phase means and lags do not have their own significance test; their subset uses local coherence significance.
Arrows are sampled only in valid cells with R2>=0.5, including cells without nominal significance. Black contours mark nominal local p<=0.05.
The white/black dotted boundary marks the COI. Pale edge strips mark the additional ARS/DRS margins.
Low-frequency regions with little valid temporal coverage require interpretation alongside the actual maps.
Maps are exported as mixed vector/raster PDF and lossless 600-dpi TIFF by default. PDF labels, arrows and contours are vector, with coherence rasterized at 600 dpi.