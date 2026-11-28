# Dataset: data sources

Input data for *Solar activity and the axial component of the Sun's barycentric motion*. Coverage below refers to the packaged files. Use these snapshots to reproduce the analyses; online records may have been updated.

## Solar series

| File / identifier | Contents and local coverage | Reference / documentation | Data source |
| --- | --- | --- | --- |
| `MOS and Cycles.xlsx` — MOS, Monthly Observational Series | Monthly total sunspot number, version 2.0; January 1750–July 2026. | [Clette and Lefèvre (2016)](https://doi.org/10.1007/s11207-016-1014-y) | [WDC-SILSO downloads](https://www.sidc.be/SILSO/datafiles) |
| `DHS.xlsx` — DHS, Direct Hemispheric Series | Monthly northern/southern sunspot numbers; July 1950–April 2026. Uccle observations followed by the international SILSO network. | [Uccle series documentation](https://www.sidc.be/SILSO/hemi5094); [SN version 2.0: Clette and Lefèvre (2016)](https://doi.org/10.1007/s11207-016-1014-y) | [WDC-SILSO hemispheric data](https://www.sidc.be/SILSO/monthlyhemisphericplot) |
| `EHS.xlsx` — EHS, Extended Hemispheric Series | Monthly northern/southern sunspot numbers; May 1874–October 2020. | [Veronig et al. (2021)](https://doi.org/10.1051/0004-6361/202141195) | [WDC-SILSO extended hemispheric catalogue](https://www.sidc.be/SILSO/extheminum) |
| `ARS.xlsx` — ARS, Annual Reconstructed Series | Annual sunspot numbers reconstructed from radiocarbon; 997 BCE–1899 CE. | Three source papers listed below. | CDS/VizieR catalogues below. |
| `DRS.xlsx` — DRS, Decadal Reconstructed Series | Decadal sunspot-group estimates from a multi-proxy reconstruction; supplied decade centres −6755 to 1885. | [Wu et al. (2018)](https://doi.org/10.1051/0004-6361/201731892) | [CDS/VizieR: J/A+A/615/A93](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/615/A93) |

The MOS, DHS and EHS workbooks also include source-provided 13-month-smoothed values.

### ARS source segments

| Segment | Reference article | Published data catalogue | Annual data (TSV) |
| --- | --- | --- | --- |
| 997–7 BCE | [Usoskin et al. (2025)](https://doi.org/10.1051/0004-6361/202555148) | [J/A+A/698/A182](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/698/A182) | [sn1000bc](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/698/A182/sn1000bc&-out.all&-out.max=unlimited) |
| 1–969 CE | [Usoskin et al. (2026)](https://doi.org/10.1051/0004-6361/202659038) | [J/A+A/708/A333](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/708/A333) | [sn1000ce](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/708/A333/sn1000ce&-out.all&-out.max=unlimited) |
| 971–1899 CE | [Usoskin et al. (2021)](https://doi.org/10.1051/0004-6361/202140711) | [J/A+A/649/A141](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/649/A141) | [osn](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/649/A141/osn&-out.all&-out.max=unlimited) |

ARS concatenates the annual `SN` estimates, with seven missing years filled using PCHIP. `ARS source segments.csv` records the original estimates and source DOIs. BCE dates are converted to astronomical years for analysis: year 0 corresponds to 1 BCE.

## JPL planetary ephemerides

DE440/DE441 provide the barycentric states used to derive the axial-motion series.

- **Reference article:** [Park et al. (2021), *The JPL Planetary and Lunar Ephemerides DE440 and DE441*](https://doi.org/10.3847/1538-3881/abd414).
- **Download directory for all kernels:** [NASA/JPL NAIF — planetary SPK files](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/).

Download `de440.bsp`, `de441_part-1.bsp` and `de441_part-2.bsp` into this folder, or set `AXIAL_KERNEL_DIR` as described in the main README. Both DE441 parts are required. These large files are not included in the repository ZIP.

## Reproduction

`SOURCES.csv` records the input sources; `input_manifest.json` records file sizes and checksums. Cite the original data providers and publications when reusing their data. For installation and execution order, see the [main README](../README.md).
