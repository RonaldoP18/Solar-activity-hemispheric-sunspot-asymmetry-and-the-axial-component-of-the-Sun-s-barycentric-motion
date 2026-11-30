# Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion

## Reproducibility and execution guide

This package derives axial time series of the Sun's barycentric motion, compares them with solar-activity records, and generates spectra, wavelet-coherence maps, tables, and article figures.

Two execution options are available:

1. **Complete workflow:** one command runs all stages in the required order.
2. **Individual stages:** each command runs a separate stage, allowing the results to be inspected before proceeding.

These instructions use **Windows Command Prompt (CMD)** and Python 3.13. The `set` and `activate.bat` commands below are specific to CMD.

Quick navigation:

- [Required files](#required-files)
- [Dataset sources and provenance](../Dataset/README.md)
- [Folder layout and input paths](#input-paths)
- [Python environment setup](#python-setup)
- [Complete workflow](#complete-workflow)
- [Individual stages and execution order](#individual-stages)
- [Direct module calls](#direct-module-calls)
- [Output locations](#output-locations)

<a id="required-files"></a>

## 1. Required files

The package contains seven Python modules in `Analysis code`, a `requirements.txt` file, the solar input data, and the aligned axial series. The following input files must be available with their original names and extensions:

```text
MOS and Cycles.xlsx
ARS.xlsx
ARS source segments.csv
DRS.xlsx
DHS.xlsx
EHS.xlsx
SOURCES.csv
```

MOS denotes the Monthly Observational Series, ARS the Annual Reconstructed Series, and DRS the Decadal Reconstructed Series. DHS and EHS denote the Direct and Extended Hemispheric Series.

To reconstruct the axial series from the ephemerides, the following kernels are also required:

```text
de440.bsp
de441_part-1.bsp
de441_part-2.bsp
```

The BSP kernels are not included in the compact repository archive. Download them from the official JPL/NAIF server:

- [DE440](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440.bsp)
- [DE441, part 1](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de441_part-1.bsp)
- [DE441, part 2](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de441_part-2.bsp)

The three kernels occupy approximately 3.4 GB. Solar-data sources are documented in `SOURCES.csv`; `input_manifest.json` records the hashes of the input files used in the study.

Microsoft Word, Microsoft Excel, and MATLAB are not required to run the calculations. The workbooks are read using Python libraries.

<a id="input-paths"></a>

## 2. Folder layout and input paths

The project can be stored on any drive or in any folder. Paths from the author's computer are not required. Output locations are determined relative to `Analysis code`, rather than the directory from which CMD was opened.

### Option A: input files inside Dataset

This is the standard repository layout:

```text
Project folder\
├── Analysis code\
├── Dataset\
│   ├── input workbooks and CSV files
│   └── BSP kernels
├── Axial motion series\
├── Figures\
└── Outputs\
```

Open the main project folder in File Explorer, click the address bar, type `cmd`, and press Enter. In that window, run:

```cmd
set "AXIAL_DATASET_DIR=%CD%\Dataset"
set "AXIAL_KERNEL_DIR=%CD%\Dataset"
```

### Option B: input files alongside Analysis code

The following test-folder layout is also supported. The folder named `Teste` can have any other name:

```text
Teste\
├── Analysis code\
├── ARS.xlsx
├── ARS source segments.csv
├── DHS.xlsx
├── DRS.xlsx
├── EHS.xlsx
├── MOS and Cycles.xlsx
├── SOURCES.csv
├── input_manifest.json
├── de440.bsp
├── de441_part-1.bsp
└── de441_part-2.bsp
```

Open CMD in the main folder and run the following commands **before entering Analysis code**:

```cmd
set "AXIAL_DATASET_DIR=%CD%"
set "AXIAL_KERNEL_DIR=%CD%"
```

Use only the command block corresponding to your layout. `%CD%` is replaced with the current directory when the command is executed.

If the inputs are stored elsewhere, specify their full paths. For example:

```cmd
set "AXIAL_DATASET_DIR=E:\Solar data"
set "AXIAL_KERNEL_DIR=F:\Ephemerides"
```

These settings apply to the current CMD window and do not require editing the Python files. They change the **input locations**; **outputs** remain in the main project folder containing `Analysis code`.

<a id="python-setup"></a>

## 3. Python environment setup

Install 64-bit Python 3.13. With CMD open in the main project folder, check the interpreter:

```cmd
py -3.13 --version
```

After setting the input paths as described above, create and activate the project environment:

```cmd
py -3.13 -m venv .venv
call ".venv\Scripts\activate.bat"
cd "Analysis code"
python -m pip install -r requirements.txt
```

This installs the versions pinned in `requirements.txt`. Environment creation and dependency installation are required only during initial setup. All subsequent commands assume that this environment is active and CMD is in `Analysis code`.

When opening a new CMD window, return to the main project folder, set the input paths again, activate the environment, and enter the code directory:

```cmd
call ".venv\Scripts\activate.bat"
cd "Analysis code"
```

The dependencies do not need to be reinstalled for every run.

<a id="complete-workflow"></a>

## 4. Complete workflow

After completing the setup, run:

```cmd
python run_analysis.py --steps all
```

This prepares the time series, calculates Fourier spectra, hemispheric sign agreement and wavelet coherence, exports the analysis outputs and article figures, writes the axial workbooks, and performs the consistency checks.

Ephemeris extraction and the 999-surrogate coherence calculations can take substantial time, depending on the computer. Progress is displayed in the terminal. Successful execution ends with:

```text
Requested steps completed.
```

**Explicitly use `--steps all` for the first complete reproduction.** Running `python run_analysis.py` without specifying stages requests output export and validation from existing calculations; it does not reconstruct the workflow from the ephemerides.

PDF and TIFF files are generated by default. To export analysis figures as PDF only, use:

```cmd
python run_analysis.py --steps all --no-tiff
```

The `--no-tiff` option applies to the analysis graphs in `Outputs`. Numbered article figures retain their own export settings.

<a id="individual-stages"></a>

## 5. Individual stages and execution order

Run **one command at a time**, waiting for it to finish before proceeding. There is no need to run `--steps all` when following this sequence.

| Order | Stage | Command |
| --- | --- | --- |
| 1 | Prepare the time series | `python run_analysis.py --steps prepare` |
| 2 | Export the axial workbooks | `python run_analysis.py --steps workbooks` |
| 3 | Calculate Fourier spectra | `python run_analysis.py --steps fourier` |
| 4 | Calculate hemispheric sign agreement | `python run_analysis.py --steps agreement` |
| 5 | Calculate wavelet coherence and significance | `python run_analysis.py --steps wavelet` |
| 6 | Export individual spectra, maps and summary tables | `python run_analysis.py --steps outputs` |
| 7 | Export the numbered article figures | `python run_analysis.py --steps article-figures` |
| 8 | Validate the outputs | `python run_analysis.py --steps validate` |

### Stage 1: prepare the time series

```cmd
python run_analysis.py --steps prepare
```

Reads the ephemerides, transforms the reference frame, calculates the axial quantities and their daily absolute values, applies filtering, and aligns the series to the solar cadences. It also prepares the hemispheric inputs. Aligned axial CSV files are written to `Axial motion series`; intermediate files are stored in `_work`.

An existing monthly ephemeris extraction can be reused when its input and method records are compatible.

### Stage 2: export the axial workbooks

```cmd
python run_analysis.py --steps workbooks
```

Writes `Axial range MOS.xlsx`, `Axial range ARS.xlsx`, and `Axial range DRS.xlsx` from the prepared CSV files. This stage requires stage 1 but does not depend on the statistical analyses.

### Stage 3: Fourier analysis

```cmd
python run_analysis.py --steps fourier
```

Calculates the spectra and internal numerical tables. Individual graphs and tables containing up to 20 peaks per series are exported in stage 6.

### Stage 4: hemispheric sign agreement

```cmd
python run_analysis.py --steps agreement
```

Calculates sign agreement between hemispheric dominance and `F(t) = -z(t)`, using the activity thresholds and 999 surrogates specified in the method. The resulting tables are stored in `_work\numerical`.

### Stage 5: wavelet coherence

```cmd
python run_analysis.py --steps wavelet
```

Calculates the 24 pairs between MOS, ARS or DRS and the signed axial quantities or their absolute values. Local and band-mean p-values are estimated using 999 solar surrogates while holding the orbital series fixed. Numerical maps and checkpoints are stored in `_work`.

### Stage 6: individual spectra, maps and summary tables

```cmd
python run_analysis.py --steps outputs
```

Generates 44 analysis graphs and three summary tables in CSV and XLSX formats. Fourier and wavelet calculations must be available before exporting the complete set.

This stage exports both PDF and TIFF. For analysis PDFs only:

```cmd
python run_analysis.py --steps outputs --no-tiff
```

### Stage 7: numbered article figures

```cmd
python run_analysis.py --steps article-figures
```

Generates Figures 3-10 and the specified standalone panels from the prepared series and analysis results. Figures 1 and 2 are supplied schematics, rather than calculated outputs of this stage.

### Stage 8: validation

```cmd
python run_analysis.py --steps validate
```

Checks the reference-frame rotation, aligned series, spectral identities, numerical map structure, exported tables, TIFF resolution and peak-marker spacing. The report is written to `_work\numerical\organized_validation.json`.

If analysis figures were exported with `--no-tiff`, use the same option for validation:

```cmd
python run_analysis.py --steps validate --no-tiff
```

The study version expects 3,319 MOS records, 2,896 ARS records, 865 DRS records, 24 wavelet maps, 88 band-variable combinations, and 44 analysis graphs, each in PDF and TIFF under the default export settings. These integrity checks do not, by themselves, validate the scientific hypothesis.

<a id="direct-module-calls"></a>

## 6. Direct module calls

Only `run_analysis.py` starts a workflow automatically from the command line. The other Python files contain functions: running `python fourier.py` alone, for example, does not start an analysis.

For individual execution, the `--steps` commands above are recommended. Functions can also be called directly from CMD while the environment is active and the current directory is `Analysis code`.

### Fourier analysis only, including its graphs

After preparing the time series:

```cmd
python -c "import fourier; fourier.compute_fourier_run(); fourier.export_fourier_outputs()"
```

This command does not require new wavelet calculations.

### One wavelet interval at a time

After preparing the series, each interval can be calculated separately:

```cmd
python -c "import wavelet; wavelet.wavelet_analysis_calculate('MOS', 999, 2)"
```

```cmd
python -c "import wavelet; wavelet.wavelet_analysis_calculate('ARS', 999, 2)"
```

```cmd
python -c "import wavelet; wavelet.wavelet_analysis_calculate('DRS', 999, 2)"
```

Once all three intervals have been calculated, export the individual maps and complete summary table:

```cmd
python -c "import wavelet; wavelet.export_wavelet_outputs()"
```

The final command requires results for all three intervals.

<a id="output-locations"></a>

## 7. Output locations and formats

If `Analysis code` is inside a folder named `Teste`, the output folders are created inside `Teste`, regardless of where the input files are stored:

| Folder | Contents |
| --- | --- |
| `Axial motion series` | Three aligned series in CSV and, after workbook export, XLSX. |
| `Outputs\Fourier analysis solar` | Eight individual/combined power and amplitude spectra; a table of up to 20 peaks per solar series. |
| `Outputs\Fourier analysis axial` | Twelve spectra, separated by interval and by signed/absolute quantities; a table of up to 20 peaks per quantity and interval. |
| `Outputs\wavelet coherence analysis` | Twenty-four individual maps and a table of 88 band-variable combinations. |
| `Figures` | Numbered article figures and standalone panels. |
| `_work\numerical` | Numerical spectra, hemispheric agreement, numerical maps, metadata and validation reports. |
| `_work\cache` | Monthly ephemeris bases and simulation checkpoints. |

Output folders are reused, and files with the same names may be overwritten. The routines do not modify the Word manuscript or the solar input workbooks.

Analysis graphs are exported as PDF and TIFF by default. Spectra have vector PDFs and 1000-dpi TIFFs; coherence maps have mixed vector/raster PDFs and 600-dpi TIFFs. `--no-tiff` limits analysis-graph export to PDF. `--tiff` remains accepted, although TIFF is already enabled by default. CSV files retain numerical values; XLSX display formatting does not determine the precision used in calculations.

Colored markers identify up to five peaks per curve and local maxima of the other quantities at those periods. Visually overlapping markers are separated vertically and connected to their true peak positions by thin guides. Curve and table values are not displaced. Numerical annotations remain linked to the original peaks.

## 8. Repeating stages and resuming calculations

To redraw analysis outputs without recalculating the surrogates:

```cmd
python run_analysis.py --steps outputs validate
```

To repeat the daily ephemeris extraction:

```cmd
python run_analysis.py --steps prepare --force-ephemerides
```

After changing inputs or processing, recalculate the dependent analyses before exporting graphs. `--force-ephemerides` forces ephemeris extraction but does not clear Monte Carlo checkpoints.

Checkpoints are saved every 100 surrogates and at completion. Resumed calculations reuse the most recent compatible checkpoint. If an incompatible-checkpoint error occurs, archive the affected interval's file outside `_work\cache` (`MOS_checkpoint.npz`, `ARS_checkpoint.npz`, or `DRS_checkpoint.npz`) and repeat the wavelet stage. To rerun all 999 surrogates from the beginning, also archive any completed checkpoint for that interval.

## 9. Methods and interpretation of the tables

- The reference frame is fixed and non-corotating, with solar-equatorial axes and its origin at the Solar System Barycenter. The adopted J2000 solar pole is RA = 286.13 degrees and Dec = 63.87 degrees. Absolute values are calculated daily before averaging and filtering.
- Orbital filtering uses real ephemeris values beyond the solar endpoints. ARS uses 200 additional years at each endpoint; DRS uses a broader context before the 2-year and 20-year filters. MOS uses monthly means without this additional low-pass filtering.
- Fourier analysis uses one-sided Hann periodograms, linear detrending and `scaling='spectrum'`. Spectral power is not power spectral density. RMS spectral amplitude is the square root of spectral power. Peak ranking is not a significance test.
- WTC uses a complex Morlet wavelet with dimensionless frequency 6, 1/12-octave scale spacing, time/scale smoothing, and 999 solar Fourier-phase surrogates. Observed inputs are detrended and standardized. COI-affected cells and the additional edge margins are excluded.
- `p_mean_band` tests observed band-mean coherence against the surrogate band-mean distribution; it is not the average of local p-values. Significant area is the percentage of valid band cells with local p <= 0.05. P-values are nominal, without correction for multiple comparisons.
- Mean phase is circular, with its concentration reported by `phase_resultant`. Columns distinguish the entire valid band from its locally significant cells. The mean of principal cellwise lags and the lag equivalent to mean circular phase at the band's central period are distinct descriptors, defined in the output README. Neither is a unique physical response time.
- The hemispheric agreement test randomizes the Fourier phases of N-S, rather than randomizing the hemispheres independently. Sign agreement is evaluated synchronously, without fitting a time lag.

## 10. Python modules

| File | Purpose |
| --- | --- |
| `run_analysis.py` | Execution commands, stage ordering and validation. |
| `settings.py` | Paths, figure style, annotation placement and exports. |
| `data_processing.py` | Reference-frame transformation, derivatives, filtering, averaging and temporal alignment. |
| `fourier.py` | Power/amplitude spectra, peaks and Fourier figures. |
| `wavelet.py` | Coherence, surrogates, maps, phases and band-summary tables. |
| `hemispheres.py` | Hemispheric sign agreement and comparison panels. |
| `overlays.py` | Solar-activity overlays with axial acceleration. |

The repository archive includes the seven modules, this README, `requirements.txt`, the documented inputs, aligned CSVs, summary tables and article figures. It also includes all 44 analysis graphs in both PDF and TIFF, kept in their existing analysis folders under `Outputs`. Download the BSP kernels from the official links. `.venv`, `__pycache__` and `_work` are local environments or regenerable files and are not included.

## Authorship and AI assistance

Author: **Ronaldo Coelho Pereira**, researcher and master's student in Aerospace Engineering, Federal University of Rio Grande do Norte (UFRN), Graduate Program in Aerospace Engineering (PPGEA).

The results form part of the master's dissertation *Uma investigação sobre a influência planetária na variabilidade dos ciclos solares* (*An investigation into planetary influence on the variability of solar cycles*). The article is titled *Solar activity and the axial component of the Sun's barycentric motion*.

The code headers record assistance from **OpenAI ChatGPT GPT6.1 Sol** in code development, as declared by the author.
