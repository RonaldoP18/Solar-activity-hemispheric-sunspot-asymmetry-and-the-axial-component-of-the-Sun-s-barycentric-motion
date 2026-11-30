"""fourier.py

Author: Ronaldo Coelho Pereira
Role: Master's student and researcher
Field: Aerospace Engineering
Institution: Federal University of Rio Grande do Norte (UFRN)
Program: Graduate Program in Aerospace Engineering (PPGEA)
Research: Master's dissertation "Uma investigação sobre a influência planetária
na variabilidade dos ciclos solares".
Article: "Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion".
Purpose: Calculate solar and axial Fourier spectra, identify peaks, and export figures and tables.
Method: Prepared MOS/ARS/DRS series; one-sided Hann periodograms with linear detrending
and spectrum scaling. RMS spectral amplitude is the square root of spectral power.
Up to 20 local maxima are ranked per series, with at least 3% period separation.
AI assistance (author-reported): OpenAI ChatGPT GPT6.1 Sol; code development.
"""
from __future__ import annotations
import data_processing
from types import SimpleNamespace
from settings import output_directory, save_analysis_figure, write_result_table
from pathlib import Path
import sys
import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import periodogram, find_peaks
from settings import publication_style_configure
from settings import publication_style_save_publication
from settings import peak_labels_register_peaks
import json
from settings import config_paths_RESULTS
from settings import config_paths_aligned_path
from settings import config_paths_TAGS
from data_processing import solar_spectrum_SERIES
from data_processing import solar_spectrum_calcular_espectro
import argparse
import hashlib
import importlib.util
import matplotlib
from matplotlib.ticker import FuncFormatter
from settings import config_paths_portable_metadata
from settings import config_paths_DATASET
from settings import config_paths_CACHE
from settings import config_paths_FIGURES
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
from settings import peak_labels_place_peak_labels

                                             
axial_spectrum__project = Path(__file__).resolve().parent
sys.path.insert(0, str(axial_spectrum__project))
axial_spectrum_VARIABLES = {'z_Rsun': ('$z(t)$', 'R☉', '#285F9E'), 'vz_m_s': ('$v_z(t)$', 'm s⁻¹', '#E07A22'), 'az_m_s2': ('$a_z(t)$', 'm s⁻²', '#248A69'), 'jz_m_s3': ('$j_z(t)$', 'm s⁻³', '#8B5AA5')}
axial_spectrum_MODULES = {'abs_z_Rsun': ('$|z(t)|$', 'R☉', '#285F9E'), 'abs_vz_m_s': ('$|v_z(t)|$', 'm s⁻¹', '#E07A22'), 'abs_az_m_s2': ('$|a_z(t)|$', 'm s⁻²', '#248A69'), 'abs_jz_m_s3': ('$|j_z(t)|$', 'm s⁻³', '#8B5AA5')}
axial_spectrum_INTERVALS = {'MOS': {'dt': 1 / 12, 'range': (0.15, 140), 'label': 'monthly', 'source': 'MOS.csv', 'display': '1750–2026 CE'}, 'ARS': {'dt': 1.0, 'range': (2.1, 1500), 'label': 'annual', 'source': 'ARS.csv', 'display': '997 BCE–1899 CE'}, 'DRS': {'dt': 10.0, 'range': (21, 4500), 'label': 'decadal', 'source': 'DRS.csv', 'display': '6755 BCE–1885 CE'}}
axial_spectrum_REFERENCE_PERIODS = [(0.2408, 'Mercury'), (0.6152, 'Venus'), (1.0, 'Earth'), (1.8808, 'Mars'), (11.862, 'Jupiter'), (19.86, 'J–S'), (29.457, 'Saturn'), (84.017, 'Uranus'), (164.79, 'Neptune')]
plt.rcParams.update({'font.family': 'Times New Roman', 'font.size': 9, 'axes.titlesize': 11, 'axes.labelsize': 9, 'legend.fontsize': 8, 'figure.dpi': 140, 'savefig.dpi': 300, 'axes.spines.top': False, 'axes.spines.right': False})

def axial_spectrum_get_years(frame: pd.DataFrame, name: str) -> tuple[float, float]:
    if name == 'MOS':
        return (float(np.floor(frame['decimal_year'].iloc[0])), float(np.floor(frame['decimal_year'].iloc[-1])))
    if name == 'ARS':
        years = pd.to_numeric(frame['year_astro'], errors='coerce').dropna()
        return (float(np.floor(years.min())), float(np.floor(years.max())))
    return (float(np.floor(frame['decimal_year'].iloc[0])), float(np.floor(frame['decimal_year'].iloc[-1])))

def axial_spectrum_five_peaks(period: np.ndarray, power: np.ndarray, low: float, high: float) -> np.ndarray:
    valid = np.isfinite(period) & np.isfinite(power) & (period >= low) & (period <= high)
    ids = np.flatnonzero(valid)
    if not len(ids):
        return np.array([], dtype=int)
    local, _ = find_peaks(power[ids])
    candidates = ids[local]
    if not len(candidates):
        candidates = ids
    candidates = candidates[np.argsort(power[candidates])[::-1]]
    chosen = []
    for idx in candidates:
        if power[idx] < 0.01 * np.nanmax(power[ids]):
            continue
        p = period[idx]
        if all((abs(np.log(p / period[j])) >= np.log(1.03) for j in chosen)):
            chosen.append(int(idx))
        if len(chosen) == 5:
            break
    return np.asarray(chosen, dtype=int)

def axial_spectrum_spectrum(series: np.ndarray, dt: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x = np.asarray(series, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 8:
        raise ValueError('Série curta demais para periodograma.')
    freq, pxx = periodogram(x, fs=1.0 / dt, window='hann', detrend='linear', return_onesided=True, scaling='spectrum')
    use = freq > 0
    period = 1.0 / freq[use]
    power = pxx[use]
    order = np.argsort(period)
    period, power = (period[order], power[order])
    amplitude = np.sqrt(np.maximum(power, 0))
    return (period, power, amplitude)

def axial_spectrum_annotate_peaks(ax, period, curve, pids, color, row_index):
    points = []
    for idx in pids:
        ax.scatter(period[idx], curve[idx], s=24, marker='o', facecolor=color, edgecolor='white', linewidth=0.65, zorder=5)
        points.append({'x': period[idx], 'y': curve[idx], 'color': color, 'text': f'{period[idx]:.3g} yr'})
    peak_labels_register_peaks(ax, points)

def axial_spectrum_add_reference_lines(ax, low, high):
    for p, label in axial_spectrum_REFERENCE_PERIODS:
        if low <= p <= high:
            ax.axvline(p, color='#777777', linestyle=':', linewidth=0.65, alpha=0.52, zorder=0)
            ax.text(p, 0.965, label, transform=ax.get_xaxis_transform(), rotation=90, ha='center', va='top', fontsize=6.4, color='#555555', clip_on=True)

                                              
def compute_fourier_run():
    solar_rows = []
    solar_peaks = []
    axial_rows = []
    axial_peaks = []
    concentrations = []
    spectra = {}
    for tag in config_paths_TAGS:
        f = pd.read_csv(config_paths_aligned_path(tag))
        dt = solar_spectrum_SERIES[tag][2]
        limits = solar_spectrum_SERIES[tag][3]
        bins, freq, p, power, norm, peaks = solar_spectrum_calcular_espectro(f.solar.to_numpy(), dt, limits)
        spectra[tag, 'solar'] = (p, norm)
        for k in range(len(p)):
            solar_rows.append({'serie': tag, 'n_amostras': len(f), 'cadencia_anos': dt, 'bin_fft': bins[k], 'frequencia_ano_inverso': freq[k], 'periodo_anos': p[k], 'potencia': power[k], 'potencia_normalizada': norm[k], 'amplitude_espectral': np.sqrt(power[k]), 'amplitude_normalizada': np.sqrt(norm[k])})
        for rank, k in enumerate(peaks, 1):
            solar_peaks.append({**solar_rows[-len(p) + k], 'ordem': rank})
        for group, variables in [('assinadas', axial_spectrum_VARIABLES), ('modulos', axial_spectrum_MODULES)]:
            for var, (symbol, unit, color) in variables.items():
                p, power, amp = axial_spectrum_spectrum(f[var].to_numpy(), dt)
                use = (p >= limits[0]) & (p <= limits[1])
                norm = power / power[use].max()
                spectra[tag, var] = (p, norm)
                peaks = axial_spectrum_five_peaks(p, power, *limits)
                for k in range(len(p)):
                    axial_rows.append({'intervalo': tag, 'cadencia': axial_spectrum_INTERVALS[tag]['label'], 'tipo': group, 'variavel': symbol, 'variable_column': var, 'periodo_anos': p[k], 'frequencia_ano_inverso': 1 / p[k], 'potencia': power[k], 'potencia_normalizada': norm[k], 'amplitude_espectral': amp[k], 'amplitude_normalizada': np.sqrt(norm[k])})
                for rank, k in enumerate(peaks, 1):
                    axial_peaks.append({**axial_rows[-len(p) + k], 'ordem_no_grafico': rank})
                if var == 'az_m_s2':
                    k = int(np.argmax(power))
                    ids = np.arange(max(0, k - 1), min(len(p), k + 2))
                    concentrations.append({'series': tag, 'dominant_period_yr': p[k], 'three_bin_power_percent': 100 * power[ids].sum() / power.sum()})
    for name, rows in [('solar_spectra.csv', solar_rows), ('solar_peaks.csv', solar_peaks), ('axial_spectra.csv', axial_rows), ('axial_peaks.csv', axial_peaks), ('acceleration_power_concentration.csv', concentrations)]:
        pd.DataFrame(rows).to_csv(config_paths_RESULTS / name, index=False)
    matches = [('MOS', 11.06, ['abs_z_Rsun'], 11.06), ('MOS', 5.88, ['abs_z_Rsun', 'abs_vz_m_s', 'abs_az_m_s2'], 5.76), ('ARS', 11.05, ['abs_z_Rsun'], 11.05), ('ARS', 11.87, list(axial_spectrum_VARIABLES), 11.87), ('ARS', 160.89, ['z_Rsun'], 152.42), ('ARS', 68.95, ['abs_jz_m_s3'], 70.63), ('DRS', 68.11, ['abs_jz_m_s3'], 68.11), ('DRS', 83.98, ['z_Rsun', 'vz_m_s'], 83.98)]
    rows = []
    for tag, target, variables, solar_target in matches:
        sp, sn = spectra[tag, 'solar']
        si = int(np.argmin(abs(sp - solar_target)))
        for var in variables:
            op, on = spectra[tag, var]
            oi = int(np.argmin(abs(op - target)))
            rows.append({'series': tag, 'axial_period_yr': op[oi], 'variable': var, 'relative_axial_power_percent': 100 * on[oi], 'solar_period_yr': sp[si], 'relative_solar_power_percent': 100 * sn[si]})
    pd.DataFrame(rows).to_csv(config_paths_RESULTS / 'Table_02_spectral_correspondences.csv', index=False)
    print('Fourier: 3 solar spectra, 24 axial spectra; peak and correspondence tables written.', flush=True)

                                                  
matplotlib.use('Agg')
plot_solar_spectrum_DEFAULT_PROJECT = Path(__file__).resolve().parent
plot_solar_spectrum_STEM = 'Figure_03'

def plot_solar_spectrum_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def plot_solar_spectrum_main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, default=None)
    parser.add_argument('--output', type=Path, default=config_paths_FIGURES)
    parser.add_argument('--preview-only', action='store_true')
    args = parser.parse_args()
    local = next((p for p in Path(__file__).resolve().parents if (p / 'publication_style.py').exists()), None)
    project = (args.project or local or plot_solar_spectrum_DEFAULT_PROJECT).resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(project))
    source = Path(data_processing.__file__)
    original = SimpleNamespace(**{k.removeprefix('solar_spectrum_'):v for k,v in vars(data_processing).items() if k.startswith('solar_spectrum_')})
    publication_style_configure()
    data = config_paths_DATASET
    inputs = [data / name for name in ('MOS and Cycles.xlsx', 'ARS.xlsx', 'DRS.xlsx')]
    protected = {str(path): plot_solar_spectrum_digest(path) for path in [source, *inputs]}
    values = {'MOS': original.ler_serie(inputs[0], 'Dados', 0, 1, 1750 * 12, 2026 * 12 + 6, mensal=True), 'ARS': original.ler_serie(inputs[1], None, 1, 2, -996, 1899), 'DRS': original.ler_serie(inputs[2], None, 0, 2, -6755, 1885, passo=10)}
    reference = pd.read_csv(config_paths_RESULTS / 'solar_peaks.csv')
    labels = {'MOS': 'MOS · Monthly SSN (Jan 1750–Jul 2026)', 'ARS': 'ARS · Annual SSN (997 BCE–1899 CE)', 'DRS': 'DRS · Decadal GSN (6755 BCE–1885 CE)'}
    fig, ax = plt.subplots(figsize=(7.48, 4.08))
    fig.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.185)
    points, numeric = ([], [])
    for tag, values_tag in values.items():
        _, _, dt, limits, color = original.SERIES[tag]
        _, _, period, _, power, peaks = original.calcular_espectro(values_tag, dt, limits)
        known = reference[reference.serie == tag].sort_values('ordem')
        assert len(peaks) == len(known) == 5
        assert np.allclose(period[peaks], known.periodo_anos, rtol=1e-10, atol=1e-10)
        assert np.allclose(power[peaks], known.potencia_normalizada, rtol=1e-10, atol=1e-10)
        mask = (period >= limits[0]) & (period <= limits[1])
        ax.plot(period[mask], power[mask], color=color, lw=1.25, label=labels[tag])
        for index in peaks:
            ax.plot(period[index], power[index], 'o', color=color, ms=3.6, zorder=4)
            points.append({'x': period[index], 'y': power[index], 'color': color, 'text': f'{period[index]:.2f}'})
            numeric.append({'series': tag, 'period_yr': float(period[index]), 'normalized_power': float(power[index])})
    for period, name in original.CICLOS.items():
        ax.axvline(period, color='#A8ADB3', lw=0.8, ls=':', zorder=0)
        ax.text(period, 1.155, name, ha='center', va='bottom', fontsize=8, color='#555D67')
    ax.set(xscale='log', xlim=(1, 4500), ylim=(0, 1.22), xlabel='Period (yr)', ylabel='Normalized power')
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x:,.0f}'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:.1f}'))
    ax.grid(which='major', color='#D9DEE3', linewidth=0.65, alpha=0.8)
    ax.spines[['top', 'right']].set_visible(False)
    legend = ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.18), fontsize=7.5, frameon=False, ncol=3, columnspacing=1.2, handlelength=1.8, handletextpad=0.45, borderaxespad=0)
    peak_labels_register_peaks(ax, points)
    if args.preview_only:
        import os
        os.environ['ARTICLE_PREVIEW_ONLY'] = '1'
    publication_style_save_publication(fig, out / f'{plot_solar_spectrum_STEM}.png')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend_box = legend.get_window_extent(renderer)
    assert fig.bbox.contains(legend_box.x0, legend_box.y0)
    assert fig.bbox.contains(legend_box.x1, legend_box.y1)
    text_boxes = [text.get_window_extent(renderer) for text in legend.get_texts()]
    assert max((box.y0 for box in text_boxes)) - min((box.y0 for box in text_boxes)) < 0.1
    assert all((not a.overlaps(b) for i, a in enumerate(text_boxes) for b in text_boxes[i + 1:]))
    xlabel_box = ax.xaxis.label.get_window_extent(renderer)
    assert not legend_box.overlaps(xlabel_box)
    assert all((plot_solar_spectrum_digest(Path(path)) == checksum for path, checksum in protected.items()))
    pd.DataFrame(numeric).to_csv(config_paths_RESULTS / 'solar_plotted_peaks.csv', index=False, float_format='%.14g')
    validation = {'legend_columns': 3, 'legend_rows': 1, 'legend_not_clipped': True, 'legend_labels_do_not_overlap': True, 'legend_clear_of_x_axis_label': True, 'peak_values_identical_to_original': True, 'original_sources_unchanged': True, 'input_sha256': protected, 'labels': labels, 'shortening': "Removed 'reconstructed' from the annual and decadal legend entries; retained series names, cadence, SSN/GSN and full intervals.", 'width_mm': 7.48 * 25.4, 'height_mm': 4.08 * 25.4, 'previous_height_mm': 4.6 * 25.4}
    (config_paths_RESULTS / 'Figure_03_verification.json').write_text(json.dumps(config_paths_portable_metadata(validation), ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({key: value for key, value in validation.items() if key not in ('input_sha256', 'labels')}, indent=2))
    plt.close(fig)

                                                                 
FOURIER_NOTE = '''Full-record one-sided Hann periodograms; linear detrending; scipy.signal.periodogram scaling="spectrum".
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
See Dataset/SOURCES.csv for observational and reconstructed solar-data sources.'''

def top_twenty(period,power,limits):
    ids=np.flatnonzero((period>=limits[0])&(period<=limits[1]))
    local,_=find_peaks(power[ids]);candidates=ids[local]
    chosen=[]
    for k in candidates[np.argsort(power[candidates])[::-1]]:
        if power[k]>0 and all(abs(np.log(period[k]/period[j]))>=np.log(1.03) for j in chosen):chosen.append(int(k))
        if len(chosen)==20:break
    return chosen

def spectral_inputs():
    records={}
    for tag,cfg in axial_spectrum_INTERVALS.items():
        frame=pd.read_csv(config_paths_aligned_path(tag))
        solar_label='GSN' if tag=='DRS' else 'SSN'
        variables={'solar':(f'{solar_label}(t)',solar_label,'solar'),
            **{key:(expr,unit,'signed') for key,(expr,unit,color) in axial_spectrum_VARIABLES.items()},
            **{key:(expr,unit,'absolute') for key,(expr,unit,color) in axial_spectrum_MODULES.items()}}
        for variable,(expression,unit,group) in variables.items():
            period,power,amplitude=axial_spectrum_spectrum(frame[variable].to_numpy(),cfg['dt'])
            mask=(period>=cfg['range'][0])&(period<=cfg['range'][1])
            norm=power/power[mask].max()
            peaks=top_twenty(period,power,cfg['range'])
            records[tag,variable]=dict(tag=tag,variable=variable,expression=expression,unit=unit,group=group,
                period=period,power=power,amplitude=amplitude,norm=norm,mask=mask,peaks=peaks,
                dt=cfg['dt'],sample_count=len(frame),limits=cfg['range'])
    return records

def plot_spectral_output(records,selection,kind,path,comparison=False,tiff=True):
    from settings import publication_style_configure,peak_labels_register_peaks,peak_labels_place_peak_labels,draw_peak_markers
    publication_style_configure()
    fig,ax=plt.subplots(figsize=(190/25.4,92/25.4))
    fig.subplots_adjust(left=.085,right=.985,bottom=.22,top=.93)
    points=[];domains=[];handles=[];markers={}
    for tag,var in selection:
        r=records[tag,var];domains.append(r['limits']);mask=r['mask']
        if var=='solar':
            color=dict(MOS='#235B91',ARS='#B73639',DRS='#2F7447')[tag]
            label=f"{tag} · {'GSN' if tag=='DRS' else 'SSN'}"
        else:
            color=(axial_spectrum_MODULES if r['group']=='absolute' else axial_spectrum_VARIABLES)[var][2]
            label=r['expression']
        y=r['norm'] if kind=='power' else np.sqrt(r['norm'])
        line,=ax.plot(r['period'][mask],y[mask],color=color,lw=1.05,
            ls=(0,(1.2,1.8)) if r['group']=='absolute' else '-',label=label)
        handles.append(line)
        for k in r['peaks'][:5 if var=='solar' else 3]:
            x,value=r['period'][k],y[k]
            points.append(dict(x=x,y=value,color=color,text=f'{x:.2f}'.rstrip('0').rstrip('.') if x>=1 else f'{x:.3f}'))
        for k in r['peaks'][:5]:
            x,value=r['period'][k],y[k]
            markers[tag,var,int(k)]=dict(x=float(x),y=float(value),color=color,series=tag,variable=var)
    marked_periods=sorted({point['x'] for point in markers.values()})
    for tag,var in selection:
        r=records[tag,var]
        color=dict(MOS='#235B91',ARS='#B73639',DRS='#2F7447')[tag] if var=='solar' else (axial_spectrum_MODULES if r['group']=='absolute' else axial_spectrum_VARIABLES)[var][2]
        y=r['norm'] if kind=='power' else np.sqrt(r['norm'])
        for marked_period in marked_periods:
            for k in r['peaks']:
                if np.isclose(r['period'][k],marked_period,rtol=1e-10,atol=1e-12):
                    markers[tag,var,int(k)]=dict(x=float(r['period'][k]),y=float(y[k]),color=color,series=tag,variable=var)
    low=min(d[0] for d in domains);high=max(d[1] for d in domains)
    if selection[0][1]!='solar':
        first=records[selection[0]]
        ax.text(0,1.035,f"{first['tag']} · {'absolute values' if first['group']=='absolute' else 'signed quantities'}",
            transform=ax.transAxes,ha='left',va='bottom',fontsize=9)
    ax.set(xscale='log',xlim=(low,high),ylim=(0,1.24),xlabel='Period (yr)',
        ylabel='Normalized power' if kind=='power' else 'Normalized RMS amplitude')
    ax.grid(which='major',color='#d9dee3',lw=.55,alpha=.8)
    ax.legend(handles=handles,ncol=len(handles),loc='upper center',bbox_to_anchor=(.5,-.16),
        frameon=False,fontsize=8.0,handlelength=2,columnspacing=1.3)
    marker_records=draw_peak_markers(ax,list(markers.values()))
    if any(abs(m['vertical_offset_pt'])>.1 for m in marker_records):
        fig.text(.5,.012,'Overlapping peak markers separated vertically; curves unchanged.',
            ha='center',va='bottom',fontsize=6.5,color='#444444')
    peak_labels_register_peaks(ax,points)
    peak_labels_place_peak_labels(fig)
    save_analysis_figure(fig,path,tiff=tiff)
    plt.close(fig)
    return {'figure':Path(path).name,'kind':kind,'markers':marker_records,'curve_values_unchanged':True}

def export_fourier_outputs(tiff=True):
    records=spectral_inputs();solar_rows=[];axial_rows=[]
    solar_dir=output_directory('Fourier analysis solar')
    axial_dir=output_directory('Fourier analysis axial')
    for r in records.values():
        rows=solar_rows if r['group']=='solar' else axial_rows
        for rank,k in enumerate(r['peaks'],1):
            rows.append(dict(series=r['tag'],group=r['group'],variable=r['variable'],rank=rank,
                period_yr=float(r['period'][k]),frequency_per_yr=float(1/r['period'][k]),
                power_raw=float(r['power'][k]),amplitude_rms_raw=float(r['amplitude'][k]),
                power_normalized=float(r['norm'][k]),amplitude_normalized=float(np.sqrt(r['norm'][k])),
                power_fraction_percent=float(100*r['power'][k]/r['power'].sum()),
                input_unit=r['unit'],sample_count=r['sample_count'],cadence_yr=r['dt']))
    write_result_table(pd.DataFrame(solar_rows),solar_dir,'Solar top 20 peaks',FOURIER_NOTE,split_column='series')
    write_result_table(pd.DataFrame(axial_rows),axial_dir,'Axial top 20 peaks',FOURIER_NOTE,split_column='series')
    for directory in [solar_dir,axial_dir]:(directory/'README.txt').write_text(FOURIER_NOTE,encoding='utf-8')
    layouts=[]
    for kind in ['power','amplitude']:
        layouts.append(plot_spectral_output(records,[(t,'solar') for t in config_paths_TAGS],kind,solar_dir/f'All solar {kind}',True,tiff))
        for tag in config_paths_TAGS:
            layouts.append(plot_spectral_output(records,[(tag,'solar')],kind,solar_dir/f'{tag} {kind}',tiff=tiff))
            for group,vs in [('signed',axial_spectrum_VARIABLES),('absolute',axial_spectrum_MODULES)]:
                layouts.append(plot_spectral_output(records,[(tag,v) for v in vs],kind,axial_dir/f'{tag} {group} {kind}',tiff=tiff))
    (config_paths_RESULTS/'fourier_marker_layout.json').write_text(json.dumps(layouts,indent=2),encoding='utf-8')
    print('Fourier outputs: 8 solar and 12 axial graphs; two peak-summary tables.',flush=True)

                                                 
matplotlib.use('Agg')
plot_axial_spectra_DEFAULT_PROJECT = Path(__file__).resolve().parent
plot_axial_spectra_STEM = 'Figure_04'

def plot_axial_spectra_sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def plot_axial_spectra_period_label(value):
    if value < 1:
        return f'{value:.3f}'
    return f'{value:.2f}'.rstrip('0').rstrip('.')

def plot_axial_spectra_main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, default=None)
    parser.add_argument('--output', type=Path, default=config_paths_FIGURES)
    parser.add_argument('--preview-only', action='store_true')
    args = parser.parse_args()
    in_package = next((p for p in Path(__file__).resolve().parents if (p / 'publication_style.py').exists()), None)
    project = (args.project or in_package or plot_axial_spectra_DEFAULT_PROJECT).resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(project))
    source_code = Path(__file__)
    source = SimpleNamespace(**{k.removeprefix('axial_spectrum_'):v for k,v in globals().items() if k.startswith('axial_spectrum_')})
    publication_style_configure()
    plt.rcParams.update({'font.size': 8.5, 'axes.labelsize': 9.5, 'xtick.labelsize': 8.0, 'ytick.labelsize': 8.0, 'legend.fontsize': 9, 'figure.dpi': 160, 'axes.linewidth': 0.65, 'lines.dash_capstyle': 'round'})
    peak_catalogue = pd.read_csv(config_paths_RESULTS / 'axial_peaks.csv')
    files = [source_code, project / 'settings.py'] + [config_paths_aligned_path(tag) for tag in source.INTERVALS]
    before = {str(path): plot_axial_spectra_sha256(path) for path in files}
    fig, axes = plt.subplots(3, 2, figsize=(190 / 25.4, 8.75), sharey=True)
    fig.subplots_adjust(left=0.085, right=0.987, bottom=0.065, top=0.9, wspace=0.145, hspace=0.375)
    references = [(0.2408, 'Me'), (0.6152, 'V'), (1.0, 'E'), (11.862, 'J'), (19.86, 'J–S'), (29.457, 'S'), (84.017, 'U'), (164.79, 'N')]
    ticks = [[0.2, 0.5, 1, 5, 10, 20, 50, 100], [3, 5, 10, 20, 50, 100, 200, 500, 1000], [30, 50, 100, 200, 500, 1000, 2000, 4000]]
    numerical_rows = []
    panel_records = []
    all_curve_handles = {}
    for row, (tag, cfg) in enumerate(source.INTERVALS.items()):
        frame = pd.read_csv(config_paths_aligned_path(tag))
        axes[row, 0].text(0, 1.115, f"{tag}  ({cfg['display']})", transform=axes[row, 0].transAxes, ha='left', va='bottom', fontsize=9, fontweight='bold', clip_on=False)
        for column, (group, variables) in enumerate((('assinadas', source.VARIABLES), ('modulos', source.MODULES))):
            ax = axes[row, column]
            low, high = cfg['range']
            ax.set_xscale('log')
            ax.set_xlim(low, high)
            ax.set_ylim(0, 1.2)
            ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x:.2f}'.rstrip('0').rstrip('.')))
            ax.xaxis.set_major_locator(FixedLocator(ticks[row]))
            ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x:g}'))
            ax.xaxis.set_minor_formatter(NullFormatter())
            ax.tick_params(axis='both', which='major', length=3, width=0.6, pad=3)
            ax.tick_params(axis='x', which='minor', length=0)
            ax.grid(True, which='major', color='#e0e5eb', linewidth=0.55)
            for period, label in references:
                if low <= period <= high:
                    ax.axvline(period, color='#8a919d', linestyle=':', lw=0.7, alpha=0.8, zorder=0)
                    ax.text(period, 1.017, label, transform=ax.get_xaxis_transform(), ha='center', va='bottom', color='#39434e', fontsize=7.6, clip_on=False)
            labels = {}
            handles = []
            for variable, (symbol, unit, color) in variables.items():
                period, power, amplitude = source.spectrum(frame[variable].to_numpy(), cfg['dt'])
                visible = (period >= low) & (period <= high)
                normalized = amplitude / np.sqrt(np.max(power[visible]))
                peaks = source.five_peaks(period, power, low, high)
                expected = peak_catalogue[(peak_catalogue.intervalo == tag) & (peak_catalogue.tipo == group) & (peak_catalogue.variavel == symbol)]
                if len(peaks) != len(expected) or not np.allclose(period[peaks], expected.periodo_anos, rtol=1e-09, atol=1e-09):
                    raise ArithmeticError(f'Peak catalogue changed: {tag}, {variable}')
                if not np.allclose(normalized[peaks], expected.amplitude_normalizada, rtol=1e-08, atol=1e-09):
                    raise ArithmeticError(f'Peak amplitudes changed: {tag}, {variable}')
                style = '-' if column == 0 else (0, (1.0, 1.65))
                line, = ax.plot(period[visible], normalized[visible], color=color, lw=1.05, ls=style, label=symbol, zorder=2)
                handles.append(line)
                ax.scatter(period[peaks], normalized[peaks], s=13.5, facecolor=color, edgecolor='white', linewidth=0.45, zorder=5)
                for index in peaks:
                    key = float(period[index])
                    value = float(normalized[index])
                    if key not in labels:
                        labels[key] = {'x': key, 'y': value, 'text': plot_axial_spectra_period_label(key), 'color': '#303943', 'variables': [variable]}
                    else:
                        labels[key]['variables'].append(variable)
                        labels[key]['color'] = '#303943'
                        labels[key]['y'] = max(labels[key]['y'], value)
                    numerical_rows.append({'interval': tag, 'group': group, 'variable': variable, 'period_yr': key, 'normalized_amplitude': value})
            peak_labels_register_peaks(ax, list(labels.values()))
            panel_records.append({'interval': tag, 'group': group, 'period_labels': list(labels.values())})
            if row == 0:
                all_curve_handles[column] = handles
    for column in (0, 1):
        axes[0, column].legend(handles=all_curve_handles[column], loc='lower center', bbox_to_anchor=(0.5, 1.235), ncol=4, frameon=False, columnspacing=0.9, handletextpad=0.35, handlelength=1.65, borderaxespad=0)
    fig.supxlabel('Period (yr)', x=0.538, y=0.013, fontsize=10)
    fig.supylabel('Normalized amplitude', x=0.014, y=0.48, fontsize=10)
    fig.canvas.draw()
    label_qa = peak_labels_place_peak_labels(fig)
    assert len(label_qa) == 6
    assert all((record['labels_on_curves'] == record['overlapping_labels'] == 0 for record in label_qa))
    assert all((not ax.get_title() for ax in axes.flat))
    fig.savefig(out / f'{plot_axial_spectra_STEM}.png', dpi=300, facecolor='white')
    fig.savefig(out / f'{plot_axial_spectra_STEM}.pdf', dpi=600, facecolor='white', metadata={'Title': '', 'Creator': 'Matplotlib; original article amplitude spectra'})
    if not args.preview_only:
        fig.savefig(out / f'{plot_axial_spectra_STEM}.tif', dpi=1000, facecolor='white', pil_kwargs={'compression': 'tiff_lzw'})
    pd.DataFrame(numerical_rows).to_csv(config_paths_RESULTS / 'axial_plotted_peaks.csv', index=False, float_format='%.14g')
    if any((plot_axial_spectra_sha256(Path(path)) != checksum for path, checksum in before.items())):
        raise ArithmeticError('An original input file changed')
    report = {'width_mm': 190, 'height_mm': 8.75 * 25.4, 'left_column': 'Signed axial quantities; solid lines', 'right_column': 'Absolute axial quantities; dotted lines', 'normalization': 'Each curve divided by its maximum amplitude within the displayed range', 'amplitude_definition': 'Square root of the existing Hann, linearly detrended, full-record spectral power; unchanged from the article code', 'input_sha256': before, 'peak_catalogue_reproduced': True, 'labelled_peak_count': len(numerical_rows), 'distinct_period_labels': sum((item['labels_drawn'] for item in label_qa)), 'labels_on_curves': 0, 'overlapping_labels': 0, 'layout': label_qa, 'panels': panel_records, 'planet_abbreviations': 'Me: Mercury; V: Venus; E: Earth; J: Jupiter; J–S: Jupiter–Saturn synodic; S: Saturn; U: Uranus; N: Neptune', 'exports': {'pdf': 'Vector curves and text with embedded TrueType fonts', 'tiff_dpi': 1000, 'png_dpi': 300}}
    (out / f'{plot_axial_spectra_STEM}.artwork.json').write_text(json.dumps(config_paths_portable_metadata(report), ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({key: report[key] for key in ('peak_catalogue_reproduced', 'labelled_peak_count', 'distinct_period_labels', 'labels_on_curves', 'overlapping_labels')}, indent=2))
    plt.close(fig)
