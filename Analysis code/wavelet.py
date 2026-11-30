"""wavelet.py

Author: Ronaldo Coelho Pereira
Role: Master's student and researcher
Field: Aerospace Engineering
Institution: Federal University of Rio Grande do Norte (UFRN)
Program: Graduate Program in Aerospace Engineering (PPGEA)
Research: Master's dissertation "Uma investigação sobre a influência planetária
na variabilidade dos ciclos solares".
Article: "Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion".
Purpose: Estimate solar-orbital wavelet coherence and export band statistics and maps.
Method: Prepared MOS/ARS/DRS series; complex Morlet wavelet (omega0=6), 1/12-octave scales,
Gaussian time smoothing and 0.6-octave scale smoothing. Significance uses 999
solar Fourier-phase surrogates with the orbital series fixed; COI-affected cells are excluded.
AI assistance (author-reported): OpenAI ChatGPT GPT6.1 Sol; code development.
"""
from __future__ import annotations
from settings import output_directory, save_analysis_figure, write_result_table
from pathlib import Path
import argparse
import hashlib
import json
import time
import numpy as np
import pandas as pd
from scipy import fft
from scipy.ndimage import uniform_filter1d
from scipy.signal import detrend
from settings import config_paths_aligned_path
from settings import config_paths_RESULTS
from settings import config_paths_CACHE
import sys
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter, FixedLocator, FuncFormatter
import matplotlib.patheffects as pe
from matplotlib.text import Text
from settings import config_paths_portable_metadata
from settings import config_paths_DATASET
from settings import config_paths_FIGURES

                                           
wavelet_core_ROOT = Path(__file__).parent
wavelet_core_VARS = ['z_Rsun', 'vz_m_s', 'az_m_s2', 'jz_m_s3']
wavelet_core_METHODS = ['medias', 'ideal', 'butterworth']
wavelet_core_CFG = {'MOS': dict(dt=1 / 12, pmin=0.5, pmax=100, margin=0, bands={'0.5-1.2': (0.5, 1.2), '9-13': (9, 13), '18-24': (18, 24)}), 'ARS': dict(dt=1.0, pmin=2.5, pmax=800, margin=10, bands={'9-13': (9, 13), '18-24': (18, 24), '80-120': (80, 120), '180-240': (180, 240)}), 'DRS': dict(dt=10.0, pmin=25, pmax=3000, margin=100, bands={'80-120': (80, 120), '180-240': (180, 240), '800-1200': (800, 1200), '2000-2600': (2000, 2600)})}

def wavelet_core_standardized(x, mode='center'):
    raw = np.asarray(x, dtype=np.float64)
    if mode == 'linear':
        z = detrend(raw, axis=-1, type='linear')
    elif mode == 'center':
        z = raw - raw.mean(axis=-1, keepdims=True)
    else:
        raise ValueError('Preparação desconhecida')
    sd = np.std(z, axis=-1, keepdims=True)
    if np.any(sd <= 0) or not np.isfinite(z).all():
        raise ValueError('Série inválida após preparação')
    return (z / sd).astype(np.float32)

class wavelet_core_Wavelet:

    def __init__(self, n, dt, pmin, pmax, margin=0, dj=1 / 12, workers=2):
        self.n = n
        self.nfft = fft.next_fast_len(2 * n)
        self.workers = workers
        self.ff = 4 * np.pi / (6 + np.sqrt(38))
        self.period = pmin * 2 ** (np.arange(int(np.floor(np.log2(pmax / pmin) / dj)) + 1) * dj)
        self.scale = (self.period / self.ff).astype(np.float32)
        omega = (2 * np.pi * fft.fftfreq(self.nfft, dt)).astype(np.float32)
        self.psi = (np.sqrt(2 * np.pi * self.scale[:, None] / dt) * np.pi ** (-0.25) * np.exp(-0.5 * (self.scale[:, None] * omega[None, :] - 6) ** 2) * (omega[None, :] > 0)).astype(np.float32)
        self.gauss = np.exp(-0.5 * (self.scale[:, None] * omega[None, :]) ** 2).astype(np.float32)
        self.width = max(1, int(round(0.6 / dj)))
        t = np.arange(n) * dt
        edge = np.minimum(t, t[-1] - t)
        self.coi_period = edge / np.sqrt(2) * self.ff
        self.valid = edge[None, :] >= np.maximum(np.sqrt(2) * self.scale[:, None], margin)
        self.valid &= np.arange(n)[None, :] >= 0

    def cwt(self, x):
        f = fft.fft(x, n=self.nfft, axis=-1, workers=self.workers)
        return fft.ifft(f[..., None, :] * self.psi, axis=-1, workers=self.workers)

    def smooth(self, x):
        transformed = fft.fft(x / self.scale[:, None], axis=-1, workers=self.workers)
        transformed *= self.gauss
        y = fft.ifft(transformed, axis=-1, workers=self.workers)
        return uniform_filter1d(y.real, self.width, axis=-2, mode='nearest') + 1j * uniform_filter1d(y.imag, self.width, axis=-2, mode='nearest')

    def power(self, w):
        return np.maximum(self.smooth(abs(w) ** 2).real, 1e-20)

    def coherence(self, wx, sx, wy, sy, phase=False):
        cross = self.smooth(wx * np.conj(wy))
        r = np.clip(abs(cross[..., :self.n]) ** 2 / (sx[..., :self.n] * sy[..., :self.n]), 0, 1)
        if not np.isfinite(r).all():
            raise ValueError('Coerência não finita')
        return (r, np.angle(cross[..., :self.n])) if phase else r

def wavelet_core_selftest():
    n = 512
    t = np.arange(n, dtype=float)
    x = wavelet_core_standardized(np.cos(2 * np.pi * t / 16))
    y = wavelet_core_standardized(np.cos(2 * np.pi * t / 16 - np.pi / 2))
    w = wavelet_core_Wavelet(n, 1, 4, 64)
    wx, wy = (w.cwt(x), w.cwt(y))
    r, phase = w.coherence(wx, w.power(wx), wy, w.power(wy), True)
    j = np.argmin(abs(w.period - 16))
    m = (t > 128) & (t < 384)
    assert np.median(r[j, m]) > 0.99
    ph = np.angle(np.mean(np.exp(1j * phase[j, m])))
    assert abs(ph - np.pi / 2) < 0.03, (ph, np.pi / 2)
    r2 = w.coherence(wx, w.power(wx), -wy, w.power(wy))
    assert np.max(abs(r - r2)) < 1e-05
    assert np.max(abs(wavelet_core_standardized(7 * np.cos(2 * np.pi * t / 16) + 20) - x)) < 1e-05
    print('Validação: coerência, fase +pi/2, inversão de sinal e unidades aprovadas', flush=True)

                                               
wavelet_analysis_ROOT = Path(__file__).resolve().parent
wavelet_analysis_SEED = 20261105
wavelet_analysis_SIGNED = ['z_Rsun', 'vz_m_s', 'az_m_s2', 'jz_m_s3']
wavelet_analysis_VARIABLES = wavelet_analysis_SIGNED + ['abs_' + v for v in wavelet_analysis_SIGNED]

def wavelet_analysis_surrogate(solar: np.ndarray, tag: str, index: int) -> np.ndarray:
    """Generate a solar surrogate by Fourier-phase randomization."""
    x = np.asarray(solar, dtype=np.float64)
    spectrum = np.fft.rfft(x)
    rng = np.random.default_rng(np.random.SeedSequence([wavelet_analysis_SEED, list(wavelet_core_CFG).index(tag), int(index)]))
    randomized = np.abs(spectrum) * np.exp(1j * rng.uniform(0, 2 * np.pi, len(spectrum)))
    randomized[0] = spectrum[0].real
    if len(x) % 2 == 0:
        randomized[-1] = abs(spectrum[-1]) * (1 if rng.integers(2) else -1)
    return np.fft.irfft(randomized, n=len(x))

def wavelet_analysis_calculate(tag: str, draws: int=999, workers: int=2) -> None:
    started = time.time()
    config_paths_RESULTS.mkdir(parents=True, exist_ok=True)
    config_paths_CACHE.mkdir(parents=True, exist_ok=True)
    config = wavelet_core_CFG[tag]
    frame = pd.read_csv(config_paths_aligned_path(tag))
    solar_raw = frame['solar'].to_numpy(dtype=np.float64)
    times = frame['decimal_year'].to_numpy(dtype=np.float64)
    solar = wavelet_core_standardized(solar_raw, 'linear')
    orbital = wavelet_core_standardized(np.array([frame[v].to_numpy() for v in wavelet_analysis_VARIABLES]), 'linear')
    n = len(solar)
    w = wavelet_core_Wavelet(n, config['dt'], config['pmin'], config['pmax'], config['margin'], workers=workers)
    wx = w.cwt(orbital)
    sx = w.power(wx)
    wy = w.cwt(solar)
    sy = w.power(wy)
    observed, phase = w.coherence(wx, sx, wy, sy, True)
    masks = {'total': w.valid}
    masks.update({name: ((w.period >= lo) & (w.period <= hi))[:, None] & w.valid for name, (lo, hi) in config['bands'].items()})
    band_names = list(masks)
    obs_mean = np.array([[r[m].mean() for m in masks.values()] for r in observed])
    counts = np.zeros_like(observed, dtype=np.uint16)
    null_mean = np.empty((draws, len(wavelet_analysis_VARIABLES), len(masks)), dtype=np.float32)
    spectrum_ref = np.abs(np.fft.rfft(solar.astype(np.float64)))
    max_spectrum_error = 0.0
    checkpoint = config_paths_CACHE / f'{tag}_checkpoint.npz'
    fingerprint = json.dumps({'tag': tag, 'input_sha256': hashlib.sha256(config_paths_aligned_path(tag).read_bytes()).hexdigest(), 'draws': draws, 'seed': wavelet_analysis_SEED, 'variables': wavelet_analysis_VARIABLES, 'config': config}, sort_keys=True)
    begin = 0
    if checkpoint.exists():
        with np.load(checkpoint, allow_pickle=False) as data:
            if data['fingerprint'].item() != fingerprint:
                raise ValueError(f'Checkpoint incompatível: {checkpoint}')
            begin = int(data['done'])
            counts = data['counts'].copy()
            null_mean[:begin] = data['null_mean']
            max_spectrum_error = float(data['max_spectrum_error'])
    print(f'{tag}: {len(wavelet_analysis_VARIABLES)} pares, {n} amostras, retomada {begin}/{draws}', flush=True)
    for i in range(begin, draws):
        solar_null = wavelet_analysis_surrogate(solar, tag, i)
        err = float(np.max(np.abs(np.abs(np.fft.rfft(solar_null)) - spectrum_ref)) / spectrum_ref.max())
        max_spectrum_error = max(max_spectrum_error, err)
        if err > 1e-12:
            raise ArithmeticError(f'O substituto {i} não preservou o espectro: {err}')
        wy_null = w.cwt(solar_null.astype(np.float32))
        sy_null = w.power(wy_null)
        coherence_null = w.coherence(wx, sx, wy_null, sy_null)
        counts += (coherence_null >= observed).astype(np.uint16)
        for b, mask in enumerate(masks.values()):
            null_mean[i, :, b] = coherence_null[:, mask].mean(axis=-1)
        if (i + 1) % 100 == 0 or i + 1 == draws:
            np.savez_compressed(checkpoint, fingerprint=fingerprint, done=i + 1, counts=counts, null_mean=null_mean[:i + 1], max_spectrum_error=max_spectrum_error)
        if (i + 1) % 100 == 0 or i + 1 == draws:
            print(f'{tag}: {i + 1}/{draws}; {time.time() - started:.1f} s', flush=True)
    local_p = (1 + counts.astype(np.float32)) / (draws + 1)
    records = []
    for j, variable in enumerate(wavelet_analysis_VARIABLES):
        for b, (band, mask) in enumerate(masks.items()):
            local_sig = (local_p[j] <= 0.05) & mask
            records.append({'serie': tag, 'variavel': variable, 'banda': band, 'coerencia_media': float(obs_mean[j, b]), 'p_media_banda': float((1 + np.count_nonzero(null_mean[:, j, b] >= obs_mean[j, b])) / (draws + 1)), 'area_sig_pct': float(100 * local_sig.sum() / mask.sum()), 'coeficientes_significativos': int(local_sig.sum()), 'coeficientes_validos': int(mask.sum()), 'n_substitutos': draws, 'resolucao_p': 1 / (draws + 1)})
        np.savez_compressed(config_paths_RESULTS / f'{tag}_{variable}.npz', t=times, period=w.period, coherence=observed[j], phase=phase[j], p_local=local_p[j], valid=w.valid, coi_period=w.coi_period, n_surrogates=draws, orbit_fixed=True)
    pd.DataFrame(records).to_csv(config_paths_RESULTS / f'resultados_{tag}.csv', index=False)
    metadata = {'serie': tag, 'draws': draws, 'seed': wavelet_analysis_SEED, 'variables': wavelet_analysis_VARIABLES, 'sample_count': n, 'interval': [float(times[0]), float(times[-1])], 'filter': 'Butterworth ordem 6 em SOS, aplicado para frente e para trás (fase zero); MOS mensal sem corte adicional', 'boundary': 'sem espelhamento; filtragem orbital com contexto real das efemérides antes/depois do intervalo solar', 'null': 'órbita fixa; 999 substitutos solares por randomização independente das fases Fourier', 'preprocess': 'remoção linear e padronização por desvio-padrão dos resíduos, nas duas séries observadas', 'phase_convention': 'W_orbital * conjugado(W_solar); fase positiva indica antecedência orbital', 'local_p': '(1 + número de coerências substitutas >= observada)/1000, calculado em cada célula', 'band_p': '(1 + número de médias substitutas da banda >= média observada)/1000', 'significance_area': 'percentual de células tempo-log2(período) válidas com p_local <= 0,05', 'multiple_comparison_correction': False, 'morlet_omega0': 6, 'dj': 1 / 12, 'coi': 'incluído; margens comuns adicionais definidas por conjunto', 'max_spectral_relative_error': max_spectrum_error, 'daily_module_before_averaging': True, 'elapsed_seconds': time.time() - started}
    (config_paths_RESULTS / f'metodologia_{tag}.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding='utf-8')
    print(f'{tag}: finalizado em {time.time() - started:.1f} s', flush=True)

                                           
matplotlib.use('Agg')
plot_wavelet_PAIRS = {'MOS': (5, [('abs_z_Rsun', '|z(t)|'), ('az_m_s2', 'a_z(t)')], 'SSN'), 'ARS': (6, [('abs_jz_m_s3', '|j_z(t)|'), ('abs_az_m_s2', '|a_z(t)|')], 'SSN'), 'DRS': (7, [('jz_m_s3', 'j_z(t)'), ('abs_vz_m_s', '|v_z(t)|')], 'GSN')}
plot_wavelet_MARGINS = {'MOS': 0, 'ARS': 10, 'DRS': 100}
plot_wavelet_CYCLES = [(11, 'Schwabe'), (22, 'Hale'), (88, 'Gleissberg'), (210, 'Suess–de Vries'), (1000, 'Eddy'), (2200, 'Hallstatt')]
plot_wavelet_WIDTH_MM, plot_wavelet_HEIGHT_MM = (190, 70)
plot_wavelet_FONT_PT = 6.5

def plot_wavelet_sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def plot_wavelet_load_map(base, tag, variable):
    path = config_paths_RESULTS / f'{tag}_{variable}.npz'
    with np.load(path, allow_pickle=False) as loaded:
        data = {key: loaded[key].copy() for key in loaded.files}
    assert bool(data['orbit_fixed']) and int(data['n_surrogates']) == 999
    assert data['coherence'].shape == data['phase'].shape == data['p_local'].shape == data['valid'].shape
    data['source'] = str(path)
    data['sha256'] = plot_wavelet_sha(path)
    return data

def plot_wavelet_plot_pair(base, output, tag, preview_only=False):
    number, variables, solar = plot_wavelet_PAIRS[tag]
    maps = [plot_wavelet_load_map(base, tag, variable) for variable, _ in variables]
    for key in ('t', 'period', 'valid', 'coi_period'):
        np.testing.assert_array_equal(maps[0][key], maps[1][key])
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'STIXGeneral', 'DejaVu Serif'], 'font.size': plot_wavelet_FONT_PT, 'axes.labelsize': plot_wavelet_FONT_PT, 'axes.titlesize': plot_wavelet_FONT_PT, 'xtick.labelsize': plot_wavelet_FONT_PT, 'ytick.labelsize': plot_wavelet_FONT_PT, 'legend.fontsize': plot_wavelet_FONT_PT, 'mathtext.fontset': 'stix', 'font.weight': 'normal', 'axes.labelweight': 'normal', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.unicode_minus': True, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.facecolor': 'white', 'figure.dpi': 150})
    fig = plt.figure(figsize=(plot_wavelet_WIDTH_MM / 25.4, plot_wavelet_HEIGHT_MM / 25.4))
    grid = fig.add_gridspec(1, 3, left=0.052, right=0.942, bottom=0.22, top=0.91, width_ratios=[1, 1, 0.03], wspace=0.035)
    left = fig.add_subplot(grid[0, 0])
    right = fig.add_subplot(grid[0, 1], sharex=left, sharey=left)
    axes = [left, right]
    cax = fig.add_subplot(grid[0, 2])
    field = None
    headers, cycle_labels = ([], [])
    panel_records = []
    for index, (ax, data, (variable, expression)) in enumerate(zip(axes, maps, variables)):
        t, period = (data['t'], data['period'])
        coherence, phase = (data['coherence'], data['phase'])
        valid, local = (data['valid'], data['p_local'])
        field = ax.contourf(t, period, coherence, levels=np.linspace(0, 1, 26), cmap='turbo', vmin=0, vmax=1, zorder=-10)
        ax.set_rasterization_zorder(-5)
        coi = np.clip(data['coi_period'], period[0], period[-1])
        ax.fill_between(t, coi, period[-1], color='white', alpha=0.32, lw=0, zorder=5)
        ax.plot(t, coi, color='white', ls=(0, (1.1, 2.1)), lw=0.8, path_effects=[pe.Stroke(linewidth=1.7, foreground='black'), pe.Normal()], zorder=7)
        if plot_wavelet_MARGINS[tag]:
            margin = plot_wavelet_MARGINS[tag]
            ax.axvspan(t[0], t[0] + margin, color='#bcbcbc', alpha=0.18, lw=0, zorder=4)
            ax.axvspan(t[-1] - margin, t[-1], color='#bcbcbc', alpha=0.18, lw=0, zorder=4)
        masked = np.ma.masked_where(~valid, local)
        ax.contour(t, period, masked, levels=[0.05], colors='black', linewidths=0.4, zorder=7)
        rows = np.unique(np.rint(np.linspace(0, len(period) - 1, 22)).astype(int))
        columns = np.unique(np.rint(np.linspace(0, len(t) - 1, 33)).astype(int))
        jj, ii = np.meshgrid(rows, columns, indexing='ij')
        keep = valid[jj, ii] & (coherence[jj, ii] >= 0.5)
        ax.quiver(t[ii[keep]], period[jj[keep]], np.cos(phase[jj[keep], ii[keep]]), np.sin(phase[jj[keep], ii[keep]]), angles='uv', scale=33, width=0.0028, headwidth=3.5, headlength=4.5, headaxislength=4.0, color='#111111', alpha=0.9, zorder=8)
        for reference, name in plot_wavelet_CYCLES:
            if period[0] <= reference <= period[-1]:
                ax.axhline(reference, color='#292929', ls=(0, (1, 2.2)), lw=0.7, alpha=0.65, zorder=3)
                label = ax.text(0.018, reference, name, transform=ax.get_yaxis_transform(), ha='left', va='bottom', color='black', fontsize=plot_wavelet_FONT_PT, bbox={'facecolor': 'white', 'edgecolor': 'none', 'alpha': 0.76, 'pad': 0.7}, zorder=9)
                cycle_labels.append(label)
        ax.set_yscale('log', base=2)
        ax.set_ylim(period[-1], period[0])
        ticks = [value for value in [0.5, 1, 2, 4, 8, 11, 16, 22, 32, 64, 88, 128, 208, 512, 1024, 2200] if period[0] <= value <= period[-1]]
        ax.set_yticks(ticks, labels=[str(int(value)) if float(value).is_integer() else str(value) for value in ticks])
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xlim(t[0], t[-1])
        xticks = {'MOS': [1750, 1800, 1850, 1900, 1950, 2000], 'ARS': [-500, 0, 500, 1000, 1500], 'DRS': [-6000, -4000, -2000, 0]}[tag]
        ax.xaxis.set_major_locator(FixedLocator(xticks))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: str(int(value)).replace('-', '−')))
        ax.tick_params(axis='both', which='major', length=2.5, pad=2)
        ax.grid(axis='y', which='major', alpha=0.1, lw=0.5)
        if index == 1:
            ax.tick_params(axis='y', which='both', left=False, labelleft=False)
        display_tag = {'MOS': 'MOS', 'ARS': 'ARS', 'DRS': 'DRS'}[tag]
        header = f'({chr(97 + index)}) $' + expression + '\\times\\mathrm{' + solar + '}(t)$ — ' + display_tag
        headers.append(ax.text(0, 1.025, header, transform=ax.transAxes, ha='left', va='bottom', fontsize=plot_wavelet_FONT_PT))
        panel_records.append({'panel': chr(97 + index), 'variable': variable, 'solar': solar, 'series': tag, 'source': data['source'], 'sha256': data['sha256'], 'coherence_shape': list(coherence.shape), 'arrow_count': int(keep.sum())})
    left.set_ylabel('Period (yr)', labelpad=4)
    fig.supxlabel('Year' if tag == 'MOS' else 'Astronomical year', x=0.49, y=0.1, fontsize=plot_wavelet_FONT_PT)
    cb = fig.colorbar(field, cax=cax, ticks=[0, 0.25, 0.5, 0.75, 1])
    cb.ax.tick_params(labelsize=plot_wavelet_FONT_PT, length=2.5, pad=2)
    cb.set_label('Wavelet coherence $R^2$', fontsize=plot_wavelet_FONT_PT, labelpad=4)
    white = Line2D([], [], color='white', ls=(0, (1.1, 2.1)), lw=0.8, path_effects=[pe.Stroke(linewidth=1.7, foreground='black'), pe.Normal()])
    legend = fig.legend([Line2D([], [], color='black', lw=0.4), white], ['Local significance: $p\\leq0.05$', 'COI boundary'], ncol=2, loc='lower center', bbox_to_anchor=(0.49, 0.001), frameon=False, handlelength=2.2, columnspacing=2.0, fontsize=plot_wavelet_FONT_PT)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    header_boxes = []
    for text, ax in zip(headers, axes):
        box, area = (text.get_window_extent(renderer), ax.get_window_extent(renderer))
        assert box.x1 <= area.x1 + 3, (tag, text.get_text(), box.width, area.width)
        header_boxes.append([box.x0, box.y0, box.x1, box.y1])
    for label in cycle_labels:
        box = label.get_window_extent(renderer)
        area = label.axes.get_window_extent(renderer)
        assert box.x0 >= area.x0 and box.x1 <= area.x1, (tag, label.get_text())
    for ax in (left, cax):
        labels = [label for label in ax.get_yticklabels() if label.get_visible() and label.get_text()]
        boxes = [label.get_window_extent(renderer) for label in labels]
        for i in range(len(boxes)):
            for j in range(i + 1, len(boxes)):
                assert not boxes[i].overlaps(boxes[j]), (tag, labels[i].get_text(), labels[j].get_text())
    outside = []
    extent = fig.bbox
    for text in fig.findobj(match=Text):
        if text.get_visible() and text.get_text():
            box = text.get_window_extent(renderer)
            if box.x0 < -1 or box.y0 < -1 or box.x1 > extent.x1 + 1 or (box.y1 > extent.y1 + 1):
                outside.append(text.get_text())
    assert not outside, (tag, outside)
    output.mkdir(parents=True, exist_ok=True)
    stem = output / f'Figure_{number:02d}'
    fig.savefig(stem.with_suffix('.png'), dpi=300, facecolor='white')
    if not preview_only:
        fig.savefig(stem.with_suffix('.pdf'), dpi=600, facecolor='white', metadata={'Title': stem.name, 'Creator': 'Matplotlib; stored numerical WTC results'})
        fig.savefig(stem.with_suffix('.tif'), dpi=600, facecolor='white', pil_kwargs={'compression': 'tiff_lzw'})
    for data in maps:
        assert plot_wavelet_sha(Path(data['source'])) == data['sha256']
    record = {'figure': stem.name, 'width_mm': plot_wavelet_WIDTH_MM, 'height_mm': plot_wavelet_HEIGHT_MM, 'panels': panel_records, 'shared_period_axis': True, 'shared_colorbar': True, 'color_limits': [0, 1], 'contour_levels': 26, 'local_significance_threshold': 0.05, 'phase_convention': 'orbital times conjugate(solar); upward = orbital lead', 'arrow_display': 'valid cells with R2 >= 0.5; 22 period rows and 33 time columns', 'font_points': {'panel_label': plot_wavelet_FONT_PT, 'axis_title': plot_wavelet_FONT_PT, 'tick': plot_wavelet_FONT_PT, 'cycle': plot_wavelet_FONT_PT}, 'cycle_label_style': {'text': 'black', 'background': 'white', 'alpha': 0.76, 'outline': False}, 'significance_contour_width_pt': 0.4, 'coi_style': {'pattern': 'dotted', 'outer_color': 'black', 'outer_width_pt': 1.7, 'inner_color': 'white', 'inner_width_pt': 0.8}, 'axes_width_mm': [float(ax.get_position().width * plot_wavelet_WIDTH_MM) for ax in axes], 'axes_height_mm': float(left.get_position().height * plot_wavelet_HEIGHT_MM), 'external_legend': True, 'calculations_changed': False, 'sources_unchanged': True, 'outside_text': outside, 'tiff_dpi': 600, 'png_dpi': 300, 'date': '2026-11-27'}
    stem.with_suffix('.artwork.json').write_text(json.dumps(config_paths_portable_metadata(record), ensure_ascii=False, indent=2), encoding='utf-8')
    plt.close(fig)
    return record

                                                               
WAVELET_NOTE = '''The 24 maps and 88 band summaries use the article's unchanged Morlet coherence and 999 solar Fourier-phase surrogates.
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
Maps are exported as mixed vector/raster PDF and lossless 600-dpi TIFF by default. PDF labels, arrows and contours are vector, with coherence rasterized at 600 dpi.'''

def summarize_phase(phase,period,mask,center):
    if not mask.any():return dict(phase_mean_deg=np.nan,phase_resultant=np.nan,lag_mean_yr=np.nan,lag_equivalent_yr=np.nan)
    angles=np.asarray(phase[mask],dtype=np.float64)
    vector=np.mean(np.exp(1j*angles));theta=float(np.angle(vector))
    periods=np.broadcast_to(period[:,None],phase.shape)[mask]
    return dict(phase_mean_deg=float(np.rad2deg(theta)),phase_resultant=float(abs(vector)),
        lag_mean_yr=float(np.mean(angles*periods/(2*np.pi))),
        lag_equivalent_yr=float(theta*center/(2*np.pi)))

def wavelet_band_summary():
    rows=[]
    band_names={'0.5-1.2':'Annual/subannual','9-13':'Schwabe','18-24':'Hale',
        '80-120':'Gleissberg','180-240':'Suess-de Vries','800-1200':'Eddy','2000-2600':'Hallstatt'}
    for tag,cfg in wavelet_core_CFG.items():
        published=pd.read_csv(config_paths_RESULTS/f'resultados_{tag}.csv')
        for variable in wavelet_analysis_VARIABLES:
            with np.load(config_paths_RESULTS/f'{tag}_{variable}.npz') as data:
                period=data['period'];r=data['coherence'];phase=data['phase'];valid=data['valid'];p=data['p_local']
                for band,(lo,hi) in cfg['bands'].items():
                    mask=valid&((period>=lo)&(period<=hi))[:,None]
                    significant=mask&(p<=.05)
                    source=published[(published.variavel==variable)&(published.banda==band)].iloc[0]
                    np.testing.assert_allclose(r[mask].mean(),source.coerencia_media,atol=2e-7)
                    area=100*significant.sum()/mask.sum()
                    np.testing.assert_allclose(area,source.area_sig_pct,atol=1e-10)
                    row=dict(series=tag,variable=variable,band=band_names[band],period_min_yr=lo,period_max_yr=hi,
                        coherence_mean_band=float(source.coerencia_media),p_mean_band=float(source.p_media_banda),
                        significant_area_percent=float(area),valid_cells=int(mask.sum()),significant_cells=int(significant.sum()),
                        coherence_mean_significant=float(r[significant].mean()) if significant.any() else np.nan)
                    for suffix,selection in [('band',mask),('significant',significant)]:
                        row.update({f'{key}_{suffix}':value for key,value in summarize_phase(phase,period,selection,np.sqrt(lo*hi)).items()})
                    row['surrogates']=int(data['n_surrogates']);rows.append(row)
    return pd.DataFrame(rows)

def draw_individual_wavelet(tag,variable,path,tiff=True):
    from settings import publication_style_configure
    publication_style_configure()
    plt.rcParams.update({'font.size':8,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8})
    data=plot_wavelet_load_map(None,tag,variable)
    t,period,r,phase,valid,p=(data[k] for k in ['t','period','coherence','phase','valid','p_local'])
    fig=plt.figure(figsize=(190/25.4,100/25.4))
    grid=fig.add_gridspec(1,2,left=.075,right=.93,bottom=.19,top=.91,width_ratios=[1,.025],wspace=.055)
    ax=fig.add_subplot(grid[0,0]);cax=fig.add_subplot(grid[0,1])
    field=ax.contourf(t,period,r,levels=np.linspace(0,1,31),cmap='turbo',vmin=0,vmax=1,zorder=-10)
    ax.set_rasterization_zorder(-5)
    coi=np.clip(data['coi_period'],period[0],period[-1])
    ax.fill_between(t,coi,period[-1],color='white',alpha=.32,lw=0,zorder=5)
    ax.plot(t,coi,color='white',ls=(0,(1.1,2.1)),lw=.8,
        path_effects=[pe.Stroke(linewidth=1.7,foreground='black'),pe.Normal()],zorder=7)
    margin=wavelet_core_CFG[tag]['margin']
    if margin:
        for left,right in [(t[0],t[0]+margin),(t[-1]-margin,t[-1])]:ax.axvspan(left,right,color='#bcbcbc',alpha=.18,lw=0,zorder=4)
    if ((p<=.05)&valid).any():
        ax.contour(t,period,np.ma.masked_where(~valid,p),levels=[.05],colors='black',linewidths=.4,zorder=7)
    jj,ii=np.meshgrid(np.unique(np.rint(np.linspace(0,len(period)-1,22)).astype(int)),
        np.unique(np.rint(np.linspace(0,len(t)-1,52)).astype(int)),indexing='ij')
    keep=valid[jj,ii]&(r[jj,ii]>=.5)
    ax.quiver(t[ii[keep]],period[jj[keep]],np.cos(phase[jj[keep],ii[keep]]),np.sin(phase[jj[keep],ii[keep]]),
        angles='uv',scale=52,width=.0019,headwidth=3.5,headlength=4.5,headaxislength=4,color='#111111',zorder=8)
    for reference,name in plot_wavelet_CYCLES:
        if period[0]<=reference<=period[-1]:
            ax.axhline(reference,color='#292929',ls=(0,(1,2.2)),lw=.6,alpha=.6,zorder=3)
            ax.text(.012,reference,name,transform=ax.get_yaxis_transform(),ha='left',va='bottom',fontsize=8,
                bbox=dict(facecolor='white',edgecolor='none',alpha=.76,pad=.6),zorder=9)
    ax.set_yscale('log',base=2);ax.set_ylim(period[-1],period[0]);ax.set_xlim(t[0],t[-1])
    ticks=[v for v in [.5,1,2,4,8,16,32,64,128,256,512,1024,2048] if period[0]<=v<=period[-1]]
    ax.set_yticks(ticks,labels=[f'{v:g}' for v in ticks]);ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel('Period (yr)');ax.set_xlabel('Year' if tag=='MOS' else 'Astronomical year')
    ax.tick_params(length=3,pad=2)
    expr={'z_Rsun':'z(t)','vz_m_s':'v_z(t)','az_m_s2':'a_z(t)','jz_m_s3':'j_z(t)'}
    symbol=expr[variable.removeprefix('abs_')]
    if variable.startswith('abs_'):symbol='|'+symbol+'|'
    solar='GSN' if tag=='DRS' else 'SSN'
    ax.text(0,1.025,f'${symbol}\\times\\mathrm{{{solar}}}(t)$ — {tag}',transform=ax.transAxes,ha='left',va='bottom',fontsize=9)
    cb=fig.colorbar(field,cax=cax,ticks=[0,.25,.5,.75,1]);cb.set_label(r'Wavelet coherence $R^2$',fontsize=8.5)
    cb.ax.tick_params(labelsize=8,length=3,pad=2)
    coi_line=Line2D([],[],color='white',ls=(0,(1.1,2.1)),lw=.8,path_effects=[pe.Stroke(linewidth=1.7,foreground='black'),pe.Normal()])
    fig.legend([Line2D([],[],color='black',lw=.4),coi_line],['Local significance: $p\\leq0.05$','COI boundary'],
        loc='lower center',bbox_to_anchor=(.49,.015),ncol=2,frameon=False,fontsize=8)
    save_analysis_figure(fig,path,mixed=True,tiff=tiff);plt.close(fig)

def export_wavelet_outputs(tiff=True):
    output=output_directory('wavelet coherence analysis')
    summary=wavelet_band_summary()
    write_result_table(summary,output,'Wavelet band summary',WAVELET_NOTE,split_column='series')
    (output/'README.txt').write_text(WAVELET_NOTE,encoding='utf-8')
    for tag in wavelet_core_CFG:
        for variable in wavelet_analysis_VARIABLES:
            draw_individual_wavelet(tag,variable,output/f'{tag} {variable}',tiff=tiff)
    print('Wavelet outputs: 24 individual maps and 88 band summaries, including circular phase and lag.',flush=True)

def plot_wavelet_main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--base', type=Path, default=config_paths_FIGURES)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--series', nargs='+', choices=list(plot_wavelet_PAIRS), default=list(plot_wavelet_PAIRS))
    parser.add_argument('--preview-only', action='store_true')
    args = parser.parse_args()
    output = args.output or config_paths_FIGURES
    records = [plot_wavelet_plot_pair(args.base, output, tag, args.preview_only) for tag in args.series]
    print(json.dumps([{k: r[k] for k in ['figure', 'axes_width_mm', 'axes_height_mm', 'outside_text']} for r in records]))
