"""hemispheres.py

Author: Ronaldo Coelho Pereira
Role: Master's student and researcher
Field: Aerospace Engineering
Institution: Federal University of Rio Grande do Norte (UFRN)
Program: Graduate Program in Aerospace Engineering (PPGEA)
Research: Master's dissertation "Uma investigação sobre a influência planetária
na variabilidade dos ciclos solares".
Article: "Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion".
Purpose: Compare hemispheric sunspot dominance with the axial geometric indicator.
Method: DHS/EHS monthly and source-smoothed sunspot data; F(t)=-z(t) from DE440.
Synchronous sign agreement between N-S and F; 999 Fourier-phase surrogates of N-S.
Activity masks and the source weighted 13-month smoothing follow the article.
AI assistance (author-reported): OpenAI ChatGPT GPT6.1 Sol; code development.
"""
from __future__ import annotations
import overlays
from types import SimpleNamespace
import argparse
from pathlib import Path
import sys
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
from settings import publication_style_configure
from settings import publication_style_save_publication
import json
from settings import config_paths_CACHE
from settings import config_paths_RESULTS
import hashlib
import importlib.util
import os
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator, FuncFormatter
from matplotlib.text import Text
from matplotlib.transforms import Bbox
from settings import config_paths_portable_metadata
from settings import config_paths_DATASET
from settings import config_paths_FIGURES
from settings import config_paths_aligned_path

                                              
hemisphere_core__project = Path(__file__).resolve().parent
sys.path.insert(0, str(hemisphere_core__project))
matplotlib.use('Agg')
hemisphere_core_PASTA = Path(__file__).resolve().parent
hemisphere_core_SEMENTE = 20261112
hemisphere_core_N_SUBSTITUTAS = 999
hemisphere_core_ALFA = 0.05
hemisphere_core_CORTES = (0, 10)
hemisphere_core_CORES = ('#245579', '#a25715')

def hemisphere_core_ler_series(path):
    tabela = pd.read_csv(path, float_precision='round_trip')
    series = {}
    for nome in ('DHS', 'EHS'):
        base = tabela.loc[tabela.serie.eq(nome)].sort_values('mes').reset_index(drop=True)
        if base.empty or not np.all(np.diff(base.mes) == 1):
            raise ValueError(f'Grade mensal inválida em {path.name}, {nome}')
        if not np.isfinite(base[['N', 'S', 'z_Rsol']].to_numpy()).all():
            raise ValueError(f'Valores mensais ausentes em {path.name}, {nome}')
        series[nome] = base
    return series

def hemisphere_core_sorteio_fases(diferenca, rng):
    espectro = np.fft.rfft(diferenca)
    amplitudes = abs(espectro)
    par = len(diferenca) % 2 == 0
    limite = len(espectro) - int(par)
    fases = rng.uniform(0, 2 * np.pi, (hemisphere_core_N_SUBSTITUTAS, limite - 1))
    coeficientes = np.empty((hemisphere_core_N_SUBSTITUTAS, len(espectro)), dtype=complex)
    coeficientes[:, 0] = espectro[0].real
    coeficientes[:, 1:limite] = amplitudes[1:limite] * np.exp(1j * fases)
    if par:
        coeficientes[:, -1] = amplitudes[-1] * rng.choice([-1, 1], hemisphere_core_N_SUBSTITUTAS)
    substitutas = np.fft.irfft(coeficientes, n=len(diferenca), axis=1)
    erro = float(np.max(abs(abs(np.fft.rfft(substitutas, axis=1)) - amplitudes)) / amplitudes.max())
    if erro > 1e-12:
        raise ArithmeticError('As amplitudes de Fourier não foram preservadas')
    return (np.sign(substitutas), erro)

def hemisphere_core_elegiveis(base, corte):
    total = (base.N + base.S).to_numpy()
    return (total > 0) & (total >= corte) & base.N.ne(base.S).to_numpy() & base.z_Rsol.ne(0).to_numpy()

def hemisphere_core_comparar(serie, versao, janela, base, rng, mascara_comum=None):
    difference = (base.N - base.S).to_numpy()
    solar = np.sign(difference)
    orbital = -np.sign(base.z_Rsol.to_numpy())
    surrogates, error = hemisphere_core_sorteio_fases(difference, rng)
    rows = []
    for minimum in hemisphere_core_CORTES:
        mask = hemisphere_core_elegiveis(base, minimum)
        if mascara_comum is not None:
            mask &= mascara_comum[minimum]
        n = int(mask.sum())
        if not n or np.any(surrogates[:, mask] == 0):
            raise ValueError('Invalid sign-agreement denominator')
        observed = float(np.mean(solar[mask] == orbital[mask]))
        null = np.mean(surrogates[:, mask] == orbital[mask], axis=1)
        k = int(np.count_nonzero(null >= observed - 1e-12))
        rows.append({'serie': serie, 'versao': versao, 'janela': janela, 'inicio': base.data.iloc[0], 'fim': base.data.iloc[-1], 'minimo_N_mais_S': minimum, 'n': n, 'n_concordantes': round(observed * n), 'concordancia': observed, 'n_solar_substitutas': hemisphere_core_N_SUBSTITUTAS, 'k_fases': k, 'p_fases_999': (1 + k) / (1 + hemisphere_core_N_SUBSTITUTAS), 'erro_relativo_fft': error})
    return (rows, {})

                                                
def compute_agreement_run():
    sources = {'média': hemisphere_core_ler_series(config_paths_RESULTS / 'hemispheres_monthly.csv'), 'alisada': hemisphere_core_ler_series(config_paths_RESULTS / 'hemispheres_smoothed.csv')}
    seeds = iter(np.random.SeedSequence(hemisphere_core_SEMENTE).spawn(6))
    records = []
    for tag in ('DHS', 'EHS'):
        pd.testing.assert_frame_equal(sources['média'][tag][['mes', 'z_Rsol']], sources['alisada'][tag][['mes', 'z_Rsol']])
        for version, series in sources.items():
            rows, _ = hemisphere_core_comparar(tag, version, 'completa', series[tag], np.random.default_rng(next(seeds)))
            records.extend(rows)
    data = pd.DataFrame(records)
    data.to_csv(config_paths_RESULTS / 'hemispheric_agreement_detailed.csv', index=False, float_format='%.12g')
    table = data[['serie', 'versao', 'minimo_N_mais_S', 'n', 'concordancia', 'p_fases_999']].copy()
    table.columns = ['series', 'treatment', 'minimum_total_SSN', 'valid_months', 'agreement_percent', 'p_phase_999']
    table.treatment = table.treatment.map({'média': 'monthly', 'alisada': '13-month smoothed'})
    table.agreement_percent *= 100
    table.to_csv(config_paths_RESULTS / 'Table_03_hemispheric_agreement.csv', index=False)
    (config_paths_RESULTS / 'agreement_method.json').write_text(json.dumps({'surrogates': 999, 'random_seed': hemisphere_core_SEMENTE, 'solar_surrogate': 'Fourier phase randomization of N-S', 'orbital_series': 'fixed; F=-z', 'mask': 'N+S>0, N!=S, z!=0; additional sensitivity N+S>=10', 'p_value': 'one-sided (1 + count(null agreement >= observed agreement - 1e-12))/1000', 'multiple_comparison_correction': False, 'published_test_column': 'p_fases_999', 'scope': 'Only the phase-surrogate test used by the manuscript is calculated.'}, indent=2), encoding='utf-8')
    print(table.to_string(index=False), flush=True)

                                               
matplotlib.use('Agg')
plot_hemispheres_DEFAULT_PROJECT = Path(__file__).resolve().parent
plot_hemispheres_STEM = 'Figure_08'
plot_hemispheres_BLUE, plot_hemispheres_RED, plot_hemispheres_BLACK = ('#176c9f', '#aa3c53', '#252930')

def plot_hemispheres_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def plot_hemispheres_panel_background(ax, x, z):
    """Continuous spans, split at linearly interpolated zero crossings."""
    crossings = []
    for i in np.flatnonzero(z[:-1] * z[1:] < 0):
        crossings.append(float(x[i] - z[i] * (x[i + 1] - x[i]) / (z[i + 1] - z[i])))
    edges = [float(x[0]), *crossings, float(x[-1])]
    for start, stop in zip(edges[:-1], edges[1:]):
        negative = np.interp((start + stop) / 2, x, z) < 0
        ax.axvspan(start, stop, facecolor=plot_hemispheres_BLUE if negative else plot_hemispheres_RED, alpha=0.1, edgecolor='none', zorder=0)
    return crossings

def plot_hemispheres_gradient_total(ax, x, total, north, south):
    ia = np.divide(north - south, np.sqrt(total), out=np.zeros_like(total), where=total > 0)
    segments, colors = ([], [])
    for i in range(len(x) - 1):
        knots = [0.0, 1.0]
        if ia[i] * ia[i + 1] < 0:
            knots.insert(1, float(-ia[i] / (ia[i + 1] - ia[i])))
        for first, last in zip(knots[:-1], knots[1:]):
            midpoint = (first + last) / 2
            asymmetry = ia[i] + midpoint * (ia[i + 1] - ia[i])
            alpha = 0.2 + 0.6 * min(abs(asymmetry) / 3.0, 1.0)
            color = to_rgba(plot_hemispheres_BLUE if asymmetry > 0 else plot_hemispheres_RED if asymmetry < 0 else '#888888', alpha)
            segments.append([[x[i] + first * (x[i + 1] - x[i]), total[i] + first * (total[i + 1] - total[i])], [x[i] + last * (x[i + 1] - x[i]), total[i] + last * (total[i + 1] - total[i])]])
            colors.append(color)
    collection = LineCollection(segments, colors=colors, linewidths=1.15, zorder=4)
    collection.set_capstyle('round')
    ax.add_collection(collection)
    return (ia, collection)

def plot_hemispheres_export_separate_panels(fig, axes, twin, output, preview_only=False):
    """Export original vector artists separately, with complete axis labels."""
    output.mkdir(parents=True, exist_ok=True)
    original_visibility = [ax.get_visible() for ax in fig.axes]
    exported = []
    for index, selected in enumerate(axes):
        for ax in fig.axes:
            ax.set_visible(ax is selected or (index == 2 and ax is twin))
        selected.tick_params(axis='x', which='both', labelbottom=True)
        selected.set_xlabel('Year')
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        boxes = [selected.get_tightbbox(renderer)]
        if index == 2:
            boxes.append(twin.get_tightbbox(renderer))
        bounds = Bbox.union(boxes).transformed(fig.dpi_scale_trans.inverted())
        crop = Bbox.from_extents(0, bounds.y0 - 0.045, fig.get_figwidth(), bounds.y1 + 0.045)
        suffix = chr(97 + index)
        name = f'{plot_hemispheres_STEM}_{suffix}'
        fig.savefig(output / f'{name}.pdf', dpi=600, facecolor='white', bbox_inches=crop, metadata={'Title': '', 'Creator': 'Matplotlib; standalone panel from original data'})
        fig.savefig(output / f'{name}.png', dpi=300, facecolor='white', bbox_inches=crop)
        if not preview_only:
            fig.savefig(output / f'{name}.tif', dpi=1000, facecolor='white', bbox_inches=crop, pil_kwargs={'compression': 'tiff_lzw'})
        exported.append({'panel': suffix, 'file_stem': name, 'width_mm': crop.width * 25.4, 'height_mm': crop.height * 25.4, 'pdf_vector': True, 'png_dpi': 300, 'tiff_dpi': 1000, 'axis_year_label': True, 'source': 'native Matplotlib artists, not a raster crop'})
    for ax, visible in zip(fig.axes, original_visibility):
        ax.set_visible(visible)
    (output / 'separate_panels.json').write_text(json.dumps(config_paths_portable_metadata(exported), ensure_ascii=False, indent=2), encoding='utf-8')
    return exported

def plot_hemispheres_main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, default=None)
    parser.add_argument('--output', type=Path, default=config_paths_FIGURES)
    parser.add_argument('--preview-only', action='store_true')
    parser.add_argument('--separate', action='store_true', help='Also export standalone panels a, b and c')
    args = parser.parse_args()
    local = next((p for p in Path(__file__).resolve().parents if (p / 'publication_style.py').exists()), None)
    project = (args.project or local or plot_hemispheres_DEFAULT_PROJECT).resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(project))
    source = Path(overlays.__file__)
    overlay = SimpleNamespace(**{k.removeprefix('overlay_core_'):v for k,v in vars(overlays).items() if k.startswith('overlay_core_')})
    publication_style_configure()
    plt.rcParams.update({'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 7.5, 'lines.dash_capstyle': 'round'})
    entries = config_paths_RESULTS
    source_files = [entries / name for name in ('hemispheres_monthly.csv', 'hemispheres_smoothed.csv')]
    protected = {str(path): plot_hemispheres_digest(path) for path in [source, *source_files]}
    frames = [pd.read_csv(path, float_precision='round_trip').query("serie == 'DHS'").sort_values('mes').reset_index(drop=True) for path in source_files]
    raw, smooth = frames
    columns = ['mes', 'ano', 'N', 'S', 'T', 'z_Rsol']
    assert np.array_equal(raw.mes.to_numpy(), smooth.mes.to_numpy())
    assert np.all(np.diff(raw.mes.to_numpy()) == 1)
    assert np.isfinite(raw[columns].to_numpy()).all()
    assert np.allclose(raw['N'] + raw['S'], raw['T'], rtol=0, atol=1e-12)
    x, z = (raw.ano.to_numpy(), raw.z_Rsol.to_numpy())
    north, south, total = (raw.N.to_numpy(), raw.S.to_numpy(), raw['T'].to_numpy())
    fig, axes = plt.subplots(3, 1, figsize=(7.48, 5.5), sharex=True, gridspec_kw={'height_ratios': [1, 1, 1]})
    fig.subplots_adjust(left=0.093, right=0.909, bottom=0.085, top=0.94, hspace=0.22)
    for index, ax in enumerate(axes):
        ax.set_facecolor('white')
        ax.set_xlim(x[0], x[-1])
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dfe3e8', lw=0.55, alpha=0.85)
        ax.tick_params(which='major', length=3, width=0.65, pad=3)
        ax.xaxis.set_major_locator(MultipleLocator(10))
        ax.xaxis.set_minor_locator(MultipleLocator(5))
        ax.spines[['right', 'top']].set_visible(False)
        ax.text(-0.065, 1.025, f'({chr(97 + index)})', transform=ax.transAxes, ha='left', va='bottom', fontsize=9, clip_on=False)
    ia, colored = plot_hemispheres_gradient_total(axes[0], x, total, north, south)
    axes[0].set_ylim(0, 1.09 * total.max())
    axes[0].set_ylabel('Total SSN')
    axes[0].yaxis.set_major_locator(MultipleLocator(50))
    axes[0].legend(handles=[Line2D([], [], color=to_rgba(plot_hemispheres_BLUE, 0.2), lw=2.2, label='North: weak'), Line2D([], [], color=to_rgba(plot_hemispheres_BLUE, 0.8), lw=2.2, label='North: strong'), Line2D([], [], color=to_rgba(plot_hemispheres_RED, 0.2), lw=2.2, label='South: weak'), Line2D([], [], color=to_rgba(plot_hemispheres_RED, 0.8), lw=2.2, label='South: strong')], loc='upper right', ncol=4, frameon=False, fontsize=7.5, columnspacing=0.9, handletextpad=0.45, handlelength=1.6)
    crossings = plot_hemispheres_panel_background(axes[1], x, z)
    plot_hemispheres_panel_background(axes[2], x, z)
    z_limits = (-0.235, 0.205)
    axial_line, = axes[1].plot(x, z, color=plot_hemispheres_BLACK, lw=1.12, zorder=4)
    axes[1].axhline(0, color='#656b73', lw=0.8, zorder=2)
    axes[1].set_ylim(*z_limits)
    axes[1].set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
    axes[1].yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:.2f}'))
    axes[1].set_ylabel('$z(t)$ ($R_\\odot$)')
    axes[1].legend(handles=[Patch(facecolor=plot_hemispheres_BLUE, alpha=0.2, label='$F(t)$ favors the North'), Patch(facecolor=plot_hemispheres_RED, alpha=0.2, label='$F(t)$ favors the South')], ncol=2, frameon=False, loc='upper right', fontsize=7.5, columnspacing=1.2, handletextpad=0.45, handlelength=1.6)
    for column, color in [('N', plot_hemispheres_BLUE), ('S', plot_hemispheres_RED)]:
        axes[2].plot(x, raw[column], lw=0.5, alpha=0.32, color=color, zorder=3)
        axes[2].plot(smooth.ano, smooth[column], lw=1.05, color=color, zorder=4)
    axes[2].set_ylim(0, 1.08 * max(north.max(), south.max()))
    axes[2].set_ylabel('Sunspot Number (SSN)')
    axes[2].yaxis.set_major_locator(MultipleLocator(50))
    axes[2].set_xlabel('Year')
    twin = axes[2].twinx()
    twin.set_ylim(*z_limits)
    twin.set_yticks([-0.2, -0.1, 0, 0.1, 0.2])
    twin.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value:.2f}'))
    twin.set_ylabel('$z(t)$ ($R_\\odot$)', labelpad=5)
    twin.spines['top'].set_visible(False)
    twin.tick_params(which='major', length=3, width=0.65, pad=3)
    z_overlay, = twin.plot(x, z, color=plot_hemispheres_BLACK, lw=1.25, ls=(0, (1, 2.2)), zorder=5)
    zero_line = twin.axhline(0, color='#656b73', lw=0.85, alpha=0.9, zorder=2)
    axes[2].legend(handles=[Line2D([], [], color=plot_hemispheres_BLUE, lw=1.1, label='North'), Line2D([], [], color=plot_hemispheres_RED, lw=1.1, label='South'), Line2D([], [], color='#555555', lw=0.55, alpha=0.35, label='Monthly mean'), Line2D([], [], color='#555555', lw=1.1, label='13-month smoothed'), Line2D([], [], color=plot_hemispheres_BLACK, lw=1.25, ls=(0, (1, 2.2)), label='$z(t)$')], ncol=5, frameon=False, loc='upper right', fontsize=7.5, columnspacing=0.9, handletextpad=0.45, handlelength=1.6)
    starts = [year + (month - 1) / 12 for year, month in overlay.MINIMOS]
    cycle_labels, boundaries = ([], [])
    for index, start in enumerate(starts):
        end = starts[index + 1] if index + 1 < len(starts) else x[-1] + 1 / 24
        if end < x[0] or start > x[-1]:
            continue
        if x[0] < start < x[-1]:
            boundaries.append(start)
            for ax in axes:
                ax.axvline(start, color='#515861', ls=':', lw=1.05, alpha=0.9, zorder=2)
        label = axes[0].text((max(start, x[0]) + min(end, x[-1])) / 2, 1.025, f'SC {index + 1}', transform=axes[0].get_xaxis_transform(), ha='center', va='bottom', fontsize=8.5, clip_on=False)
        cycle_labels.append(label)
    assert len(cycle_labels) == 8 and len(boundaries) == 7
    assert not any((ax.get_title() for ax in fig.axes))
    assert len(axes[0].patches) == 0
    assert all((not any((text.get_text().startswith('SC ') for text in ax.texts)) for ax in axes[1:]))
    assert np.array_equal(axial_line.get_ydata(), z)
    assert np.array_equal(z_overlay.get_ydata(), z)
    assert np.allclose(zero_line.get_ydata(), [0, 0])
    if args.preview_only:
        os.environ['ARTICLE_PREVIEW_ONLY'] = '1'
    publication_style_save_publication(fig, output / f'{plot_hemispheres_STEM}.png')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for label in cycle_labels:
        assert label.get_fontsize() == 8.5
        box = Text.get_window_extent(label, renderer)
        assert fig.bbox.contains(box.x0, box.y0) and fig.bbox.contains(box.x1, box.y1)
    for ax in axes:
        legend = ax.get_legend()
        legend_box = legend.get_window_extent(renderer)
        assert fig.bbox.contains(legend_box.x0, legend_box.y0)
        assert fig.bbox.contains(legend_box.x1, legend_box.y1)
    assert all((plot_hemispheres_digest(Path(path)) == checksum for path, checksum in protected.items()))
    exported = raw[['data', 'ano', 'N', 'S', 'T', 'z_Rsol']].copy()
    exported['IA_for_color'] = ia
    exported['F'] = -z
    exported['N_source_smoothed'] = smooth.N.to_numpy()
    exported['S_source_smoothed'] = smooth.S.to_numpy()
    exported.to_csv(config_paths_RESULTS / 'Figure_08_plotted_series.csv', index=False, float_format='%.14g')
    metadata = {'figure_width_mm': 7.48 * 25.4, 'figure_height_mm': 5.5 * 25.4, 'equal_panel_heights': True, 'layout_update': 'Reduced height from 180.34 to 139.70 mm; unchanged data and styles', 'panels': 3, 'sample_count': len(raw), 'interval': [str(raw.data.iloc[0]), str(raw.data.iloc[-1])], 'data_identical_to_article': True, 'input_sha256': protected, 'first_panel': 'Monthly total SSN=N+S; white background; blue for North and red for South; opacity=.20+.60*min(abs(IA)/3,1); IA=(N-S)/sqrt(N+S), with zero-total months neutral; segments split at zero IA', 'second_panel': 'Original axial position; sign background F=-z; English labels F(t) favors the North / South', 'third_panel': 'Original monthly and source 13-month-smoothed hemispheric SSN; unshifted and unnormalized z(t) overlaid as dotted charcoal line on right axis; horizontal zero marked on z axis', 'cycle_boundary_years': boundaries, 'cycle_boundary_style': 'dotted, #515861, 1.05 pt, alpha=.9; all three panels', 'cycle_labels_only_first_panel': True, 'cycle_font_previous_pt': 7.5, 'cycle_font_current_pt': 8.5, 'no_titles': True, 'no_new_statistical_analysis': True, 'background_is_geometrical_hypothesis': 'North/south favored labels refer to the F=-z convention, not a demonstrated physical hemispheric force.', 'original_sources_unchanged': True}
    (config_paths_RESULTS / 'Figure_08_verification.json').write_text(json.dumps(config_paths_portable_metadata(metadata), ensure_ascii=False, indent=2), encoding='utf-8')
    caption = 'Hemispheric sunspot activity and the axial position of the Sun, 1950–2026. (a) Monthly total SSN, colored by the dominant hemisphere; color intensity increases with |IA|, where IA=(N-S)/sqrt(N+S), and saturates at |IA|=3. (b) Axial position z(t); blue and red shading indicate the north-favored and south-favored states of the geometric convention F(t)=-z(t), respectively. (c) Monthly and 13-month-smoothed hemispheric SSN, overlaid with z(t) as a dotted line on the right-hand axis. The horizontal gray line marks z(t)=0. Vertical dotted lines mark the solar-cycle minima; cycle numbers appear only in panel (a).\n'
    (config_paths_RESULTS / 'Figure_08_caption.txt').write_text(caption, encoding='utf-8')
    if args.separate:
        separate = plot_hemispheres_export_separate_panels(fig, axes, twin, output / 'Panels', preview_only=args.preview_only)
        print('Standalone panels:', ', '.join((item['panel'] for item in separate)))
    print(json.dumps({key: metadata[key] for key in ('panels', 'sample_count', 'interval', 'data_identical_to_article', 'cycle_labels_only_first_panel', 'cycle_font_current_pt', 'original_sources_unchanged')}, indent=2))
    plt.close(fig)
