"""overlays.py

Author: Ronaldo Coelho Pereira
Role: Master's student and researcher
Field: Aerospace Engineering
Institution: Federal University of Rio Grande do Norte (UFRN)
Program: Graduate Program in Aerospace Engineering (PPGEA)
Research: Master's dissertation "Uma investigação sobre a influência planetária
na variabilidade dos ciclos solares".
Article: "Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion".
Purpose: Plot sunspot records together with signed and absolute axial acceleration.
Method: Monthly MOS/DHS data, source 13-month-smoothed sunspot numbers, and DE440-derived
monthly axial acceleration. No extra smoothing is applied to the orbital curve.
Total-sunspot overlays cover SC 1-8, SC 9-16, and SC 17-25.
AI assistance (author-reported): OpenAI ChatGPT GPT6.1 Sol; code development.
"""
from __future__ import annotations
from types import SimpleNamespace
from argparse import ArgumentParser
from pathlib import Path
import sys
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd
from settings import publication_style_configure
from settings import publication_style_save_publication
from settings import config_paths_FIGURES
from settings import config_paths_DATASET
from settings import config_paths_aligned_path
import argparse
import hashlib
import importlib.util
import json
import os
from settings import config_paths_portable_metadata
from settings import config_paths_CACHE
from settings import config_paths_RESULTS

                                           
overlay_core__project = Path(__file__).resolve().parent
sys.path.insert(0, str(overlay_core__project))
matplotlib.use('Agg')
overlay_core_PASTA = Path(__file__).resolve().parent
overlay_core_MINIMOS = [(1755, 2), (1766, 6), (1775, 6), (1784, 9), (1798, 4), (1810, 7), (1823, 5), (1833, 11), (1843, 7), (1855, 12), (1867, 3), (1878, 12), (1890, 3), (1902, 1), (1913, 7), (1923, 8), (1933, 9), (1944, 2), (1954, 4), (1964, 10), (1976, 3), (1986, 9), (1996, 8), (2008, 12), (2019, 12)]
overlay_core_NORTE, overlay_core_SUL, overlay_core_ORBITAL, overlay_core_TOTAL = ('#1767a3', '#ad2e4c', '#53575d', '#23272c')

def overlay_core_ler_som(arquivo):
    dados = pd.read_csv(arquivo, usecols=['year_astro', 'month', 'solar', 'az_m_s2', 'abs_az_m_s2'])
    dados['mes'] = 12 * dados.year_astro + dados.month - 1
    dados = dados.set_index('mes').sort_index()
    overlay_core_conferir(dados)
    dados['ano'] = (dados.index + 0.5) / 12
    return dados

def overlay_core_ler_som_alisada(arquivo, som):
    dados = pd.read_excel(arquivo, sheet_name='Dados', usecols=['Ano', 'SSN Alisado'])
    dados['mes'] = np.rint(12 * dados['Ano'] - 0.5).astype(int)
    alisado = dados.set_index('mes')['SSN Alisado']
    alisado = alisado.where(alisado >= 0).rename('solar')
    unido = som.drop(columns='solar').join(alisado, validate='one_to_one')
    unido = unido.dropna(subset=['solar'])
    overlay_core_conferir(unido)
    return unido

def overlay_core_ler_hemisferios(arquivo, som):
    planilha = pd.read_excel(arquivo)
    planilha.columns = planilha.columns.str.strip()
    dados = planilha[[planilha.columns[0], 'Norte A.', 'Sul A.']].copy()
    dados.columns = ['data', 'N', 'S']
    dados = dados.apply(lambda col: pd.to_numeric(col.astype(str).str.replace(',', '.', regex=False), errors='coerce')).dropna()
    dados['mes'] = np.rint(12 * dados.pop('data') - 0.5).astype(int)
    dados = dados.set_index('mes').sort_index()
    overlay_core_conferir(dados)
    dados = dados.join(som[['ano', 'az_m_s2', 'abs_az_m_s2']], validate='one_to_one')
    overlay_core_conferir(dados)
    return dados

def overlay_core_conferir(dados):
    if dados.empty or not np.all(np.diff(dados.index) == 1):
        raise ValueError('Série mensal vazia ou com meses duplicados ou ausentes')
    if not np.isfinite(dados.to_numpy()).all() or (dados.drop(columns='az_m_s2', errors='ignore') < 0).any().any():
        raise ValueError('Série com valores mensais inválidos')

def overlay_core_tracos(ax, dados, inicio, fim, ciclos, colunas, ylim, coluna_orbital, limites_orbitais, *, altura_ciclos=1.018, cor_orbital=overlay_core_ORBITAL):
    direita = ax.twinx()
    trecho = dados[dados.ano.between(inicio, fim, inclusive='left')]
    if trecho.empty:
        raise ValueError(f'Intervalo sem dados: {inicio} a {fim}')
    desenho = {'N': (overlay_core_NORTE, 1.25), 'S': (overlay_core_SUL, 1.25), 'solar': (overlay_core_TOTAL, 0.95), 'solar_alisado': ('#151515', 1.08), 'solar_medio': ('#787878', 0.85)}
    for coluna in colunas:
        cor, largura = desenho[coluna]
        ax.plot(trecho.ano, trecho[coluna], color=cor, lw=largura, zorder=3)
    direita.plot(trecho.ano, trecho[coluna_orbital] * 100000000.0, color=cor_orbital, lw=1.3, ls=(0, (1, 2)), alpha=0.92, zorder=2)
    ax.set(xlim=(inicio, fim), ylim=(0, ylim), xlabel='Ano')
    direita.set_ylim(*limites_orbitais)
    direita.yaxis.set_major_locator(MultipleLocator(1))
    if limites_orbitais[0] < 0:
        direita.axhline(0, color='#818991', lw=0.8, zorder=1)
    ax.yaxis.set_major_locator(MultipleLocator(50 if ylim < 300 else 100))
    ax.xaxis.set_major_locator(MultipleLocator(5 if 'N' in colunas else 10))
    ax.grid(axis='y', color='#dce1e5', lw=0.65)
    ax.set_axisbelow(True)
    ax.spines[['right', 'top']].set_visible(False)
    direita.spines[['left', 'top', 'bottom']].set_visible(False)
    direita.tick_params(axis='y', colors=cor_orbital)
    for numero, esquerda, limite in ciclos:
        if inicio < esquerda < fim:
            ax.axvline(esquerda, color='#8e969e', lw=0.85, ls=(0, (1.5, 2.4)), zorder=1)
        centro = (max(esquerda, inicio) + min(limite, fim)) / 2
        ax.text(centro, altura_ciclos, f'SC {numero}', ha='center', va='bottom', transform=ax.get_xaxis_transform(), color='#474e56', fontsize=9)
    return direita

                                                       
def plot_signed_acceleration_run():
    publication_style_configure()
    solar = overlay_core_ler_som(config_paths_aligned_path('MOS'))
    hemi = overlay_core_ler_hemisferios(config_paths_DATASET / 'DHS.xlsx', solar)
    starts = np.array([y + (m - 1) / 12 for y, m in overlay_core_MINIMOS])
    ends = np.r_[starts[1:], (solar.index[-1] + 1) / 12]
    ymax = float(50 * np.ceil(1.05 * hemi[['N', 'S']].to_numpy().max() / 50))
    limit = float(np.ceil(106000000.0 * solar.az_m_s2.abs().max() * 2) / 2)
    fig, ax = plt.subplots(figsize=(7.48, 3.1))
    fig.subplots_adjust(left=0.09, right=0.9, bottom=0.19, top=0.88)
    cycles = [(i, starts[i - 1], ends[i - 1]) for i in range(19, 26)]
    twin = overlay_core_tracos(ax, hemi, starts[18], ends[-1], cycles, ('N', 'S'), ymax, 'az_m_s2', (-limit, limit))
    ax.set_ylabel('Sunspot Number (SSN)')
    twin.set_ylabel('$a_z(t)$ ($10^{-8}$ m s$^{-2}$)')
    ax.legend(handles=[Line2D([], [], color=overlay_core_NORTE, label='North'), Line2D([], [], color=overlay_core_SUL, label='South'), Line2D([], [], color=overlay_core_ORBITAL, ls=(0, (1, 2)), label='$a_z(t)$')], loc='upper right', frameon=False, ncol=3)
    publication_style_save_publication(fig, config_paths_FIGURES / 'Figure_09.png')
    plt.close(fig)

                                                  
def plot_total_overlays_main():
    fallback = Path(__file__).resolve().parent
    default_project = next((p for p in Path(__file__).resolve().parents if (p / 'publication_style.py').is_file()), fallback)
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, default=default_project)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--preview', action='store_true')
    args = parser.parse_args()
    project = args.project.resolve()
    output = (args.output or config_paths_FIGURES).resolve()
    output.mkdir(parents=True, exist_ok=True)
    if args.preview:
        os.environ['ARTICLE_PREVIEW_ONLY'] = '1'
    sys.path.insert(0, str(project))
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.text import Text
    overlay = SimpleNamespace(**{k.removeprefix('overlay_core_'):v for k,v in globals().items() if k.startswith('overlay_core_')})
    publication_style_configure()
    plt.rcParams['path.simplify'] = False
    som = overlay.ler_som(config_paths_aligned_path('MOS'))
    smooth = overlay.ler_som_alisada(config_paths_DATASET / 'MOS and Cycles.xlsx', som)
    combined = som.rename(columns={'solar': 'solar_medio'}).join(smooth.solar.rename('solar_alisado'), validate='one_to_one')
    start = np.array([y + (m - 1) / 12 for y, m in overlay.MINIMOS])
    end = np.r_[start[1:], (som.index[-1] + 1) / 12]
    groups = [(1, 8), (9, 16), (17, 25)]
    lefts = [som.index[0] / 12, start[8], start[16]]
    rights = [start[8], start[16], end[-1]]
    ymax = float(50 * np.ceil(1.03 * max(som.solar.max(), smooth.solar.max()) / 50))
    orbital_limit = float(np.ceil(106000000.0 * som.abs_az_m_s2.max() * 2) / 2)
    stem = 'Figure_10'
    panel_records = []
    plotted_indices = []
    orbital_color = '#154f7c'
    orbital_width = 0.7
    orbital_dashes = (0.05 / orbital_width, 0.95 / orbital_width)

    def draw_panel(ax, panel, record=False):
        first, last = groups[panel]
        left, right = (lefts[panel], rights[panel])
        cycles = [(n, start[n - 1], end[n - 1]) for n in range(first, last + 1)]
        twin = overlay.tracos(ax, combined, left, right, cycles, ('solar_medio', 'solar_alisado'), ymax, 'abs_az_m_s2', (0, orbital_limit), cor_orbital=orbital_color)
        twin.lines[0].set_linewidth(orbital_width)
        twin.lines[0].set_linestyle((0, orbital_dashes))
        twin.lines[0].set_alpha(1.0)
        twin.lines[0].set_dash_capstyle('round')
        ax.set_ylabel('SSN', labelpad=2)
        ax.set_xlabel('Year', labelpad=2)
        twin.set_ylabel('$|a_z|$ ($10^{-8}$ m s$^{-2}$)', labelpad=2)
        ax.tick_params(axis='both', pad=2)
        twin.tick_params(axis='y', pad=2)
        ax.text(-0.055, 1.035, f'({chr(97 + panel)})', transform=ax.transAxes, fontsize=9)
        if panel == 0:
            ax.legend(handles=[Line2D([], [], color='#787878', lw=0.85, label='Monthly SSN'), Line2D([], [], color='#151515', lw=1.08, label='Smoothed SSN'), Line2D([], [], color=orbital_color, ls=(0, orbital_dashes), lw=orbital_width, alpha=1.0, dash_capstyle='round', label='$|a_z|$')], loc='upper right', ncol=3, frameon=False, fontsize=7.5, handlelength=2.3, columnspacing=1.2)
        selected = combined[combined.ano.between(left, right, inclusive='left')]
        original_line = twin.lines[0]
        assert np.array_equal(original_line.get_xdata(), selected.ano.to_numpy())
        assert np.array_equal(original_line.get_ydata(), selected.abs_az_m_s2.to_numpy() * 100000000.0)
        assert np.array_equal(ax.lines[0].get_ydata(), selected.solar_medio.to_numpy())
        assert np.array_equal(ax.lines[1].get_ydata(), selected.solar_alisado.to_numpy(), equal_nan=True)
        if record:
            plotted_indices.extend(selected.index.tolist())
            panel_records.append({'panel': chr(97 + panel), 'cycles': [first, last], 'left_year': float(left), 'right_year': float(right), 'first_month_index': int(selected.index[0]), 'last_month_index': int(selected.index[-1]), 'monthly_samples': len(selected), 'orbital_smoothing': False, 'solar_smoothing': 'Same source-smoothed SSN column as the preceding figure'})
        return twin
    fig, axes = plt.subplots(3, 1, figsize=(190 / 25.4, 5.45))
    fig.subplots_adjust(left=0.062, right=0.944, bottom=0.075, top=0.965, hspace=0.46)
    for panel, ax in enumerate(axes):
        draw_panel(ax, panel, True)
    assert plotted_indices == combined.index.tolist(), 'Missing, duplicated, or reordered original monthly samples'
    publication_style_save_publication(fig, output / f'{stem}.png')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    outside = []
    undisplayed_ticks = set()
    for axis_owner in fig.axes:
        for axis, limits in ((axis_owner.xaxis, axis_owner.get_xlim()), (axis_owner.yaxis, axis_owner.get_ylim())):
            for tick in axis.get_major_ticks():
                if not min(limits) <= tick.get_loc() <= max(limits):
                    undisplayed_ticks.update((id(tick.label1), id(tick.label2)))
    for text in fig.findobj(match=Text):
        if id(text) in undisplayed_ticks or not text.get_visible() or (not text.get_text()):
            continue
        box = text.get_window_extent(renderer)
        if box.width and box.height and (box.x0 < -1 or box.y0 < -1 or box.x1 > fig.bbox.width + 1 or (box.y1 > fig.bbox.height + 1)):
            outside.append(text.get_text())
    plt.close(fig)
    if outside:
        raise ValueError(f'Text outside the figure: {outside}')
    for panel in range(3):
        fig, ax = plt.subplots(figsize=(190 / 25.4, 1.82))
        fig.subplots_adjust(left=0.062, right=0.944, bottom=0.19, top=0.9)
        draw_panel(ax, panel)
        publication_style_save_publication(fig, output / 'Panels' / f'{stem}_{chr(97 + panel)}.png')
        plt.close(fig)
    published = combined[['ano', 'solar_medio', 'solar_alisado', 'abs_az_m_s2']].copy()
    published.columns = ['year', 'monthly_SSN', 'source_smoothed_SSN', 'monthly_abs_az_m_s2_unmodified']
    published.to_csv(config_paths_RESULTS / f'{stem}_plotted_data.csv', index=False, float_format='%.17g')
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (config_paths_aligned_path('MOS'), config_paths_DATASET / 'MOS and Cycles.xlsx')}
    metadata = {'figure': stem, 'panels': panel_records, 'total_monthly_samples': len(combined), 'data_verification': 'Exact equality between plotted vertices and the original monthly source arrays', 'no_missing_or_duplicate_months': True, 'orbital_processing_added': 'none', 'matplotlib_path_simplification': False, 'x_shifts_added': False, 'orbital_linewidth_points': orbital_width, 'orbital_line_alpha': 1.0, 'orbital_color': orbital_color, 'orbital_dash_pattern': list(orbital_dashes), 'orbital_dot_spacing_points': 1.0, 'originals_preserved': True, 'source_sha256': hashes, 'figure_width_mm': 190, 'figure_height_mm': 5.45 * 25.4, 'separate_panel_height_mm': 1.82 * 25.4, 'axes_horizontal_fraction': 0.944 - 0.062, 'outside_text': outside, 'units': {'SSN': 'sunspot number', 'orbital_axis': '1e-8 m/s2'}, 'formats': 'Vector PDF; 1000-dpi lossless TIFF; PNG preview; individual a/b/c exports'}
    (config_paths_RESULTS / f'{stem}_verification.json').write_text(json.dumps(config_paths_portable_metadata(metadata), ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(config_paths_portable_metadata(metadata), ensure_ascii=True, indent=2))
