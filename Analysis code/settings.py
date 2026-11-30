"""settings.py

Author: Ronaldo Coelho Pereira
Role: Master's student and researcher
Field: Aerospace Engineering
Institution: Federal University of Rio Grande do Norte (UFRN)
Program: Graduate Program in Aerospace Engineering (PPGEA)
Research: Master's dissertation "Uma investigação sobre a influência planetária
na variabilidade dos ciclos solares".
Article: "Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion".
Purpose: Define project paths, plotting style, peak-marker placement, and file exports.
Method: Input paths are relative to the project or supplied through environment variables.
Peak-marker displacements are visual only; plotted samples and spectral values are preserved.
PDF and lossless TIFF exports use 1000 dpi for spectra and 600 dpi for coherence maps.
AI assistance (author-reported): OpenAI ChatGPT GPT6.1 Sol; code development.
"""
from __future__ import annotations
from pathlib import Path
import os
import json, re, os
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.ticker import FuncFormatter
import numpy as np
from PIL import Image, ImageDraw
from matplotlib.font_manager import FontProperties
from matplotlib.transforms import Bbox

                                                                         
                                                                          
OUTPUTS = Path(__file__).resolve().parent.parent / 'Outputs'

def output_directory(name):
    path = OUTPUTS / name
    path.mkdir(parents=True, exist_ok=True)
    return path

def save_analysis_figure(fig, path, mixed=False, tiff=True):
    """Embedded-font vector PDF, with 600-dpi raster layers for coherence maps."""
    path = Path(path)
    fig.savefig(path.with_suffix('.pdf'), dpi=600, facecolor='white',
                metadata={'Creator':'Reproducible axial solar-motion analysis'})
    if tiff:
        fig.savefig(path.with_suffix('.tif'), dpi=600 if mixed else 1000,
                    facecolor='white', pil_kwargs={'compression':'tiff_lzw'})

def draw_peak_markers(ax, points, marker_size=4.6, gap=1.0):
    """Separate coincident colored peak markers using display-space offsets.

    Curves retain their original samples. Offset markers are linked to the true
    peak by a short colored guide at the unchanged period coordinate.
    """
    fig=ax.figure
    fig.canvas.draw()
    xy=np.array([ax.transData.transform((p['x'],p['y'])) for p in points])
    parent=list(range(len(points)))
    spacing=(marker_size+gap)*fig.dpi/72
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    for i,a in enumerate(points):
        for j in range(i):
            b=points[j]
            if abs(xy[i,0]-xy[j,0])<spacing and abs(xy[i,1]-xy[j,1])<spacing:
                parent[root(i)]=root(j)
    groups={}
    for i in range(len(points)):groups.setdefault(root(i),[]).append(i)
    extent=ax.get_window_extent()
    half=(marker_size/2+.65)*fig.dpi/72
    displayed=xy.copy()
    for ids in groups.values():
        ids=sorted(ids,key=lambda i:(xy[i,1],i))
        desired=xy[ids,1].copy()
        for k in range(1,len(ids)):desired[k]=max(desired[k],desired[k-1]+spacing)
        desired-=np.mean(desired-xy[ids,1])
        desired+=max(0,extent.y0+half-desired[0])
        desired-=max(0,desired[-1]-(extent.y1-half))
        displayed[ids,1]=desired
    boxes=[];records=[]
    for i,p in enumerate(points):
        marker_y=ax.transData.inverted().transform(displayed[i])[1]
        shift_pt=(displayed[i,1]-xy[i,1])*72/fig.dpi
        if abs(shift_pt)>.05:
            ax.plot([p['x'],p['x']],[p['y'],marker_y],color=p['color'],lw=.45,alpha=.9,zorder=9)
        ax.plot(p['x'],marker_y,'o',ms=marker_size,mfc=p['color'],mec='white',mew=.65,zorder=12)
        boxes.append(Bbox.from_bounds(displayed[i,0]-half,displayed[i,1]-half,2*half,2*half))
        records.append({**p,'marker_y':float(marker_y),'vertical_offset_pt':float(shift_pt),
            'marker_y_pt':float(displayed[i,1]*72/fig.dpi),'stack_group':int(root(i)),
            'group_size':len(groups[root(i)]),'true_peak_retained':True})
    ax._peak_marker_boxes=boxes
    return records

def write_result_table(frame, directory, stem, note, split_column=None):
    """Export result tables as numeric CSV and XLSX files.
    """
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    frame.to_csv(directory/f'{stem}.csv', index=False, encoding='utf-8-sig')
    book=Workbook();book.remove(book.active)
    groups=list(frame.groupby(split_column, sort=False)) if split_column else [('Results', frame)]
    for name,data in groups:
        sheet=book.create_sheet(str(name)[:31]);sheet.append(list(data.columns))
        for row in data.itertuples(index=False,name=None):
            sheet.append([v.item() if isinstance(v,np.generic) else None if isinstance(v,float) and not np.isfinite(v) else v for v in row])
        sheet.freeze_panes='A2';sheet.auto_filter.ref=sheet.dimensions
        sheet.sheet_view.showGridLines=False
        for col in sheet.columns:
            sheet.column_dimensions[col[0].column_letter].width=min(34,max(17,len(str(col[0].value))+2))
            for cell in col:
                cell.font=Font(name='Arial',size=10)
                if cell.row==1:
                    cell.font=Font(name='Arial',size=10,bold=True,color='FFFFFF')
                    cell.fill=PatternFill('solid',fgColor='243F59')
                    cell.alignment=Alignment(wrap_text=True,vertical='center')
                elif isinstance(cell.value,(int,float)):
                    cell.number_format='0' if isinstance(cell.value,int) else '0.000000E+00' if 'power_raw' in str(col[0].value) or 'amplitude_rms_raw' in str(col[0].value) else '0.000'
        sheet.row_dimensions[1].height=44
    readme=book.create_sheet('Definitions');readme.append(['Method and interpretation'])
    for line in note.splitlines():readme.append([line])
    readme.column_dimensions['A'].width=120
    for row in readme:
        row[0].alignment=Alignment(wrap_text=True,vertical='top');row[0].font=Font(name='Arial',size=10)
    book.save(directory/f'{stem}.xlsx')

                                           
config_paths_CODE = Path(__file__).resolve().parent
config_paths_DATA_FILES = config_paths_CODE.parent
config_paths_DATASET = Path(os.environ.get('AXIAL_DATASET_DIR', str(config_paths_DATA_FILES / 'Dataset'))).resolve()
config_paths_KERNELS = Path(os.environ.get('AXIAL_KERNEL_DIR', str(config_paths_DATASET))).resolve()
config_paths_MOTION = config_paths_DATA_FILES / 'Axial motion series'
config_paths_FIGURES = config_paths_DATA_FILES / 'Figures'
config_paths_RESULTS = config_paths_DATA_FILES / '_work' / 'numerical'
config_paths_CACHE = config_paths_DATA_FILES / '_work' / 'cache'
config_paths_REFERENCES = config_paths_DATA_FILES / '_work' / 'reference'
config_paths_TAGS = ('MOS', 'ARS', 'DRS')

def config_paths_aligned_path(tag):
    return config_paths_MOTION / f'Axial range {tag}.csv'

def config_paths_ensure_directories():
    for p in [config_paths_MOTION, config_paths_FIGURES, config_paths_RESULTS, config_paths_CACHE]:
        p.mkdir(parents=True, exist_ok=True)

def config_paths_portable_metadata(value):
    """Keep exported figure provenance relative to Data Files, without PC paths."""

    def string(v):
        text = str(v)
        for root in [str(config_paths_DATA_FILES), str(config_paths_DATA_FILES).replace('\\', '/')]:
            if text.startswith(root):
                return text[len(root):].lstrip('/\\').replace('\\', '/')
        return text
    if isinstance(value, dict):
        return {string(k): config_paths_portable_metadata(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [config_paths_portable_metadata(v) for v in value]
    if isinstance(value, str):
        return string(value)
    return value

                                                
matplotlib.use('Agg')
publication_style_WIDTH_IN = 190 / 25.4
publication_style_TRANSLATIONS = {'Número mensal de manchas solares': 'Monthly Sunspot Number (SSN)', 'Número de manchas solares': 'Sunspot Number (SSN)', 'Número de manchas': 'Sunspot Number (SSN)', 'NMS total alisado': 'Smoothed total SSN', 'NMS médio mensal': 'Monthly mean SSN', 'NMS mensal': 'Monthly SSN', 'NMS anual': 'Annual reconstructed SSN', 'NGM decadal': 'Decadal reconstructed GSN', 'NMS alisado': 'Smoothed SSN', 'NMS no máximo': 'Peak SSN', 'Amplitude do ciclo (NMS)': 'Solar-cycle amplitude (SSN)', 'Duração do máximo (anos)': 'Maximum-phase duration (yr)', 'Fase de máximo × amplitude do ciclo': 'Maximum phase versus cycle amplitude', 'Ascensão × duração do máximo': 'Rising phase versus maximum-phase duration', 'Ascensão × NMS máximo': 'Rising phase versus peak SSN', 'intensidade axial e propriedades dos ciclos solares': 'axial magnitude and solar-cycle parameters', 'Hemisfério Norte (+)': 'Northern hemisphere (+)', 'Hemisfério Sul (−)': 'Southern hemisphere (−)', 'Sol ao sul do BSS': 'Sun south of the SSB plane', 'Sol ao norte do BSS': 'Sun north of the SSB plane', 'favorece o Norte': 'northward geometric indicator', 'favorece o Sul': 'southward geometric indicator', 'direção N': 'northward', 'direção S': 'southward', 'Espectro de amplitude das séries solares': 'Solar amplitude spectra', 'Espectro de potência das séries solares': 'Solar power spectra', 'Potência normalizada': 'Normalized power', 'Amplitude normalizada': 'Normalized amplitude', 'Período (anos)': 'Period (yr)', 'Ano Astronômico': 'Astronomical year', 'Ano': 'Year', 'Coerência wavelet média por banda': 'Band-averaged wavelet coherence', 'Significância por substitutos — p da coerência média por banda': 'Surrogate significance of band-averaged coherence', 'Coerência média': 'Mean coherence', 'Coerência wavelet': 'Wavelet coherence', 'Área com': 'Local significance:', 'Fora do cone de influência': 'Edge-affected region (COI)', 'Grandeza orbital': 'Orbital quantity', 'Banda de período': 'Period band', 'sem correção para comparações múltiplas': 'uncorrected for multiple comparisons', 'Limiar de 5%': '5% threshold', 'Deslocamentos circulares': 'Circular shifts', 'Randomização de fases': 'Phase randomization', 'Valor-p unilateral': 'One-sided p-value', 'Frequência relativa (%)': 'Relative frequency (%)', 'Concordância com o sinal de −z (%)': 'Sign agreement with −z (%)', 'Observado': 'Observed', 'Alisado': 'Smoothed', 'Média mensal': 'Monthly mean', 'Norte': 'North', 'Sul': 'South', 'Antes do': 'Before', 'médio mensal': 'monthly mean', 'mensal': 'monthly', 'alisada': 'smoothed', 'média': 'monthly', 'médio': 'mean', 'Ciclo de Schwabe (~11 a)': 'Schwabe (~11 yr)', 'Ciclo de Hale (~22 a)': 'Hale (~22 yr)', 'Ciclo de Gleissberg (~88 a)': 'Gleissberg (~88 yr)', 'Ciclo de Suess / de Vries (~210 a)': 'Suess–de Vries (~210 yr)', 'Ciclo de Hallstatt (2200 a)': 'Hallstatt (2200 yr)', 'Ciclo de Eddy (1000 a)': 'Eddy (1000 yr)', 'AEC': 'BCE', ' EC': ' CE', ' a CS ': '–SC ', ' a ': ' to ', ' até abril de ': ' through April ', 'DHS alisada na fonte': 'DHS, source-smoothed', 'CS': 'SC', 'NMS': 'SSN', 'NGM': 'GSN', 'anos': 'yr', 'p nominal': 'Nominal p', 'p perm': 'Permutation p', 'parcial': 'partial', 'Mercúrio': 'Mercury', 'Vênus': 'Venus', 'Terra': 'Earth', 'Marte': 'Mars', 'Júpiter': 'Jupiter', 'Saturno': 'Saturn', 'Urano': 'Uranus', 'Netuno': 'Neptune', 'jan.': 'Jan', 'jul.': 'Jul'}

def publication_style_english(text):
    value = str(text)
    for source, target in sorted(publication_style_TRANSLATIONS.items(), key=lambda kv: -len(kv[0])):
        value = value.replace(source, target)
    value = value.replace('0{,}05', '0.05')
    value = re.sub('\\bSC\\s*(\\d+)', 'SC \\1', value)
    identifiers = {'MOS': 'MOS', 'ARS': 'ARS', 'DRS': 'DRS', 'DHS': 'DHS', 'EHS': 'EHS'}
    value = re.sub('\\b(MOS|ARS|DRS|DHS|EHS)\\b', lambda match: identifiers[match.group()], value)
    return value

def publication_style_configure():
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'STIXGeneral', 'DejaVu Serif'], 'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9, 'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'mathtext.fontset': 'stix', 'font.weight': 'normal', 'axes.labelweight': 'normal', 'axes.titleweight': 'normal', 'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'figure.dpi': 120, 'savefig.facecolor': 'white', 'axes.unicode_minus': True, 'axes.spines.top': False, 'axes.spines.right': False})

def publication_style_save_publication(fig, path, kind='line'):
    """Save true vector PDF, lossless TIFF, and preview PNG; remove figure titles.

    Data, normalization, contour thresholds, and phase arrows are untouched.
    Set ARTICLE_PREVIEW_ONLY=1 for a fast layout pass. Default is full export.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    stem = path.with_suffix('')
    captions = []
    for ax in fig.axes:
        for loc in ['left', 'center', 'right']:
            title = ax.get_title(loc=loc)
            if title:
                captions.append(publication_style_english(title))
                ax.set_title('', loc=loc)
                if re.match('^\\([a-z]\\)', title):
                    ax.text(0, 1.025, publication_style_english(title), transform=ax.transAxes, va='bottom', fontsize=8)
        for item in ax.texts:
            if item.get_transform() is ax.transAxes and item.get_position()[1] < 0 and (not re.search('\\b(SC|CS)\\s*\\d', item.get_text())):
                captions.append(publication_style_english(item.get_text()))
                item.set_visible(False)
    if fig._suptitle is not None:
        captions.append(publication_style_english(fig._suptitle.get_text()))
        fig._suptitle.set_visible(False)
    for item in list(fig.texts):
        if item in [fig._supxlabel, fig._supylabel, fig._suptitle]:
            continue
        captions.append(publication_style_english(item.get_text()))
        item.set_visible(False)
    width, height = fig.get_size_inches()
    if width > publication_style_WIDTH_IN:
        fig.set_size_inches(publication_style_WIDTH_IN, min(10.5, height * publication_style_WIDTH_IN / width), forward=True)
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            labels = axis.get_majorticklabels()
            if any((publication_style_english(label.get_text()) != label.get_text() for label in labels)):
                formatter = axis.get_major_formatter()
                axis.set_major_formatter(FuncFormatter(lambda value, pos, f=formatter: publication_style_english(f(value, pos))))
    for item in fig.findobj(match=Text):
        if item.get_text():
            item.set_text(publication_style_english(item.get_text()))
        item.set_fontfamily('serif')
        item.set_fontweight('normal')
        item.set_fontsize(min(10, max(7.0, item.get_fontsize())))
    if kind == 'combination':
        for ax in fig.axes:
            for collection in ax.collections:
                if type(collection).__name__ in ('QuadContourSet', 'QuadMesh'):
                    if getattr(collection, 'filled', True):
                        if type(collection).__name__ == 'QuadContourSet':
                            collection.set_zorder(-10)
                            ax.set_rasterization_zorder(-5)
                        else:
                            collection.set_rasterized(True)
    fig.canvas.draw()
    peak_layout = peak_labels_place_peak_labels(fig)
    texts = [item.get_text() for item in fig.findobj(match=Text) if item.get_visible() and item.get_text()]
    bad = [v for v in texts if re.search('\\b(NMS|CS\\s*\\d|Ano|anos|Norte|Sul|Período|Coerência|manchas|fase[s]?|médio|alisad[ao])\\b', v)]
    if bad:
        raise ValueError(f'Untranslated labels in {stem.name}: {bad}')
    dpi = 600 if kind == 'combination' else 1000
    fig.savefig(stem.with_suffix('.pdf'), format='pdf', dpi=600, facecolor='white', metadata={'Title': stem.name, 'Creator': 'Matplotlib; reproducible numerical data'})
    fig.savefig(stem.with_suffix('.png'), format='png', dpi=240, facecolor='white')
    if os.environ.get('ARTICLE_PREVIEW_ONLY') != '1':
        fig.savefig(stem.with_suffix('.tif'), format='tiff', dpi=dpi, facecolor='white', pil_kwargs={'compression': 'tiff_lzw'})
    record = {'figure': stem.name, 'kind': kind, 'width_mm': float(fig.get_size_inches()[0] * 25.4), 'height_mm': float(fig.get_size_inches()[1] * 25.4), 'tiff_dpi': dpi, 'peak_label_layout': peak_layout, 'external_caption_notes': captions, 'visible_text': texts, 'journal_guide': 'https://www.sciencedirect.com/journal/journal-of-atmospheric-and-solar-terrestrial-physics/publish/guide-for-authors', 'guide_checked': '2026-11-24'}
    stem.with_suffix('.artwork.json').write_text(json.dumps(config_paths_portable_metadata(record), ensure_ascii=False, indent=2), encoding='utf-8')
    print(f'Artwork: {stem.name}', flush=True)
publication_style_configure()

                                          
def peak_labels_register_peaks(ax, points):
    pending = getattr(ax, '_publication_peak_labels', [])
    pending.extend((dict(p) for p in points))
    ax._publication_peak_labels = pending

def peak_labels__intersects_segment(start, end, box):
    """Liang–Barsky intersection with a padded display-space rectangle."""
    delta = np.asarray(end) - np.asarray(start)
    low, high = (0.0, 1.0)
    for j, lo, hi in [(0, box.x0, box.x1), (1, box.y0, box.y1)]:
        if abs(delta[j]) < 1e-12:
            if not lo <= start[j] <= hi:
                return False
        else:
            a, b = sorted(((lo - start[j]) / delta[j], (hi - start[j]) / delta[j]))
            low, high = (max(low, a), min(high, b))
            if high < low:
                return False
    return True

def peak_labels__curve_occupancy(ax, fig, gap):
    """Rasterize curve strokes for annotation-clearance calculations."""
    width, height = np.ceil(fig.bbox.size).astype(int)
    canvas = Image.new('1', (width, height))
    draw = ImageDraw.Draw(canvas)
    for line in ax.lines:
        if not line.get_visible() or len(line.get_xdata()) < 3:
            continue
        xy = line.get_transform().transform(line.get_path().vertices)
        finite = np.isfinite(xy).all(axis=1)
        boundaries = np.flatnonzero(np.diff(np.r_[False, finite, False]))
        stroke = int(np.ceil(line.get_linewidth() * fig.dpi / 72 + 2 * gap))
        for left, right in zip(boundaries[::2], boundaries[1::2]):
            if right - left >= 2:
                points = [tuple(v) for v in np.clip(xy[left:right], -1000000.0, 1000000.0)]
                draw.line(points, fill=1, width=max(1, stroke))
    return np.asarray(canvas, dtype=np.uint8)

def peak_labels__mask_hits(mask, box):
    left = max(0, int(np.floor(box.x0)))
    right = min(mask.shape[1], int(np.ceil(box.x1)) + 1)
    bottom = max(0, int(np.floor(box.y0)))
    top = min(mask.shape[0], int(np.ceil(box.y1)) + 1)
    return bool(mask[bottom:top, left:right].any())

def peak_labels__line_intersection(a, b, c, d):

    def cross(x, y):
        return x[0] * y[1] - x[1] * y[0]
    ab = np.asarray(b) - a
    cd = np.asarray(d) - c
    den = cross(ab, cd)
    if abs(den) < 1e-09:
        return False
    ac = np.asarray(c) - a
    t, u = (cross(ac, cd) / den, cross(ac, ab) / den)
    return 0.01 < t < 0.99 and 0.01 < u < 0.99

def peak_labels__choose_layout(ax, fig, renderer, points):
    dpi = fig.dpi
    padding = 2.0 * dpi / 72
    bounds = ax.get_window_extent(renderer).padded(-3 * dpi / 72)
    mask = peak_labels__curve_occupancy(ax, fig, 1.6 * dpi / 72)
    obstacles = list(getattr(ax,'_peak_marker_boxes',[]))
    marker_box_ids={id(box) for box in obstacles}
    for text in ax.texts:
        if text.get_visible() and text.get_text():
            box = text.get_window_extent(renderer).padded(padding)
            if box.overlaps(bounds):
                obstacles.append(box)
    if ax.get_legend() is not None:
        box = ax.get_legend().get_window_extent(renderer).padded(padding)
        if box.overlaps(bounds):
            obstacles.append(box)
    font = FontProperties(family='serif', size=8, weight='normal')
    merged = []
    for point in points:
        xy = ax.transData.transform((point['x'], point['y']))
        if not np.isfinite(xy).all() or not ax.get_window_extent(renderer).contains(*xy):
            continue
        twin = next((p for p in merged if p['text'] == point['text'] and np.linalg.norm(p['anchor'] - xy) < 3 * dpi / 72), None)
        if twin is not None:
            twin['merged_count'] += 1
            twin['color'] = '#343d46'
        else:
            merged.append({**point, 'anchor': xy, 'merged_count': 1})
    merged.sort(key=lambda p: (-p['anchor'][1], p['anchor'][0]))
    assert sum((p['merged_count'] for p in merged)) == len(points), 'A visible peak label was omitted'
    occupied = list(obstacles)
    leaders = []
    placed = []
    for point in merged:
        anchor = point['anchor']
        width, height, descent = renderer.get_text_width_height_descent(point['text'], font, ismath=False)
        height = max(height, 8 * dpi / 72)
        half = np.array([width / 2 + padding, height / 2 + padding])
        candidates = []
        for dy in [12, 22, 34, 48, 64, 84, 108, 140, -14, -28, -46, -70, -100, -140]:
            for dx in [0, -12, 12, -25, 25, -42, 42, -64, 64, -90, 90, -125, 125, -170, 170]:
                candidates.append(anchor + np.array([dx, dy]) * dpi / 72)
        for y in np.linspace(bounds.y0 + half[1], bounds.y1 - half[1], 16):
            for x in np.linspace(bounds.x0 + half[0], bounds.x1 - half[0], 32):
                candidates.append(np.array([x, y]))
        choices = []
        for center in candidates:
            box = Bbox.from_extents(*center - half, *center + half)
            if not (bounds.contains(box.x0, box.y0) and bounds.contains(box.x1, box.y1)):
                continue
            if any((box.overlaps(other) for other in occupied)) or peak_labels__mask_hits(mask, box):
                continue
            if any((peak_labels__intersects_segment(a, b, box) for a, b in leaders)):
                continue
            edge = np.clip(anchor, center - half, center + half)
            if any((peak_labels__intersects_segment(anchor, edge, other) for other in occupied if id(other) not in marker_box_ids and not other.contains(*anchor))):
                continue
            distance = np.linalg.norm(center - anchor) / (dpi / 72)
            crosses = sum((peak_labels__line_intersection(anchor, edge, a, b) for a, b in leaders))
            score = distance + 0.12 * abs(center[0] - anchor[0]) / (dpi / 72)
            score += 8 if center[1] < anchor[1] else 0
            score += 80 * crosses
            choices.append((score, center, box, edge))
        if not choices:
            raise RuntimeError(f"No collision-free label placement for {point['text']}")
        _, center, box, edge = min(choices, key=lambda c: c[0])
        occupied.append(box)
        leaders.append((anchor, edge))
        placed.append({**point, 'center': center, 'box': box})
    return (placed, mask, obstacles)

def peak_labels_place_peak_labels(fig):
    """Place queued labels once at final publication size; validate clearance."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    reports = []
    for ax in fig.axes:
        points = getattr(ax, '_publication_peak_labels', None)
        if not points:
            continue
        for old in getattr(ax, '_placed_publication_peak_labels', []):
            old.remove()
        placed, mask, obstacles = peak_labels__choose_layout(ax, fig, renderer, points)
        artists = []
        for point in placed:
            fraction = ax.transAxes.inverted().transform(point['center'])
            annotation = ax.annotate(point['text'], xy=(point['x'], point['y']), xycoords='data', xytext=fraction, textcoords='axes fraction', ha='center', va='center', fontsize=8, color=point['color'], fontfamily='serif', fontweight='normal', arrowprops={'arrowstyle': '-', 'color': point['color'], 'lw': 0.55, 'shrinkA': 2, 'shrinkB': 3, 'connectionstyle': 'arc3,rad=0'}, annotation_clip=False, zorder=8)
            annotation.set_in_layout(False)
            artists.append(annotation)
        ax._placed_publication_peak_labels = artists
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        boxes = []
        from matplotlib.text import Text
        for annotation in artists:
            box = Text.get_window_extent(annotation, renderer).padded(0.7 * fig.dpi / 72)
            assert not peak_labels__mask_hits(mask, box), f'Label covers a curve: {annotation.get_text()}'
            assert not any((box.overlaps(b) for b in boxes + obstacles)), f'Overlapping label: {annotation.get_text()}'
            boxes.append(box)
        reports.append({'labels_requested': len(points), 'labels_drawn': len(artists), 'labels_on_curves': 0, 'overlapping_labels': 0, 'labels': [{'text': p['text'], 'period': float(p['x']), 'peak_value': float(p['y']), 'merged_count': p['merged_count'], 'label_axes_fraction': ax.transAxes.inverted().transform(p['center']).tolist()} for p in placed]})
    return reports
