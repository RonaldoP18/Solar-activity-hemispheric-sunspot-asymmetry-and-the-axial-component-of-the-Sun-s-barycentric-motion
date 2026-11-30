"""run_analysis.py

Author: Ronaldo Coelho Pereira
Role: Master's student and researcher
Field: Aerospace Engineering
Institution: Federal University of Rio Grande do Norte (UFRN)
Program: Graduate Program in Aerospace Engineering (PPGEA)
Research: Master's dissertation "Uma investigação sobre a influência planetária
na variabilidade dos ciclos solares".
Article: "Solar activity, hemispheric sunspot asymmetry, and the axial component of the Sun’s barycentric motion".
Purpose: Run the complete workflow or selected processing and analysis stages.
Method: JPL DE440/DE441, sunspot observations, cosmogenic reconstructions, and prepared axial series.
Stages include solar-equatorial projection, temporal filtering/alignment, Fourier analysis,
999-surrogate coherence and sign-agreement tests, figure export, and numerical validation.
AI assistance (author-reported): OpenAI ChatGPT GPT6.1 Sol; code development.
"""
from pathlib import Path
import argparse,sys,json,hashlib,os
import numpy as np
import pandas as pd
import settings as cfg

def invoke(function,*arguments):
    saved=sys.argv[:]
    try:
        sys.argv=[function.__name__,*map(str,arguments)]
        return function()
    finally:sys.argv=saved

def article_figures(preview=False):
    import fourier,wavelet,hemispheres,overlays
    flag=['--preview-only'] if preview else []
    invoke(fourier.plot_solar_spectrum_main,*flag)
    invoke(fourier.plot_axial_spectra_main,*flag)
    invoke(hemispheres.plot_hemispheres_main,'--separate',*flag)
    overlays.plot_signed_acceleration_run()
    invoke(overlays.plot_total_overlays_main,*(['--preview'] if preview else []))
    invoke(wavelet.plot_wavelet_main,*flag)

def validate(require_tiff=True):
    import data_processing as data,wavelet
    rotation=data.axial_dynamics_ROT
    np.testing.assert_allclose(rotation@rotation.T,np.eye(3),atol=3e-15)
    np.testing.assert_allclose(np.linalg.det(rotation),1,atol=3e-15)
    report={'frame_rotation_orthonormal':True,'aligned_samples':{},'wavelet':{},'fourier':{}}
    for tag,n in [('MOS',3319),('ARS',2896),('DRS',865)]:
        frame=pd.read_csv(cfg.config_paths_aligned_path(tag));assert len(frame)==n
        assert np.isfinite(frame.to_numpy()).all()
        assert np.allclose(np.diff(frame.decimal_year),dict(MOS=1/12,ARS=1,DRS=10)[tag],rtol=0,atol=2e-12)
        report['aligned_samples'][tag]=n
    count=0
    for tag in cfg.config_paths_TAGS:
        for variable in wavelet.wavelet_analysis_VARIABLES:
            with np.load(cfg.config_paths_RESULTS/f'{tag}_{variable}.npz') as z:
                assert int(z['n_surrogates'])==999 and bool(z['orbit_fixed'])
                assert z['coherence'].shape==z['phase'].shape==z['valid'].shape==z['p_local'].shape
                assert np.all((z['coherence']>=0)&(z['coherence']<=1))
                count+=1
    summary=wavelet.wavelet_band_summary();assert len(summary)==88
    saved=pd.read_csv(cfg.OUTPUTS/'wavelet coherence analysis'/'Wavelet band summary.csv')
    pd.testing.assert_frame_equal(summary,saved,check_exact=False,atol=1e-10,rtol=1e-12)
    report['wavelet']={'maps':count,'bands':len(summary),'surrogates_per_pair':999,'phase_convention_tested':True}
    wavelet.wavelet_core_selftest()
    for folder,stem,expected in [('Fourier analysis solar','Solar top 20 peaks',3),('Fourier analysis axial','Axial top 20 peaks',24)]:
        table=pd.read_csv(cfg.OUTPUTS/folder/f'{stem}.csv',float_precision='round_trip')
        groups=list(table.groupby(['series','variable'],sort=False));assert len(groups)==expected
        for _,group in groups:
            assert 0<len(group)<=20 and np.all(np.diff(group.power_raw)<=0)
            np.testing.assert_allclose(group.amplitude_rms_raw**2,group.power_raw,rtol=1e-12,atol=0)
            np.testing.assert_allclose(group.amplitude_normalized**2,group.power_normalized,rtol=1e-12,atol=1e-15)
        report['fourier'][folder]={'series':len(groups),'peaks':len(table)}
    outputs=list(cfg.OUTPUTS.rglob('*.pdf'));assert len(outputs)==44,len(outputs)
    report['analysis_pdfs']=len(outputs)
    from PIL import Image
    tiffs=list(cfg.OUTPUTS.rglob('*.tif'))
    if require_tiff:assert len(tiffs)==44,len(tiffs)
    for pdf in outputs:
        image_path=pdf.with_suffix('.tif')
        if require_tiff:assert image_path.is_file(),image_path
        if image_path.is_file():
            expected=600 if 'wavelet coherence analysis' in str(image_path) else 1000
            with Image.open(image_path) as image:
                assert all(abs(v-expected)<.1 for v in image.info['dpi']),(image_path,image.info.get('dpi'))
                assert abs(image.width-190/25.4*expected)<2,(image_path,image.size)
    report['analysis_tiffs']=len(tiffs)
    layouts=json.loads((cfg.config_paths_RESULTS/'fourier_marker_layout.json').read_text(encoding='utf-8'))
    assert len(layouts)==20
    separated=0
    for layout in layouts:
        groups={}
        for point in layout['markers']:
            assert point['true_peak_retained']
            groups.setdefault(point['stack_group'],[]).append(point)
        for points in groups.values():
            if len(points)>1:
                yy=np.sort([p['marker_y_pt'] for p in points])
                assert np.all(np.diff(yy)>=5.6-1e-6)
                separated+=1
    report['separated_peak_marker_groups']=separated
    (cfg.config_paths_RESULTS/'organized_validation.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps(report,indent=2),flush=True)
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--steps',nargs='+',choices=['all','prepare','fourier','agreement','wavelet','outputs','article-figures','workbooks','validate'],default=['outputs','validate'])
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--force-ephemerides',action='store_true')
    parser.add_argument('--tiff',dest='tiff',action='store_true',default=True,help='Export PDF and TIFF analysis graphs (default).')
    parser.add_argument('--no-tiff',dest='tiff',action='store_false',help='Export analysis graphs as PDF only.')
    parser.add_argument('--preview-only',action='store_true')
    args=parser.parse_args();cfg.config_paths_ensure_directories()
    active=set(args.steps)
    if 'all' in active:active={'prepare','fourier','agreement','wavelet','outputs','article-figures','workbooks','validate'}
    print('Dataset:',cfg.config_paths_DATASET,flush=True)
    if args.preview_only:os.environ['ARTICLE_PREVIEW_ONLY']='1'
    if 'prepare' in active:
        import data_processing
        data_processing.prepare_data_run(args.force_ephemerides)
    if 'fourier' in active:
        import fourier
        fourier.compute_fourier_run()
    if 'agreement' in active:
        import hemispheres
        hemispheres.compute_agreement_run()
    if 'wavelet' in active:
        import wavelet
        for tag in cfg.config_paths_TAGS:wavelet.wavelet_analysis_calculate(tag,999,args.workers)
    if 'outputs' in active:
        import fourier,wavelet
        fourier.export_fourier_outputs(tiff=args.tiff)
        wavelet.export_wavelet_outputs(tiff=args.tiff)
    if 'article-figures' in active:article_figures(args.preview_only)
    if 'workbooks' in active:
        import data_processing
        data_processing.export_workbooks_portable_run()
    if 'validate' in active:validate(require_tiff=args.tiff)
    print('Requested steps completed.',flush=True)

if __name__=='__main__':main()
