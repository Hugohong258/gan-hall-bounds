"""Rebuild one manuscript in a new directory. Original inputs are never changed.
Python 3.12.3 was used in the reference run. See README.md for dependencies.
"""
import sys,os,subprocess,shutil,csv,hashlib,json,tempfile
from pathlib import Path
import argparse
project='gan_r4'
root=Path(__file__).resolve().parent
def require(ok,why):
    if not ok:raise RuntimeError(why)
def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,help='new (not previously existing) output directory')
    p.add_argument('--verify',action='store_true',help='check the supplied numerical certificates without drawing figures')
    p.add_argument('--compile',action='store_true',help='also compile the LaTeX with Tectonic')
    p.add_argument('--search',action='store_true',help='regenerate candidate inputs, then check the regenerated versions')
    args=p.parse_args()
    if args.verify and args.compile:p.error('omit --verify to draw figures before compilation')
    if args.compile and not all((root/f).is_file() for f in ('main.tex','supplement.tex','references.bib')):
        p.error('to use --compile, place the article and supplement TeX sources beside reproduce.py')
    out=args.out.resolve() if args.out else Path(tempfile.mkdtemp(prefix='rebuild-',dir=root))
    if args.out:out.mkdir(parents=True,exist_ok=False)
    print('Working copy:',out,flush=True)
    S=out/'code';S.mkdir()
    for f in (root/'code').iterdir():
        if f.is_file() and not f.name.startswith('proposed') and f.suffix in ('.py','.json','.csv'):shutil.copy2(f,S/f.name)
    for locked in ('journal_protocol.md','lock_pretest.sha256','sample_c_plan.md'):
        shutil.copy2(root/locked,out/locked)
    shutil.copytree(root/'pretest',out/'pretest')
    for a in ['*.tex','*.bib']:
        for f in root.glob(a):
            if f.name!='specimens.tex':shutil.copy2(f,out/f.name)
    env=os.environ.copy()
    if args.verify and not args.search:
        for name in ('PYTHONPATH','PYTHONHOME'):env.pop(name,None)
    env.update(PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def command(*argv,folder=S):
        line=[str(v) for v in argv]
        print(' '.join(line),flush=True)
        subprocess.run(line,cwd=folder,check=True,env=env)
    def script(name,*opts):
        # Verification is intentionally independent of site packages.
        flags=['-S','-B'] if args.verify and not args.search else ['-B']
        command(sys.executable,*flags,name+'.py',*opts)
    def series(names):
        for key in names.split():script(key)
    def take(src,dst):shutil.copyfile(S/src,S/dst)
    def getcsv(f,folder='results'):
        with (S/folder/(f+'.csv')).open(encoding='utf8') as fp:return list(csv.DictReader(fp))
    results={}
    if args.search:
        script('refine');script('refine','--paired')
        take('proposed.json','certificates.json')
        take('proposed_pairs.json','certificates_pairs.json')
        script('certify')
        script('envelope','--generate')
        take('proposed_envelope.json','envelope.json')
        script('fit_cover')
        take('proposed_mobility.json','mobility.json')
        script('positive_search')
        take('proposed_positive.json','positive.json')
    series('certify check_isotropic envelope mobility geometry robust shape angular tensor_floor test_certificates window bar_optimum test_geometry')
    a=getcsv('shape','checked')[0];s=getcsv('angular','checked')[54]
    aud=getcsv('isotropic_audit','checked')
    require(len(aud)==9 and aud[-1]['max_discrepancy_ohm']=='<1e-70','isotropic limit')
    results['isotropic_exact_evaluations']=sum(int(t['field_evaluations']) for t in aud[:-1])
    tf=getcsv('tensor_floor','checked')[0]
    require(tf['error_lower']=='0.11349192000' and float(tf['error_upper'])<.11349193,'tensor floor')
    results['minimum_tensor_error_ohm']=[tf['error_lower'],tf['error_upper']]
    require(a['lower']=='1.22243468' and a['upper']=='1.22243469','individual anisotropy')
    require(s['field_id']=='observation_54' and 8.96315205<float(s['spread_pp_lower'])<8.96315206,'directional range')
    require(len(getcsv('paired','checked'))==55,'field count')
    fixed=next(r for r in getcsv('fixed','checked') if r['field_id']=='observation_54' and r['K0']=='1.5')
    require(fixed['fraction']=='2/3' and 5.97543<float(fixed['spread_pp_lower'])<5.97544,'fixed laboratory directions')
    results['fixed_1p5_pp_lower']=fixed['spread_pp_lower']
    results.update(minimum_ratio=[a['lower'],a['upper']],spread_percentage_points=[s['spread_pp_lower'],s['spread_pp_upper']])
    g=getcsv('bar_optimum','checked')[0]
    require(g['A_lo']=='1.02927954' and g['A_hi']=='1.02927955','bar bracket')
    cg=getcsv('bar_optimum','checked')[1]
    require(cg['A_lo']=='1.02104277' and cg['A_hi']=='1.02104278','cutoff bar bracket')
    results['bar_cut_ratio']=[cg['A_lo'],cg['A_hi']]
    w={r['case']:r for r in getcsv('windows','checked')}
    v={r['case']:r for r in getcsv('window_witnesses','checked')}
    require(float(w['CSV_0.50']['spread_pp_lower'])>6.25,'cutoff sheet')
    require(float(w['Fig4_expanded']['spread_pp_lower'])>10.13,'2 K threshold')
    require(float(v['FigS3_expanded']['total_including_pad_upper'])<.885,'bar comparison')
    results.update(bar_ratio=[g['A_lo'],g['A_hi']],CSV_29pairs_spread_pp_lower=w['CSV_0.50']['spread_pp_lower'],
                   Fig4_expanded_pp_lower=w['Fig4_expanded']['spread_pp_lower'],
                   FigS3_expanded_peak_upper=v['FigS3_expanded']['total_including_pad_upper'])
    series('density bar_direction bar_scalar alternatives direction hold_directions')
    freq=getcsv('bar_frequency','checked')
    require(1.76826<float(freq[0]['min_error_lower_ohm'])<1.76827,'central counts')
    floor=next(x for x in getcsv('bar_floor','checked')
               if x['T_K']=='3' and x['error_ohm']=='1.00')
    need3=getcsv('bar_windows','checked')[3]
    angular=getcsv('bar_direction','checked')[0]
    fall=getcsv('bar_mobility_ratio','checked')[0]
    dual=getcsv('bar_scalar','checked')[1]
    ox=getcsv('oxide_common','checked')
    require(len(getcsv('bar_curve','checked'))==151 and
            len(getcsv('bar_split_witnesses','checked'))==36,'density checks')
    require(len(getcsv('oxide_heldout','checked'))==56 and len(ox)==24,'oxide controls')
    results.update(frequency_floor_3K_T=floor['sum_min_T'],
                  expanded_floor_T=[need3['sum_lower_T'],need3['sum_upper_T']],
                  triple_lower_3K_ohm=angular['triple_lower_ohm'],
                  mobility_ratio_drop_percent=fall['relative_fall_percent_lower'],
                  variable_scalars_worst_ohm=max(dual['adverse_X_ohm'],dual['adverse_Y_ohm']),
                  oxide_10K_common_pp_upper=[ox[i]['common_upper_pp'] for i in (0,12)])
    series('bar_grid current_bound check_currents oracle record_check record_angles parity pointwise four_readings positive well_control counterflow score_check')
    def one(file,**tags):
        pick=[t for t in getcsv(file,'checked') if all(t[k]==str(v) for k,v in tags.items())]
        require(len(pick)==1,'single row for '+file+' '+repr(tags))
        return pick[0]
    iso=one('positive',T_K=2,cap_T=0)
    tx=one('record_limits',T_K=2,case='nominal')
    robust_iso=one('positive_stress',T_K=2,dual_for_cap=0,case='calibration')
    robust_tx=one('record_limits',T_K=2,case='calibration')
    inv=one('point_bounds',T_K=2,case='pub_cal')
    four=one('four_readings',tolerance=1)
    th=one('record_thresholds',T_K=2,count='table1_upper')
    direc=one('record_angles',T_K=2,counts='table1_upper')
    require(5.608<float(four['density_min_1e13'])<5.609 and
            5.64923<float(iso['n_1e13'])<5.64924 and
            5.34467<float(tx['tensor_min_1e13'])<5.34468,'2 K nominal minima')
    require(5.288<float(robust_iso['n_min_1e13'])<5.289 and
            5.084<float(robust_tx['tensor_min_1e13'])<5.085 and
            1019.93<float(robust_tx['omit_T'])<1019.94,'density stress test')
    require(float(inv['light_upper'])<.714 and float(inv['heavy_lower'])>1.007,
            'all inverse branches')
    require(2.99024<float(th['lower_ohm'])<float(th['upper_ohm'])<2.99025 and
            float(direc['range_lower'])>111.98 and float(direc['peak_example'])<=3,
            'nonempty journal angular test')
    require(len(getcsv('oracle','checked'))==15 and
            len(getcsv('record_oracle','checked'))==10 and
            len(getcsv('score_check','checked'))==24 and
            len(getcsv('well_count','checked'))==72,'RMS projection and controls')
    results.update(journal_four_entries_1e13=four['density_min_1e13'],
        journal_nominal_minima_1e13=[iso['n_1e13'],tx['tensor_min_1e13']],
        journal_calibrated_lower_1e13=[robust_iso['n_min_1e13'],robust_tx['tensor_min_1e13']],
        journal_tensor_threshold_ohm=[th['lower_ohm'],th['upper_ohm']],
        journal_three_directions_ohm=direc['range_lower'],
        journal_mobility_ratio_bounds=[inv['light_upper'],inv['heavy_lower']],
        test_grid_floors=25,rescored_transfers=24)
    inc2=one('increment_bound',T_K=2,case='journal_relaxed')
    inc3=one('increment_bound',T_K=3,case='expanded')
    cancel=getcsv('cancellation','checked')[-1]
    require(float(inc2['three_lower'])>13.46 and float(inc3['three_lower'])>13.17 and
            cancel['xx']==cancel['shifted_yy'] and float(cancel['three_increment'])>16.25,
            'general coupled increment')
    results['two_field_coupled_ohm']=[inc2['three_lower'],inc3['three_lower']]
    series('sample_c shape_control many check_tables')
    two=one('short_tests',case='nominal')
    two_cal=one('short_tests',case='calibrated')
    results['two_field_short_1e13']=[two['isotropic_1e13'],two_cal['isotropic_1e13']]
    results['three_field_enclosure_rows']=704
    limits=getcsv('many_bounds','checked')
    examples=getcsv('many_examples','checked')
    peaks={t:max(abs(float(r[k])) for r in examples if r['example']==t
          for k in ('dX_ohm','dY_ohm')) for t in ('reference','central','upper')}
    require([float(r['density_lower_1e13']) for r in limits]==[4.77,4.74,4.715,4.7161,4.6031]
            and len(examples)==24 and peaks['reference']<.93 and max(peaks.values())<1,
            'independent anisotropic channels')
    results['three_channel_peak_ohm']=peaks
    results['isotropic_aggregate_4p60_condition_enclosure']=[limits[-1]['condition_cap'],
             next(r['condition'] for r in examples if r['example']=='central')]
    exts=getcsv('sample_c_profile','checked')
    pred=getcsv('sample_c_transfer','checked')
    triple=getcsv('sample_c_three','checked')
    base=one('sample_c_profile',scan=43,grid='main',group='joint')
    simple=one('shape_gan',T_K=2)
    require(len(exts)==660 and len(pred)==352 and len(triple)==704 and
            30.7329<float(base['E_lower'])<30.7330 and
            .54325<float(simple['lower'])<float(simple['upper'])<.54326,
            'external Hall bar and free GaN fits')
    pooled={k:(sum(float(r['rms'])**2 for r in pred if r['rule']==k)/88)**.5
            for k in ('carry','own','zero','interpolate')}
    require(17.595<pooled['carry']<17.596 and 11.739<pooled['own']<11.740 and
            8.491<pooled['interpolate']<8.492,'transfer across contacts')
    require(sum(int(r['separated']) for r in triple if r['dB']=='.009' and
                r['low']=='10' and r['error']=='15')==19,'three-point data')
    results['same_bar_raw_rms_ohm']=pooled
    results['same_bar_four_traces_peak_ohm']=[base['E_lower'],base['E_upper']]
    results['GaN_free_shape_ohm']=[r['upper'] for r in getcsv('shape_gan','checked')]
    if not args.verify:
        series('tensor least_squares compare_protocols eigencheck floor_search orientation figures series_match geometry_forward geometry_figure')
        series('predict predict_bar transfer extrapolate coupling spectrum published physical_figures new_figures supp_figures raw_figure')
        for f,n in [('published',180),('published_direct',140),('wave_fft',168),
                    ('wave_transfer',112),('transfer',126),('coupled_transfer',92)]:
            require(len(getcsv(f,'checked'))==n,'expected rows for '+f)
        for row in getcsv('score_check','checked'):
            t,u,key=row['source_K'],row['target_K'],row['rule']
            lab=dict(source_K=t,target_K=u,rule=key,f1_T='0' if key=='free_counts' else '166')
            if u in ('2','17'):
                other=one('published',variant=0,**lab)
            elif key=='fixed_ratio':
                other=one('coupled_transfer',extraction=0,**lab)
            else:
                other=one('transfer',extraction=0,train_pairs=2,**lab)
            for x,y in [('calibration_floor','cal_rms'),('rms_floor','rms'),('peak_floor','peak'),
                        ('rms_X_floor','rms_X'),('rms_Y_floor','rms_Y')]:
                if y not in other:
                    y={'cal_rms':'calibration_rmse','rms':'test_rmse','peak':'test_peak'}[y]
                require(abs(float(row[x])-float(other[y]))<.001,'forecast drift '+repr(lab))
        results['journal_primary_rms_ohm']=[one('published',variant=0,source_K=t,target_K=u,
                 f1_T=166,rule='absolute')['rms'] for t,u in [(3,17),(20,2)]]
        checks=getcsv('prediction','checked')
        barchecks=getcsv('bar_prediction','checked')
        require(len(checks)==90 and len(barchecks)==40,'held-out prediction grid')
        def score(model,split):
            return float(next(r for r in checks if r['model']==model and
                   r['source']=='2K28' and r['split']==split)['rmse_ohm'])
        require(.17<score('tensor5','blocks')<.18<score('series5','blocks')<.19 and
                .27<score('series5','high')<.29<score('tensor5','high')<.30,
                'order of two five-parameter models')
        results['paired_refits']=len(getcsv('prediction_folds','checked'))+len(getcsv('bar_prediction_folds','checked'))
        tags=getcsv('series_match','checked')
        require(len(tags)==84 and tags[0]['panel']==tags[42]['panel']=='2c_sheet'
                and tags[0]['T_K']==tags[42]['T_K']=='10','plot rankings')
        results['nearest_plotted_pair']='Fig. 2(c), 10 K, both preprocessing choices. No file ID inferred.'
    if args.compile:
        require(shutil.which('tectonic'),'Tectonic must be installed to compile the manuscript')
        for source in sorted(out.glob('*.tex')):
            if source.stem not in ('main','supplement'):continue
            command('tectonic','--keep-logs',source.name,folder=out)
            log=source.with_suffix('.log').read_text(encoding='utf8',errors='replace')
            require(not any(s in log for s in ('Overfull ', 'undefined references',
                   'undefined citations','multiply defined','Missing character:')),'check '+source.name)
    (out/'run_summary.json').write_text(json.dumps({'study':project,'python':sys.version.split()[0],'checks':results},indent=2)+'\n',encoding='utf8')
    print('PASS',project,results)
if __name__=='__main__':run()
