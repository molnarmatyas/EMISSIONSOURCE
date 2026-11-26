"""Run the real batch script in temporary fresh checkouts with tiny fake executables."""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess
import tempfile

repo = Path(__file__).resolve().parents[2]
script_source = (repo / 'do_all_urqmd.sh').read_text()
energies = ['3p0', '27']
cut_suffixes = ['', '_strictqLCMS', '_looseqLCMS']
grid_suffixes = ['', '_coarseFFT', '_fineFFT']
fit_suffixes = ['', '_narrowqFit', '_wideqFit']
fit_tags = ['_Cq_fitresults', '_strictqLCMS_Cq_fitresults', '_looseqLCMS_Cq_fitresults',
            '_Cq_fitresults_narrowqFit', '_Cq_fitresults_wideqFit',
            '_Cq_coarseFFT_fitresults', '_Cq_fineFFT_fitresults']
stub = r'''#!/usr/bin/env python3
from pathlib import Path
import json, os, sys, time
base = Path(os.environ['MOCK_BASE'])
name = Path(sys.argv[0]).name
args = sys.argv[1:]
if name == 'sleep':
    time.sleep(.005)
    sys.exit(0)
with (base/'calls.log').open('a') as log:
    log.write(json.dumps([name,args])+'\n')
failure = os.environ.get('MOCK_FAIL','')
prefix = 'UrQMD_3d_source_0-10cent_all_'
if name == 'make':
    for folder in ['analysed','logfiles','figs/fitting/lcms/FFT','figs/syserr/FFT','figs/comparison/Drho_FFT','FFTmethod/results','levyfit/exe','levyfit/object/deps','levyfit/results']:
        assert (base/folder).is_dir(), 'missing fresh-checkout directory: '+folder
    if 'compare_methods.exe' in args and failure == 'comparison_build': sys.exit(1)
    if 'pairsource_urqmd.exe' in args:
        assert not any(a.startswith('FFT=') for a in args)
elif name == 'converter_f19.exe':
    Path('AuAu_'+args[0]+'_tree.root').write_text('particles')
elif name == 'pairsource_urqmd.exe':
    if failure == 'analysis': sys.exit(1)
    assert Path('AuAu_'+args[0]+'_tree.root').is_file()
    suffix = ['', '_strictqLCMS', '_looseqLCMS'][int(args[1])]
    output = Path(prefix+args[0]+suffix+'.root')
    output.write_text('writing')
    time.sleep(.02)
    output.write_text('pairs')
elif name == 'transform_fft.exe':
    if failure == 'transform': sys.exit(1)
    source = Path(args[0]); grid = int(args[args.index('--binning')+1])
    assert source.read_text() == 'pairs', 'transform started before analysis completed'
    if grid: assert '_strictqLCMS' not in source.name and '_looseqLCMS' not in source.name
    Path(args[args.index('--output')+1]).write_text('cq')
elif name == 'CqFit.exe':
    if failure == 'fit': sys.exit(1)
    source = Path(args[0]); assert source.read_text() == 'cq'
    variation = int(args[args.index('--fit-range')+1])
    suffix = ['', '_narrowqFit', '_wideqFit'][variation]
    source.with_name(source.name[:-9]+'_fitresults'+suffix+'_FFT.root').write_text('fit')
    if failure == 'invalid_fit' and source.name == prefix+'3p0_Cq_FFT.root' and variation == 0: sys.exit(2)
elif name == 'calc_and_plot_syserr_FFT.exe':
    assert Path(args[args.index('--input-dir')+1]) == base/'analysed'
    selected = args[args.index('--energies')+1].split(',')
    tags = ['_Cq_fitresults', '_strictqLCMS_Cq_fitresults', '_looseqLCMS_Cq_fitresults',
            '_Cq_fitresults_narrowqFit', '_Cq_fitresults_wideqFit', '_Cq_coarseFFT_fitresults', '_Cq_fineFFT_fitresults']
    for energy in selected:
        for tag in tags:
            assert (base/'analysed'/(prefix+energy+tag+'_FFT.root')).read_text() == 'fit', 'final plotter started too early or variant missing'
    (base/'FFTmethod/results/syserr_results_FFT.root').write_text('final')
    if failure == 'final': sys.exit(1)
    if failure == 'final_crash': sys.exit(139)
    if failure in ['invalid_fit','partial_final']: sys.exit(2)
elif name == 'EbE_or_Eavg_1d3d_fit.exe':
    if failure == 'drho_fit': sys.exit(1)
    suffix = ['', '_strictqLCMS', '_looseqLCMS'][int(args[5])]
    assert (base/'analysed'/(prefix+args[1]+suffix+'.root')).read_text() == 'pairs'
    if os.environ.get('MOCK_TIME_FITS'):
        start = time.monotonic_ns()
        time.sleep(.1)
        end = time.monotonic_ns()
        with (base/'fit_times.log').open('a') as log:
            print(start, end, file=log)
elif name == 'root.exe' and 'calc_and_plot_syserr.cpp(-1)' in args:
    if failure == 'drho_final': sys.exit(1)
    (base/'syserr_results.root').write_text('final')
elif name == 'compare_methods.exe':
    assert Path(args[args.index('--drho')+1]) == base/'syserr_results.root'
    assert Path(args[args.index('--fft')+1]) == base/'FFTmethod/results/syserr_results_FFT.root'
    assert args[args.index('--energies')+1] == os.environ['MOCK_EXPECTED_ENERGIES']
    assert (base/'syserr_results.root').read_text() == 'final'
    assert (base/'FFTmethod/results/syserr_results_FFT.root').read_text() == 'final', 'comparison started before final plotting finished'
    if failure == 'comparison': sys.exit(1)
    (base/'FFTmethod/results/comparison_Drho_FFT.root').write_text('comparison')
    (base/'FFTmethod/results/comparison_Drho_FFT.csv').write_text('comparison table')
    (base/'figs/comparison/Drho_FFT/preview.pdf').write_text('figure')
'''


def stem(energy):
    return 'UrQMD_3d_source_0-10cent_all_' + energy


def setup_pairs(base, old_suffix='', folder='drho_analyze_urqmd', selected=energies):
    (base/folder).mkdir(exist_ok=True)
    for energy in selected:
        for suffix in cut_suffixes:
            (base/folder/(stem(energy)+suffix+old_suffix+'.root')).write_text('pairs')


def setup_cq(base):
    (base/'analysed').mkdir(exist_ok=True)
    for energy in energies:
        for suffix in cut_suffixes:
            (base/'analysed'/(stem(energy)+suffix+'_Cq_FFT.root')).write_text('cq')
        for suffix in grid_suffixes[1:]:
            (base/'analysed'/(stem(energy)+'_Cq'+suffix+'_FFT.root')).write_text('cq')


def setup_fits(base):
    (base/'analysed').mkdir(exist_ok=True)
    for energy in energies:
        for tag in fit_tags:
            (base/'analysed'/(stem(energy)+tag+'_FFT.root')).write_text('fit')


def setup_final_outputs(base, drho=True, fft=True):
    if drho: (base/'syserr_results.root').write_text('final')
    if fft:
        (base/'FFTmethod/results').mkdir(parents=True, exist_ok=True)
        (base/'FFTmethod/results/syserr_results_FFT.root').write_text('final')


def run_case(label, settings=None, setup=None, fail='', expected=0, requested=energies, expected_energies=None,
             max_jobs=2, time_fits=False):
    base = Path(tempfile.mkdtemp(prefix='fft_batch_'+label+'_', dir='/tmp'))
    for folder in ['bin','drho_analyze_urqmd','FFTmethod','levyfit/exe','shellscripts']:
        (base/folder).mkdir(parents=True, exist_ok=True)
    for name in ['header_for_all_emissionsource.h','shellscripts/urqmd_energies.sh']:
        shutil.copyfile(repo/name,base/name)
    for executable in ['bin/make','bin/sleep','bin/root.exe','drho_analyze_urqmd/pairsource_urqmd.exe',
                       'drho_analyze_urqmd/converter_f19.exe','FFTmethod/transform_fft.exe','FFTmethod/CqFit.exe',
                       'FFTmethod/calc_and_plot_syserr_FFT.exe','FFTmethod/compare_methods.exe','levyfit/exe/EbE_or_Eavg_1d3d_fit.exe']:
        path = base/executable
        path.write_text(stub)
        path.chmod(0o755)
    assert not (base/'figs').exists()
    (base/'rhofitmax_vs_kt_snn.py').write_text('pass\n')
    config = dict(FFTmethod='true',do_conversion='false',do_analysis='true',do_transform='true',do_fitting='true',
                  FFT_systematics='true',do_final_plots='true',do_comparison='true',FFT_qlcms_cuts='(0 1 2)')
    config.update(settings or {})
    script = script_source
    for key,value in config.items():
        script,count = re.subn('^'+key+'=.*$',key+'='+value,script,flags=re.M)
        assert count == 1, key
    (base/'do_all_urqmd.sh').write_text(script)
    for energy in (expected_energies or requested):
        (base/'drho_analyze_urqmd'/('AuAu_'+energy+'_tree.root')).write_text('particles')
    if setup: setup(base)
    env = dict(os.environ,MOCK_BASE=str(base),MOCK_FAIL=fail,MOCK_EXPECTED_ENERGIES=','.join(expected_energies or requested))
    if time_fits: env['MOCK_TIME_FITS'] = '1'
    env['PATH'] = str(base/'bin')+':'+env['PATH']
    result = subprocess.run(['bash',str(base/'do_all_urqmd.sh'),str(max_jobs),*requested],cwd='/tmp',env=env,capture_output=True,text=True,timeout=60)
    (base/'run.log').write_text(result.stdout+result.stderr)
    assert result.returncode == expected, (label,result.returncode,result.stdout,result.stderr,str(base))
    calls = [json.loads(line) for line in (base/'calls.log').read_text().splitlines()] if (base/'calls.log').exists() else []
    if config['FFTmethod'] == 'true':
        assert not any(name in ['root.exe','EbE_or_Eavg_1d3d_fit.exe'] for name,args in calls)
    print('PASS batch',label)
    return base,calls


base,calls = run_case('fresh checkout with spaces',{'do_conversion':'true'})
assert sum(name=='pairsource_urqmd.exe' for name,args in calls) == 6
assert all((base/'analysed'/(stem(e)+s+'.root')).read_text()=='pairs' for e in energies for s in cut_suffixes)
assert all(not (base/'analysed'/(stem(e)+s+'_FFT.root')).exists() for e in energies for s in cut_suffixes)
assert sum(name=='transform_fft.exe' for name,args in calls) == 10
assert sum(name=='CqFit.exe' for name,args in calls) == 14
assert sum(name=='calc_and_plot_syserr_FFT.exe' for name,args in calls) == 1
assert not any(name=='compare_methods.exe' for name,args in calls)
assert 'Skipping method comparison' in (base/'run.log').read_text()

base,calls = run_case('replace_existing',setup=lambda base:(setup_pairs(base),setup_cq(base),setup_fits(base)))
assert sum(name=='pairsource_urqmd.exe' for name,args in calls) == 6
base,calls = run_case('fit_only',{'do_analysis':'false','do_transform':'false'},setup=setup_cq)
assert not any(name in ['pairsource_urqmd.exe','transform_fft.exe'] for name,args in calls)
base,calls = run_case('final_only',{'do_analysis':'false','do_transform':'false','do_fitting':'false'},setup=setup_fits)
assert not any(name in ['pairsource_urqmd.exe','transform_fft.exe','CqFit.exe'] for name,args in calls)
base,calls = run_case('baseline_only',{'FFT_systematics':'false','FFT_qlcms_cuts':'(0)'})
assert sum(name=='CqFit.exe' for name,args in calls) == 2
assert not any(name=='calc_and_plot_syserr_FFT.exe' for name,args in calls)
base,calls = run_case('transform_only',{'do_analysis':'false','do_fitting':'false','do_final_plots':'false'},setup=setup_pairs)
assert sum(name=='transform_fft.exe' for name,args in calls) == 10
assert not any(name in ['CqFit.exe','calc_and_plot_syserr_FFT.exe'] for name,args in calls)
base,calls = run_case('old_signed_names',{'do_analysis':'false','do_fitting':'false','do_final_plots':'false'},
                      setup=lambda base:setup_pairs(base,'_FFT'))
assert sum(name=='transform_fft.exe' for name,args in calls) == 10
base,calls = run_case('invalid_fit_continues',setup=lambda base:setup_final_outputs(base,fft=False),fail='invalid_fit',expected=2)
assert sum(name=='CqFit.exe' for name,args in calls) == 14
assert any(name=='calc_and_plot_syserr_FFT.exe' for name,args in calls)
assert any(name=='compare_methods.exe' for name,args in calls)
for failure in ['analysis','transform','fit','final','final_crash']:
    base,calls = run_case('failure_'+failure,setup=setup_final_outputs,fail=failure,expected=1)
    if failure not in ['final','final_crash']: assert not any(name=='calc_and_plot_syserr_FFT.exe' for name,args in calls)
    assert not any(name=='compare_methods.exe' for name,args in calls)
base,calls = run_case('incomplete_systematics',fail='partial_final',expected=2)
base,calls = run_case('legacy',{'FFTmethod':'false','do_fitting':'false'})
assert not any(name in ['transform_fft.exe','CqFit.exe','calc_and_plot_syserr_FFT.exe'] for name,args in calls)
assert all((base/'analysed'/(stem(e)+s+'.root')).read_text()=='pairs' for e in energies for s in cut_suffixes)
base,calls = run_case('reject_stale_direct_input',{'FFTmethod':'false','do_analysis':'false'},fail='drho_fit',expected=1)
assert not any(name in ['root.exe','compare_methods.exe'] for name,args in calls)
base,calls = run_case('reuse_shared_direct_input',{'FFTmethod':'false','do_analysis':'false'},
                      setup=lambda base:setup_pairs(base,folder='analysed'))
assert any(name=='EbE_or_Eavg_1d3d_fit.exe' for name,args in calls)
assert not any(name=='pairsource_urqmd.exe' for name,args in calls)
boundary = ['7p2','7p7']
def setup_boundary(base):
    setup_pairs(base,folder='analysed',selected=boundary)
    folder = base/'figs/fitting/lcms/AVG10'
    folder.mkdir(parents=True)
    for energy in ['7p2','27']:
        (folder/f'UrQMD_onedsource_cent0-10_{energy}_ifile1_test.pdf').touch()

base,calls = run_case('direct_event_counts',{'FFTmethod':'false','do_analysis':'false'},
                      setup=setup_boundary,requested=boundary)
fits = [args for name,args in calls if name=='EbE_or_Eavg_1d3d_fit.exe']
assert {(a[1],a[3]) for a in fits} == {('7p2','100000'),('7p7','10000')}
assert {a[1] for a in fits if a[4]=='100000'} == {'7p2'}
assert (base/'figs/fitting/lcms/AVG10/UrQMD_onedsource_cent0-10_27_ifile1_test.pdf').exists()
assert not (base/'figs/fitting/lcms/AVG10/UrQMD_onedsource_cent0-10_7p2_ifile1_test.pdf').exists()

base,calls = run_case('comparison_after_fft',setup=lambda base:setup_final_outputs(base,fft=False))
names = [name for name,args in calls]
assert names.index('calc_and_plot_syserr_FFT.exe') < names.index('compare_methods.exe')
assert (base/'FFTmethod/results/comparison_Drho_FFT.root').is_file()
assert (base/'FFTmethod/results/comparison_Drho_FFT.csv').is_file()
assert (base/'figs/comparison/Drho_FFT/preview.pdf').is_file()
assert (base/'logfiles/comparison_Drho_FFT.log').is_file()
base,calls = run_case('comparison_after_drho',{'FFTmethod':'false','do_fitting':'false'},
                      setup=lambda base:setup_final_outputs(base,drho=False))
assert any(name=='compare_methods.exe' for name,args in calls)
assert [name for name,args in calls][-1] == 'compare_methods.exe'

comparison_only = dict(do_analysis='false',do_conversion='false',do_transform='false',do_fitting='false',do_final_plots='false')
all_energies = '3p0 3p2 3p5 3p9 4p2 4p5 5p2 6p2 7p2 7p7 9p2 11p5 14p5 19p6 27'.split()
base,calls = run_case('all_energies_by_default',comparison_only,setup=setup_final_outputs,requested=[],expected_energies=all_energies)
assert any(name=='compare_methods.exe' for name,args in calls)
missing = ['4p2','5p2','6p2','7p2']
for limit in [1,2]:
    base,calls = run_case('direct_limit_'+str(limit), {'FFTmethod':'false','do_analysis':'false'},
                          setup=lambda base:setup_pairs(base,folder='analysed',selected=missing),
                          requested=missing,max_jobs=limit,time_fits=True)
    intervals = [tuple(map(int, line.split())) for line in (base/'fit_times.log').read_text().splitlines()]
    assert len(intervals) == 19 * len(missing)  # 13 event averages and 6 systematic fits per energy
    events = [(start, 1) for start,end in intervals] + [(end, -1) for start,end in intervals]
    active = peak = 0
    for _, change in sorted(events):
        active += change
        peak = max(peak, active)
    assert peak == limit, (limit, peak)
    print(f'{len(intervals)} direct fits, MAXJOBS={limit}, peak concurrent fits={peak}')
base,calls = run_case('four_energy_recovery',{'do_fitting':'false','do_final_plots':'false','do_comparison':'false'},requested=missing)
assert {(args[0],args[1]) for name,args in calls if name=='pairsource_urqmd.exe'} == {(e,str(c)) for e in missing for c in range(3)}
assert sum(name=='transform_fft.exe' for name,args in calls) == 5*len(missing)
for invalid in [['5p2','5p2'],['unknown']]:
    base,calls = run_case('bad_energy',comparison_only,requested=invalid,expected=1)
    assert not calls
base,calls = run_case('comparison_only',comparison_only,setup=setup_final_outputs)
assert [name for name,args in calls] == ['make','compare_methods.exe']
assert 'compare_methods.exe' in calls[0][1]
base,calls = run_case('comparison_disabled',dict(comparison_only,do_comparison='false'),setup=setup_final_outputs)
assert not any(name=='compare_methods.exe' for name,args in calls)
base,calls = run_case('comparison_missing_fft',comparison_only,setup=lambda base:setup_final_outputs(base,fft=False))
assert not any(name=='compare_methods.exe' for name,args in calls)
assert 'Skipping method comparison' in (base/'run.log').read_text()
base,calls = run_case('comparison_empty_input',comparison_only,
                      setup=lambda base:(setup_final_outputs(base),(base/'syserr_results.root').write_text('')))
assert not any(name=='compare_methods.exe' for name,args in calls)
for failure in ['comparison','comparison_build']:
    base,calls = run_case('failure_'+failure,comparison_only,setup=setup_final_outputs,fail=failure,expected=1)
    assert (base/'syserr_results.root').read_text() == 'final'
    assert (base/'FFTmethod/results/syserr_results_FFT.root').read_text() == 'final'
base,calls = run_case('failure_drho_final',{'FFTmethod':'false','do_fitting':'false'},setup=setup_final_outputs,fail='drho_final',expected=1)
assert not any(name=='compare_methods.exe' for name,args in calls)
print('All batch checks passed without real event files or production executables.')
