"""Reoptimize a near-threshold branch using finite rings and infinite-chain NLCE."""
import argparse
import json
import os
from pathlib import Path
import platform
import time
from ft_tc_main_slice import sampled_minima, write_json, sha256


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config', type=Path, required=True)
    p.add_argument('--output-dir', type=Path, required=True)
    p.add_argument('--code-version', required=True)
    args = p.parse_args()
    c = json.loads(args.config.read_text())
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[key] = str(c['threads'])
    import numpy as np
    from ft_tc_translation_ed import free_energy
    from ft_tc_global_stationary import nlce_check, transfer_check
    from ft_tc_transfer import classical_chain
    out = args.output_dir
    if (out/'status.json').exists():
        raise FileExistsError('Use a new run directory')
    T, J, Delta, omega, g = (c[k] for k in ('T','J','Delta','omega','g'))
    files = ['ft_tc_displacement_refine.py','ft_tc_main_slice.py','ft_tc_translation_ed.py',
             'ft_tc_ed.py','ft_tc_global_stationary.py','ft_tc_normal_curvature.py',
             'ft_tc_thermal_threshold.py','ft_tc_nlce.py','ft_tc_transfer.py']
    meta = {'code_version': args.code_version, 'config_sha256': sha256(args.config),
            'source_sha256': {f:sha256(Path(__file__).parent/f) for f in files},
            'numpy':np.__version__, 'platform':platform.platform(), 'seed':None}
    status = {'status':'running','started_unix':time.time(),'provenance':meta}
    write_json(out/'config.json',c)
    write_json(out/'status.json',status)
    rows = []
    try:
        for method in [f'N{n}' for n in c['sizes']]+['NLCE']:
            cache = {}
            def f(h):
                if h not in cache:
                    if method == 'NLCE':
                        cache[h] = nlce_check(T,J,Delta,omega,h,c['nlce_orders'])['aitken']
                    else:
                        cache[h] = free_energy(T,J,Delta,h,int(method[1:]))
                    if len(cache)%10 == 0:
                        write_json(out/'progress.json',{'method':method,'evaluations':len(cache)})
                        print(method,len(cache),flush=True)
                return cache[h]
            # nlce_check's coupling formula requires h>0; its f output does not.
            if method == 'NLCE':
                from ft_tc_nlce import open_total_free_energy
                from ft_tc_thermal_threshold import aitken_last_three
                lengths=sorted(set(c['nlce_orders'])|{n-1 for n in c['nlce_orders']})
                zero={n:open_total_free_energy(T,J,Delta,0.,n) for n in lengths}
                cache[0.]=aitken_last_three([zero[n]-zero[n-1] for n in c['nlce_orders']])
                if cache[0.] is None:
                    raise RuntimeError('Unresolved NLCE zero-field extrapolation')
            f0=f(0.)
            def D(h):
                return omega*h*h/(16*g*g)+f(h)-f0
            scans=[]
            for count,tol in zip(c['grids'],c['h_tolerances']):
                scan=sampled_minima(D,np.linspace(*c['h_bracket'],count).tolist(),tol)
                if scan['best']['kind'] != 'interior':
                    raise RuntimeError('Minimum reached bracket edge; do not extend automatically')
                scan['best']['phi']=scan['best']['h']/(4*g)
                scans.append(scan)
            row={'method':method,'scans':scans,'f0':f0,
                 'normal_offset_from_exact':f0-classical_chain(T,J,Delta),
                 'samples':[{'h':h,'f':v} for h,v in sorted(cache.items())]}
            rows.append(row)
            write_json(out/(method+'.json'),row)
        h=rows[-1]['scans'][-1]['best']['h']
        transfer=transfer_check(T,J,Delta,omega,h,c['trotter_slices'])
        transfer['h_fixed_at_NLCE_optimum']=h
        transfer['D_extrapolated']={key:omega*h*h/16*(1/g**2-1/transfer[key]**2)
                                    for key in ('extrap_last3','extrap_last4')}
        write_json(out/'transfer.json',transfer)
        write_json(out/'summary.json',{'parameters':c,'provenance':meta,
            'rows':[{'method':r['method'],'h':r['scans'][-1]['best']['h'],
                     'phi':r['scans'][-1]['best']['phi'],'D':r['scans'][-1]['best']['value'],
                     'phi_grid_drift':abs(r['scans'][0]['best']['phi']-r['scans'][-1]['best']['phi']),
                     'normal_offset_from_exact':r['normal_offset_from_exact']} for r in rows],
            'transfer':transfer})
        status.update(status='complete',exit_code=0)
    except BaseException as exc:
        status.update(status='failed',exit_code=1,error=str(exc))
        raise
    finally:
        status['finished_unix']=time.time()
        write_json(out/'status.json',status)


if __name__ == '__main__':
    main()
