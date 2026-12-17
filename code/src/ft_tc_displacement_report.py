"""Audit and tabulate the near-threshold local branch reoptimization."""
import argparse
import csv
import json
from pathlib import Path
from ft_tc_main_slice import sha256, write_json
from ft_tc_main_slice_report import verify_provenance


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run-dir',type=Path,required=True)
    args=parser.parse_args()
    root=Path(__file__).resolve().parents[2]
    run=args.run_dir
    status=json.loads((run/'status.json').read_text())
    if status['status']!='complete':
        raise RuntimeError('Incomplete run')
    summary=json.loads((run/'summary.json').read_text())
    if summary['provenance']!=status['provenance']:
        raise RuntimeError('Inconsistent provenance')
    audit=verify_provenance(status['provenance'],root,'ft-tc-displacement-refine.json')
    audit['files_sha256']={p.name:sha256(p) for p in sorted(run.glob('*.json'))}
    audit['report_script_sha256']=sha256(__file__)
    write_json(run.parent/'audit.json',audit)
    old=root/'results/runs/2026-12-17-ft-tc-main-slice/equilibrium.csv'
    old_rows=list(csv.DictReader(old.open()))
    old10=next(r for r in old_rows if r['T']=='0.265' and r['N']=='10' and r['offset']=='5e-06')
    rows=[{'method':'N10_previous','phi':float(old10['phi_best']),'D':float(old10['D_min']),
           'phi_grid_drift':None,'normal_offset_from_exact':None}]
    rows.extend({k:r[k] for k in rows[0]} for r in summary['rows'])
    with (run.parent/'comparison.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    write_json(run.parent/'diagnostics.json',{
        'old_input_sha256':sha256(old),
        'N14_minus_N12_phi':rows[2]['phi']-rows[1]['phi'],
        'NLCE_minus_N14_phi':rows[3]['phi']-rows[2]['phi'],
        'NLCE_N14_relative_phi_difference':abs(rows[3]['phi']-rows[2]['phi'])/abs(rows[3]['phi']),
        'transfer_D':summary['transfer']['D_extrapolated'],
        'scope':'Empirical convergence comparison; not a strict error bound or global reoptimization'})
    print(json.dumps(rows,indent=2))


if __name__=='__main__':
    main()
