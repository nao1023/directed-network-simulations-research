"""Resolve all wide onset brackets found by final verification, without outcome selection."""
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
import importlib.util
import json
import shutil
import numpy as np
import pandas as pd
import phase_plane_study as study
from phase_plane_study import OUT,KEYS,point,simulate,boundaries,write,now,sha


def select(d,step):
    """Select by gap width only, sharing new coordinates across both diseases."""
    grouping=[k for k in KEYS if k not in ['model','P']]
    rows=[]
    for key,group in d.groupby(grouping):
        settings=dict(zip(grouping,key));grid=set()
        for model,q in group.groupby('model'):
            q=q.sort_values('P')
            for metric,level in [('meanRinf',.01),('major5',.1)]:
                value,lo,hi,_=study.crossing(q.P,q[metric],level)
                if not np.isfinite(value) or hi-lo<=step+.00001:continue
                start=int(np.floor(lo/step))+1;end=int(np.ceil(hi/step))
                grid.update(round(i*step,6) for i in range(start,end) if lo+1e-6<i*step<hi-1e-6)
        old=set(group.P.round(6));grid-=old
        for p in sorted(grid):
            for j in range(3):
                for model in ['SIR','SPIR']:
                    rows.append(point(int(settings['N']),settings['graph'],j,settings['phi'],p,settings['policy'],model,
                                      int(settings['lambdaRatio']),int(settings['muRatio']),int(settings['initial']),80,settings['rule']))
    return pd.DataFrame(rows)


def main():
    write('gap_refinement_prediction.json',dict(recorded_at=now(),
          trigger='Final verification found onset brackets wider than .01 for sizes/rules. Resolve all such gaps, not just favorable comparisons.',
          stages='First bridge gaps wider than .05 at .05 lattice; verify; then refine all remaining gaps wider than .01 at .01 lattice; verify.',
          selection='all graphs, phi, N, initial counts, rules; both mean1% and Pr(size5%)=10%; same added coordinates for both diseases',
          repeats='80/graph; same deterministic seed scheme; exact reruns are not pooled',
          hypotheses='No SIR/SPIR ordering imposed. Shifted finite-size or old-rule boundaries may fall outside originally selected windows.',
          invariant='New results must satisfy all original checks; new brackets must be <=.01 if measured crossing exists'))
    write('FINALIZATION_IN_PROGRESS.json',dict(time=now(),activity='resolve wide measured brackets'))
    shutil.copy2(__file__,OUT/'source_snapshot_gap_refinement.py')
    for base in ['sizes','rules']:
        d=pd.read_csv(OUT/f'{base}_aggregate.csv')
        for label,step in [('bridge',.05),('fine',.01)]:
            plan=select(d,step)
            if len(plan):
                extra=simulate(f'{base}_{label}',plan)
                assert not set(map(tuple,d[KEYS].to_numpy()))&set(map(tuple,extra[KEYS].to_numpy()))
                d=pd.concat([d,extra],ignore_index=True)
            d.to_csv(OUT/f'{base}_complete_aggregate.csv',index=False)
            b=boundaries(base+'_complete',d)
        check=b[b.definition.isin(['mean1%','Pr(size5%)=10%'])]
        finite=check.estimate.notna()
        assert ((check.loc[finite,'bracketHigh']-check.loc[finite,'bracketLow'])<=.010001).all()
        write(base+'_RESOLVED.json',dict(time=now(),all_measured_onset_brackets_at_most=.01,
               censored_curves=int((~finite).sum()),source='original aggregate plus bridge/fine measured cells; no duplicated coordinates'))
    # Preserve the report made before this last verification-driven refinement.
    old=OUT/'P_phi_SIR_SPIR_report_ja.pdf'
    archive=OUT/'report_before_gap_refinement.pdf'
    if not archive.exists():shutil.copy2(old,archive)
    script=ROOT/'notebooks/phase_plane_report.py';code=script.read_text()
    code=code.replace("OUT/'sizes_aggregate.csv'","OUT/'sizes_complete_aggregate.csv'")
    code=code.replace("OUT/'rules_aggregate.csv'","OUT/'rules_complete_aggregate.csv'")
    code=code.replace('粗い推定から事前規則で選んだPを測定。','初回選択後、広いbracketを一律に追加測定してP=.01幅へ解像。')
    code=code.replace('点間の線は境界の補間。bracket幅が広い箇所や未到達は、閾値の位置が未解像／未確定。','点間の線はP=.01幅の実測bracket内の補間。未到達は未確定として空白。')
    code=code.replace('bracket幅が広い場合は解像度不足として示す。','全ての測定上のcrossingをP=.01幅で挟んだ。')
    code=code.replace('サイズ確認でbracketが広い場合、そこは解像度不足として残す。未到達を0や1へ置換しない。','サイズ・規則比較もcrossingをP=.01幅へ追加測定。未到達を0や1へ置換しない。')
    render=OUT/'report_source_final.py';render.write_text(code)
    module=importlib.util.module_from_spec(importlib.util.spec_from_loader('resolved_report',loader=None))
    module.__file__=str(script)
    exec(compile(code,str(render),'exec'),module.__dict__)
    module.report('maps',pd.read_csv(OUT/'maps_aggregate.csv'),final=True)
    write('gap_refinement_COMPLETE.json',dict(time=now(),render_source_sha256=sha(render),
       original_report_source_sha256=sha(script),source_code_epidemic_unchanged=True,all_crossings_refined_to=.01,
       stages=[p.name for p in OUT.glob('*_bridge_VERIFIED.json')]+[p.name for p in OUT.glob('*_fine_VERIFIED.json')]))
    study.status('complete',pdf=str(OUT/'P_phi_SIR_SPIR_report_ja.pdf'),gap_refinement_complete=True)


if __name__=='__main__':
    try:main()
    except BaseException as error:
        import traceback
        (OUT/'GAP_ERROR.txt').write_text(traceback.format_exc());study.status('failed_gap_refinement',error=str(error));raise
