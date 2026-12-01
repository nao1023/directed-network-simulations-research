"""Separate N=2000, 20-replicate counterpart to the original first 97 pages."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import time
import traceback

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'out/include_trigger_small_n2000_r20_20261104'
ORIGINAL = ROOT / 'out/overnight_sir_spir_20261030/initial100'
N, RUNS, INITIAL = 2000, 20, 2
GRAPHS = ['ER4', 'SF4', 'ER8', 'SF8']
POLICIES = ['QUARANTINE', 'HALF_QUARANTINE', 'ADVICE']


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write(name, data):
    (OUT / name).write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n')


def status(stage, **kwargs):
    write('STATUS.json', dict(stage=stage, updated_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'), **kwargs))
    print(stage, kwargs, flush=True)


def run(args, name):
    with (OUT / name).open('a') as log:
        subprocess.run(list(map(str, args)), cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)


def verify(plan, runs):
    rows = pd.read_csv(OUT / f'summary_plan_{"smoke" if runs == 3 else "all"}_r{runs}.csv')
    assert set(rows.id) == set(plan.id) and len(rows) == len(plan)
    masks = {(g, phi): np.fromfile(OUT / f'observers/{g}_{round(phi*10)}.bin', dtype='u1')
             for g in GRAPHS for phi in [.1, .3, .5]}
    hashes = {}
    for row in rows.itertuples():
        path = OUT / f'points_r{runs}/{row.id}.csv.gz'
        raw = pd.read_csv(path, dtype={'initialNodes': str})
        assert len(raw) == runs and raw.run.tolist() == list(range(runs))
        assert raw.randomSeed.nunique() == runs
        assert row.N == N and row.initial == INITIAL and row.runs == runs
        assert (raw.recovered == INITIAL + raw.transmissions).all()
        assert raw.recovered.between(INITIAL, N).all()
        assert (raw.selfDetections == raw.infectedObservers).all()
        assert (raw.activated >= raw.infectedObservers).all()
        assert (raw.activated <= round(row.phi*N)).all()
        if row.policy == 'ADVICE':
            assert (raw.quarantined == raw.activated).all()
        else:
            assert raw.warned.eq(0).all()
        if row.model == 'SIR':
            assert raw.infectedObservers.eq(0).all()
        if row.P == 0:
            assert raw.recovered.eq(INITIAL).all()
        if row.phi == 0:
            assert raw[['infectedObservers', 'detections', 'quarantined', 'warned']].eq(0).all().all()
        else:
            assert abs(raw.infectedObservers.mean()/(row.phi*N)-row.infectedObserverFraction) < 1e-10
        p = row.lambda2/(row.lambda2+1) if row.model == 'SIR' else 1-row.mu1/(row.mu1+row.lambda1)*row.mu2/(row.mu2+row.lambda2)
        assert abs(p-row.P) < 1e-9
        if row.model == 'SPIR':
            assert abs(row.mu1/row.mu2-row.muRatio) < 1e-9
            if row.P:
                assert abs(row.lambda1/row.lambda2-row.lambdaRatio) < 1e-9
        values = raw.recovered.to_numpy()/N
        half = 1.96*values.std(ddof=1)/np.sqrt(runs)
        assert abs(values.mean()-row.meanRinf) < 1e-10
        assert abs(values.std(ddof=1)-row.sdRinf) < 1e-10
        assert abs(max(0, values.mean()-half)-row.ci95Lower) < 1e-10
        assert abs(min(1, values.mean()+half)-row.ci95Upper) < 1e-10
        labels = np.load(OUT / f'{row.graph}_components.npy')
        sizes = np.load(OUT / f'{row.graph}_sizes.npy')
        for sample in raw.itertuples():
            nodes = np.fromstring(sample.initialNodes, sep=';', dtype=int)
            assert len(nodes) == len(np.unique(nodes)) == INITIAL
            assert nodes.min() >= 0 and nodes.max() < N
            if row.phi:
                assert not masks[row.graph, row.phi][nodes].any()
            assert sample.recovered <= sizes[np.unique(labels[nodes])].sum()
        hashes[path.name] = sha(path)
    write(f'verification_r{runs}.json', dict(complete=True, conditions=len(rows), runs=runs,
          total_runs=len(rows)*runs, raw_verified=True, rates_verified=True, initial_nodes_verified=True))
    if runs == RUNS:
        rows.to_csv(OUT / 'results.csv', index=False)
        shutil.copy2(OUT / f'verification_r{runs}.json', OUT / 'verification.json')
        write('raw_sha256.json', hashes)
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    if (OUT/'results.csv').exists() and (OUT/'verification_r20.json').exists():
        assert json.loads((OUT/'verification_r20.json').read_text())['complete']
        render_report()
        return
    status('prepare')
    # Predictions and definitions are saved before even the smoke epidemics.
    write('predictions.json', dict(recorded_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'),
          N=N, runs=RUNS, initial=INITIAL, initial_fraction=INITIAL/N, master_seed=20261104,
          averaging='all trials including extinction, one fixed graph and observer mask per condition',
          process='SIR S-I-R; SPIR S-P-I-R; P and I transmit; exponential CTMC; deterministic interventions immediately after I appearance',
          intervention='include triggering I; self always isolated; self-onset and new neighboring I trigger repeatedly; monitoring persists after isolation/recovery',
          quarantine='independent of disease; P/I continue progressing and count in recovered; no transmission to/from quarantined nodes',
          policies=POLICIES, phi=[0,.1,.3,.5], P_grid='0..0.99 step 0.01',
          rates='SIR mu=1; SPIR lambda1:lambda2=1:1,2:1; mu1:mu2=1:1,2:1,3:1; mu1+mu2=2; invert to matched no-intervention edge probability P',
          seeds='uniform without replacement among non-observers; simultaneous; SIR I / SPIR P',
          invariants=['P=0 yields exactly two infections', 'SIR observers never infected',
                      'recovered=initial+transmissions', 'infected observers=self-onset detections',
                      'quarantined infections progress but never transmit', 'graph component bound'],
          hypotheses=['small samples have much larger uncertainty than full study',
                      'two seeds allow extinction; no guarantee of equality to initial100 results',
                      'finite SF cutoff differs; no infinite-size onset claim',
                      'no pre-imposed SIR/SPIR rank or policy rank'],
          denominators='Rinf: N; observer infection: total observers; no conditional observer categories reported; phi=0 undefined',
          onset='no numerical critical point estimated'))
    src = OUT / 'source_snapshot'
    src.mkdir(exist_ok=True)
    runner = (ROOT / 'notebooks/IncludeTriggerStudyMain.java').read_text()
    runner = runner.replace('IncludeTriggerStudyMain', 'SmallIncludeTriggerStudyMain').replace('100000', str(N))
    runner = runner.replace('MASTER=20261029', 'MASTER=20261104').replace('>.05)', '>.30)')
    (src / 'SmallIncludeTriggerStudyMain.java').write_text(runner)
    exporter = (ROOT / 'notebooks/ExportComparisonObservers.java').read_text().replace('100000', str(N)).replace('20261029', '20261104')
    (src / 'ExportComparisonObservers.java').write_text(exporter)
    kernel = ROOT / 'notebooks/IncludeTriggerSimulator.java'
    archived = ROOT / 'out/include_trigger_full_20261103/initial100/source_snapshot/notebooks/IncludeTriggerSimulator.java'
    assert sha(kernel) == sha(archived), 'Do not change the validated epidemic kernel'
    shutil.copy2(kernel, src / kernel.name)
    check = ROOT / 'notebooks/IncludeTriggerAllPoliciesCheck.java'
    shutil.copy2(check, src / check.name)
    shutil.copy2(__file__, src / Path(__file__).name)
    (OUT / 'CODE_AUDIT.md').write_text(
        '# Pre-production review\n\nUnchanged epidemic kernel hash matches the running audited study. '
        'Reviewed infection proposal thinning, immediate neighbor/self-I interventions, trigger inclusion, '
        'persistent monitoring, quarantine separate from disease, and non-observer simultaneous seeds. '
        'Runner changes only class name, N, independent master seed and finite-size ER degree tolerance (0.30). '
        'No model/rate/P-grid modifications. Existing independent four-node CTMC check for all policies is rerun before production. '
        'Smoke trials are separate. Network simplicity, actual degrees and giant component are checked before epidemics.\n')
    classes = OUT / 'classes'
    classes.mkdir(exist_ok=True)
    cp = str(classes) + ':' + str(ROOT / 'app/build/classes/java/main')
    run(['javac', '-cp', cp, '-d', classes, *src.glob('*.java')], 'compile.log')
    status('independent_CTMC_validation')
    run(['java', '-Xmx256m', '-cp', cp, 'observermodel.comparison.IncludeTriggerAllPoliciesCheck', OUT / 'independent_validation.csv'], 'validation.log')
    val = pd.read_csv(OUT / 'independent_validation.csv')
    assert len(val) == 12 and ((val.sampleMean-val.exactMean).abs() <= 6*val.SE+.01).all()
    write('source_sha256.json', {str(p.relative_to(OUT)):sha(p) for p in src.iterdir()})
    status('network_audit')
    run(['java', '-Xmx256m', '-cp', cp, 'observermodel.comparison.SmallIncludeTriggerStudyMain', f'--out={OUT}', '--stage=networks'], 'networks.log')
    run(['java', '-cp', cp, 'ExportComparisonObservers', OUT], 'observers.log')
    audits = pd.read_csv(OUT / 'network_audit.csv')
    audits['clustering'] = audits.clusteringSampleMean
    audits['clusteringExact'] = False
    for graph in GRAPHS:
        data = (OUT / f'networks/{graph}.bin').read_bytes()
        n, m = struct.unpack('>ii', data[:8])
        edges = np.frombuffer(data[8:], dtype='>i4').reshape(-1,2)
        assert n == N and len(edges) == m and (edges[:,0] < edges[:,1]).all()
        assert edges.min() >= 0 and edges.max() < N
        assert len(np.unique(edges[:,0].astype('int64')*N+edges[:,1])) == m
        degree = np.bincount(edges.ravel(), minlength=N)
        neighbors = [[] for _ in range(N)]
        for u,v in edges:
            neighbors[u].append(v); neighbors[v].append(u)
        labels = np.full(N,-1); sizes=[]
        for u in range(N):
            if labels[u] >= 0: continue
            queue=[u]; labels[u]=len(sizes)
            for v in queue:
                for w in neighbors[v]:
                    if labels[w]<0: labels[w]=len(sizes); queue.append(w)
            sizes.append(len(queue))
        row=audits.set_index('graph').loc[graph]
        assert abs(degree.mean()-row.meanDegree)<1e-10 and max(sizes)==row.giantSize
        assert abs(degree.mean()-int(graph[-1]))<.30
        for suffix, array in [('degree',degree),('components',labels),('sizes',np.array(sizes))]:
            np.save(OUT/f'{graph}_{suffix}.npy',array)
    audits.to_csv(OUT/'network_audit.csv',index=False)
    write('graph_sha256.json', {g:sha(OUT/f'networks/{g}.bin') for g in GRAPHS})
    rows=[]
    for g in GRAPHS:
        for phi, policy in [(0,'NONE')]+[(f,p) for p in POLICIES for f in [.1,.3,.5]]:
            for model,l,m in [('SIR',1,1)]+[('SPIR',l,m) for l in [1,2] for m in [1,2,3]]:
                for pi in range(100):
                    p=pi/100
                    ident=f'{g}_f{phi:.1f}_{policy}_{model}_l{l}_m{m}_P{p:.4f}'.replace('.','p')
                    rows.append(dict(graph=g,phi=phi,policy=policy,model=model,lambdaRatio=l,muRatio=m,P=p,id=ident))
    plan=pd.DataFrame(rows);assert len(plan)==28000
    plan.to_csv(OUT/'plan_all.csv',index=False)
    smoke=plan[plan.P.isin([0,.5,.99])]
    smoke.to_csv(OUT/'plan_smoke.csv',index=False)
    for name,runs in [('smoke',3),('all',RUNS)]:
        status(name, conditions=len(smoke if name=='smoke' else plan), runs_per_condition=runs)
        run(['java','-Xmx512m','-cp',cp,'observermodel.comparison.SmallIncludeTriggerStudyMain',
             f'--out={OUT}',f'--plan={OUT}/plan_{name}.csv',f'--runs={runs}',f'--initial={INITIAL}','--parallelism=2'],f'run_{name}.log')
        status(f'verify_{name}')
        verify(smoke if name=='smoke' else plan,runs)
    render_report()


def render_report():
    status('render_pdf')
    os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
    audits=pd.read_csv(OUT/'network_audit.csv')
    audits['maximumDegree']=audits.maxDegree
    audits.to_csv(OUT/'network_audit.csv',index=False)
    # Reuse the established report layout, adapting every size/repetition label.
    script=ROOT/'notebooks/full_include_trigger_comparison.py'
    code=script.read_text()
    code=code.replace('100,000','2,000').replace('100000','2000').replace('100回','20回').replace('len(d)*100','len(d)*20')
    code=code.replace('ER/SFは前回と同じ保存済みgraph。','ER/SFは小規模版で新たに生成・監査した固定graph。')
    code=code.replace('前回監査の10,000点標本','今回監査の10,000点標本')
    code=code.replace('初期1人では早期終息の差と','少数初期感染者では早期終息の差と')
    original_index=pd.read_csv(ORIGINAL/'page_index.csv')
    original_titles={t.replace('初期100人','初期2人') for t in original_index.title}
    code=code.replace('if q.ci95Upper.max()>.2:continue',
        "if f'拡大：{g} ／ Φ={phi:g} ／ {NAMES[policy]}' not in ORIGINAL_TITLES:continue")
    code=code.replace('全曲線の95%区間上端が0.2以下の条件を選択。','元の大規模PDFと同じ条件を拡大（小規模結果で選別しない）。')
    module=importlib.util.module_from_spec(importlib.util.spec_from_loader('small_report',loader=None))
    module.__file__=str(script);module.ORIGINAL_TITLES=original_titles
    exec(compile(code,str(script),'exec'),module.__dict__)
    module.status=lambda **kw: print(kw,flush=True)
    cfg=dict(initial=INITIAL,graphs=GRAPHS,note='')
    module.report(OUT,cfg,pd.read_csv(OUT/'results.csv'))
    index=pd.read_csv(OUT/'page_index.csv')
    assert list(index.title)==[t.replace('初期100人','初期2人') for t in original_index.title]
    import matplotlib.pyplot as plt
    fig=plt.figure(figsize=(11.7,8.3))
    fig.text(.06,.9,'小規模版：検知したIも対象に含めるSIR/SPIR比較',fontsize=20)
    fig.text(.06,.73,'N=2,000 ／ 各条件20回 ／ 初期感染者2人（0.1％）\n'
             'ER/SF・平均次数4/8・全3モデル・6率比・P=0〜0.99、0.01刻み。\n'
             '28,000条件、560,000試行。元の1〜97ページに対応する構成。',fontsize=13,linespacing=1.8)
    fig.text(.06,.47,'大規模版は別途継続中。このPDFは小規模条件で完走した独立の結果です。\n'
             'N・反復数・初期人数・生成graphとseedが異なります。\n'
             '初期感染者の人口比を維持し、他のモデル条件とP刻みは維持しました。\n'
             '20回平均の区間は粗く、有限サイズと早期終息の影響があります。\n'
             '大規模版の代用や無限サイズの転移点の証明にはしません。',fontsize=12,linespacing=1.8)
    fig.savefig(OUT/'front.pdf');plt.close(fig)
    target=OUT/'SIR_SPIR_include_trigger_small_97pages_ja.pdf'
    run([module.GS,'-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite',
         f'-sOutputFile={target}',OUT/'front.pdf',OUT/'report_ja.pdf'],'pdf.log')
    assert module.pdf_pages(target)==97
    index.assign(original_viewer_page=index.page+1,new_viewer_page=index.page+1).to_csv(OUT/'page_correspondence.csv',index=False)
    status('complete',pdf=str(target),pages=97,production_conditions=28000,production_runs=560000,
           smoke_runs=2520,independent_validation_runs=240000,pdf_sha256=sha(target))
    shutil.copy2(__file__,OUT/'report_source_final.py')


if __name__=='__main__':
    try:
        main()
    except BaseException as error:
        OUT.mkdir(exist_ok=True)
        (OUT/'ERROR.txt').write_text(traceback.format_exc())
        status('failed',error=str(error))
        raise
