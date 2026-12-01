"""Prepare and report a matched-P, observer-free extension of the audited study."""
import argparse
import gzip
import hashlib
import json
import shutil
import struct
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from audited_observer_study import MODELS, point

ROOT = Path(__file__).resolve().parents[1]
PARENT = ROOT / 'out/audited_observer_er_ba_n100000'
OUT = PARENT / 'phi0'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')


def prepare():
    OUT.mkdir(exist_ok=True)
    if list(OUT.glob('points_r1000/*.csv.gz')):
        raise RuntimeError('Production data already exist; retain the original predictions and provenance.')
    (OUT / 'networks').mkdir(exist_ok=True)
    original = json.loads((PARENT / 'network_sha256.json').read_text())
    audit_rows = []
    for net in ['ER', 'BA']:
        source = PARENT / f'networks/{net}.bin'
        assert digest(source) == original[f'{net}.bin']
        target = OUT / f'networks/{net}.bin'
        shutil.copy2(source, target)
        with target.open('rb') as stream:
            n, m = struct.unpack('>ii', stream.read(8))
            edges = np.frombuffer(stream.read(), dtype='>i4').reshape(-1, 2)
        assert n == 100000 and len(edges) == m
        assert (edges[:, 0] < edges[:, 1]).all() and edges.min() >= 0 and edges.max() < n
        assert len(np.unique(edges[:, 0].astype('int64') * n + edges[:, 1])) == m
        degree = np.bincount(edges.ravel(), minlength=n)
        parent = np.arange(n)
        sizes = np.ones(n, dtype='int64')
        def find(u):
            while u != parent[u]:
                parent[u] = parent[parent[u]]
                u = parent[u]
            return u
        for u, v in edges:
            a, b = find(int(u)), find(int(v))
            if a == b:
                continue
            if sizes[a] < sizes[b]:
                a, b = b, a
            parent[b] = a
            sizes[a] += sizes[b]
        component_sizes = sizes[parent == np.arange(n)]
        row = dict(networkType=net, N=n, edges=m, meanDegree=degree.mean(),
                   giantSize=int(component_sizes.max()), giantFraction=component_sizes.max()/n,
                   components=len(component_sizes), isolates=int((degree == 0).sum()), maxDegree=int(degree.max()))
        previous = pd.read_csv(PARENT / 'network_audit.csv').set_index('networkType').loc[net]
        for key in ['N', 'edges', 'meanDegree', 'giantSize', 'giantFraction', 'components', 'isolates', 'maxDegree']:
            assert np.isclose(row[key], previous[key]), (net, key)
        assert abs(row['meanDegree'] - 4) < .03
        audit_rows.append(row)
        print('PREFLIGHT', row, flush=True)
    pd.DataFrame(audit_rows).to_csv(OUT / 'network_audit.csv', index=False)
    write_json(OUT / 'network_sha256.json', original)
    rows = [point(net, 0, 'P', p, model, mu1, mu2)
            for net in ['ER', 'BA'] for model, mu1, mu2 in MODELS for p in np.arange(19)/20]
    pd.DataFrame(rows).to_csv(OUT / 'plan_phi0.csv', index=False)
    smoke = [point(net, 0, 'P', p, model, mu1, mu2)
             for net in ['ER', 'BA'] for p in [0, .3, .7, .9] for model, mu1, mu2 in MODELS]
    pd.DataFrame(smoke).to_csv(OUT / 'plan_smoke.csv', index=False)
    write_json(OUT / 'predictions.json', {
        'recorded_at': datetime.now().astimezone().isoformat(),
        'settings': {'N': 100000, 'runs_per_point': 1000, 'phi': 0, 'P': '0..0.90 step 0.05',
                     'graphs': 'same fixed audited ER/BA graphs as phi=0.1/0.3/0.5',
                     'initial': 'one uniformly selected node; I for SIR, P for SPIR',
                     'rates': 'SIR mu=1; SPIR (mu1,mu2)=(0.5,1.5),(1,1); lambda1=lambda2 inverted at each P',
                     'events': 'exact Gillespie, P and I infectious; onset/recovery exponential; no observers or quarantine',
                     'average': 'all 1000 runs, including early extinctions; Rinf=ever infected/N'},
        'invariants': ['P=0 gives exactly one final case', 'no observer infections, activations, or quarantine',
                       'observer fractions have zero denominator and remain NaN', 'all final cases within their seed component'],
        'hypotheses': [
            'ER growth occurs near the locally tree-like branching criterion P=1/mean degree, approximately 0.25; finite-size operational onset differs.',
            'BA starts growing at a lower P than ER because its degree distribution has a larger excess degree.',
            'Equal single-edge P does not make independent outgoing edges: each source shares its random infectious lifetime.',
            'SPIR has a less variable infectivity distribution at matched P; its major-outbreak probability and unconditional mean Rinf may exceed SIR, especially at intermediate P.',
            'Conditional large-outbreak size should be closer across models than the unconditional mean at intermediate P; exact equality is not imposed.'
        ],
        'no_numerical_onset_claim': 'Only full-range plots requested in this extension; no refined numerical onset estimates are reported.'
    })
    (OUT / 'CODE_AUDIT.md').write_text('''# Φ=0 extension: review before production\n\n- The old runner hardcoded Φ=0.1,0.3,0.5 and would silently omit Φ=0. It now uses the distinct observer fractions specified by the plan and rejects invalid networks, axes, probabilities and fractions.\n- Epidemic transition code is unchanged. ObserverSampler.sample(0) creates an all-false array. SIR starts with I and SPIR with P; λ1=λ2, P→I rate μ1 and I→R rate μ2. The Gillespie event order applies onset/detection before selecting the next stochastic event. No detection/quarantine occurs without observers.\n- Simulation diagnostics consume no random numbers. A new deterministic test compares instrumented Φ=0 epidemics with the ordinary simulator across both models and multiple rates/seeds.\n- An independent 3-node star calculation checks the probability of no transmissions from a hub: E[exp(-2λL)], with exponential or two-stage infectious duration L. This also illustrates why equal one-edge P does not imply equal joint edge transmission. Existing independent 4-node CTMC tests remain enabled.\n- A runner integration test checks Φ=0 rows, exact P=0 final counts, undefined observer denominators, and raw-cache resume.\n- Before epidemic runs, Python independently rereads the actual persisted edge lists, checks simplicity, actual degrees and all component sizes, and verifies hashes against the original study. The Java runner also validates each loaded graph.\n- All 1000 runs enter the mean; neither large outbreaks alone nor interpolated points are substituted. Numerical onset estimation is not part of this added figure.\n''')
    paths = sorted((ROOT / 'app/src/main/java/observermodel/spir').rglob('*.java'))
    paths += [ROOT / 'app/src/main/java/observermodel/experiment/SeedDerivation.java',
              ROOT / 'app/src/test/java/observermodel/spir/experiment/AuditedObserverStudyMainTest.java',
              Path(__file__).resolve(), ROOT / 'notebooks/audited_observer_study.py']
    snapshot = OUT / 'source_snapshot'
    snapshot.mkdir(exist_ok=True)
    manifest = {}
    for path in paths:
        relative = path.relative_to(ROOT)
        target = snapshot / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, target)
        manifest[str(relative)] = digest(path)
    write_json(snapshot / 'manifest.json', manifest)
    write_json(OUT / 'RUN_STATUS.json', {'stage': 'prepared', 'conditions': len(rows), 'runs_per_point': 1000})
    print(f'{len(rows)} production conditions x 1000 runs; {len(smoke)} smoke conditions x 20 runs')


def validate(runs=1000, smoke=False):
    plan = pd.read_csv(OUT / ('plan_smoke.csv' if smoke else 'plan_phi0.csv'))
    summary = pd.read_csv(OUT / f'summary_{"plan_smoke" if smoke else "plan_phi0"}_r{runs}.csv')
    assert set(plan.id) == set(summary.id) and len(plan) == len(summary)
    assert summary.N.eq(100000).all() and summary.runs.eq(runs).all()
    assert summary.phi.eq(0).all() and summary.observerCount.eq(0).all()
    assert np.allclose(summary.P, summary.value, atol=1e-10)
    assert summary.loc[summary.model.eq('SIR'), 'mu2'].eq(1).all()
    for column in ['sumInfectedObservers','sumCategory1','sumCategory2','sumCategory3','sumPreDetection','sumPostDetection','sumPostOnly']:
        assert summary[column].eq(0).all()
    assert summary[['infectedObserverFraction','category1AllObservers','category2AllObservers','category3AllObservers',
                    'category1GivenInfected','category2GivenInfected','category3GivenInfected']].isna().all().all()
    audits = pd.read_csv(OUT / 'network_audit.csv').set_index('networkType')
    for row in summary.itertuples():
        with gzip.open(OUT / f'points_r{runs}/{row.id}.csv.gz', 'rt') as stream:
            raw = pd.read_csv(stream)
        assert len(raw) == runs and np.array_equal(raw.run, np.arange(runs))
        assert raw.randomSeed.nunique() == runs
        assert raw.initialSeed.between(0, 99999).all()
        assert raw.recoveredCount.between(1, audits.loc[row.networkType, 'giantSize']).all()
        assert raw.iloc[:, 4:].eq(0).all().all()
        assert np.isclose(raw.recoveredCount.mean()/row.N, row.meanRinf, atol=1e-12)
        assert raw.recoveredCount.ge(1000).sum() == row.majorRuns
        if row.value == 0:
            assert raw.recoveredCount.eq(1).all()
        if row.model == 'SIR':
            p = row.lambda1 / (row.lambda1 + 1)
        else:
            p = 1 - row.mu1/(row.lambda1+row.mu1)*row.mu2/(row.lambda2+row.mu2)
        assert abs(p-row.value) < 1e-10
    manifest = json.loads((OUT / 'source_snapshot/manifest.json').read_text())
    for path, expected in manifest.items():
        assert digest(ROOT/path) == expected, path
    for name, expected in json.loads((OUT/'network_sha256.json').read_text()).items():
        assert digest(OUT/'networks'/name) == expected
    return summary


def pdf_pages(path):
    return int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',
        f'--permit-file-read={path}',f'-sPDFFile={path}', '-c',
        'PDFFile (r) file runpdfbegin pdfpagecount = quit'], text=True).strip())


def report():
    d = validate()
    d.to_csv(OUT/'results.csv', index=False)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.font_manager import fontManager, FontProperties
    font_path = '/System/Library/Fonts/Supplemental/Arial Unicode.ttf'
    fontManager.addfont(font_path)
    plt.rcParams.update({'font.family': FontProperties(fname=font_path).get_name(), 'font.size': 10})
    colors = ['black', '#e53935', '#1e64ef']
    labels = ['SIR: μ=1', 'SPIR: μ₁=0.5, μ₂=1.5', 'SPIR: μ₁=1, μ₂=1']
    fig, axes = plt.subplots(1,2,figsize=(11.7,5.8),sharey=True)
    for ax, net in zip(axes, ['ER','BA']):
        for (model,mu1,mu2),color,label in zip(MODELS,colors,labels):
            q = d[d.networkType.eq(net)&d.model.eq(model)&d.mu1.eq(mu1)].sort_values('value')
            ax.plot(q.value, q.meanRinf, color=color, ls='--' if model=='SIR' else '-',
                    marker='o', markersize=3, lw=1.6, label=label)
            ax.fill_between(q.value, q.ci95Lower, q.ci95Upper, color=color, alpha=.12)
        a = pd.read_csv(OUT/'network_audit.csv').set_index('networkType').loc[net]
        ax.set(title=f'{net}, Φ=0（observerなし）; 平均次数 {a.meanDegree:.5f}',
               xlabel='1辺あたり感染確率 P', xlim=(0,.9), ylim=(0,1))
        ax.grid(ls=':',alpha=.4)
        ax.legend(loc='upper left',fontsize=9,frameon=False)
    axes[0].set_ylabel('平均最終感染割合 R∞')
    fig.suptitle('ObserverなしのSIR / SPIR比較：同じPで比較',fontsize=16,y=.97)
    fig.text(.5,.025,'N=100,000・初期感染者1人・各点1,000回平均（早期終息を含む）／陰影：平均の95%区間',ha='center',fontsize=10)
    fig.subplots_adjust(left=.08,right=.98,bottom=.15,top=.82,wspace=.10)
    png=OUT/'phi0_P_Rinf.png'
    fig.savefig(png,dpi=220)
    pdf_path=OUT/'phi0_P_Rinf_ja.pdf'
    checks=[]
    table=[]
    for net in ['ER','BA']:
        for p in [.5,.7]:
            base=d[d.networkType.eq(net)&d.value.eq(p)&d.model.eq('SIR')].iloc[0]
            for model,mu1,mu2 in MODELS:
                row=d[d.networkType.eq(net)&d.value.eq(p)&d.model.eq(model)&d.mu1.eq(mu1)].iloc[0]
                table.append([net,f'{p:g}', 'SIR' if model=='SIR' else f'SPIR μ₁={mu1:g}',
                              f'{100*row.meanRinf:.2f}%',f'{100*row.majorOutbreakProbability:.1f}%',
                              f'{100*row.meanRinfGivenMajor:.2f}%'])
                if model!='SIR':
                    checks.append(dict(networkType=net,P=p,mu1=mu1,
                        deltaMeanRinf=float(row.meanRinf-base.meanRinf),
                        deltaMajorProbability=float(row.majorOutbreakProbability-base.majorOutbreakProbability),
                        deltaMeanGivenMajor=float(row.meanRinfGivenMajor-base.meanRinfGivenMajor),
                        predictedDirectionObserved=bool(row.meanRinf>=base.meanRinf)))
    with PdfPages(pdf_path) as pdf:
        pdf.savefig(fig)
        plt.close(fig)
        fig=plt.figure(figsize=(8.3,11.7))
        fig.text(.08,.94,'Φ=0の図の説明と予想との照合',fontsize=17)
        paragraphs=[
            '横軸Pはobserver介入がない場合の1辺あたり感染確率です。\nSIR：P=λ/(λ+1)。SPIR：P=1−[μ₁/(λ+μ₁)][μ₂/(λ+μ₂)]。\n各Pでλを逆算し、SPIR内はλ₁=λ₂です。P状態の記号とは区別します。',
            '縦軸は、最終的に感染した人数/Nを1,000試行で平均した値です。\n初期感染者は全nodeから一様に1人。SIRはI、SPIRはPで開始します。\n前回と同じ固定ER/BA graphを使い、observer・検知・隔離はありません。',
            '同じPでも、1人の感染期間を共有する複数の辺の感染は独立ではありません。\n感染期間の分布が異なると、大流行へ進む確率に差が生じます。\nそのためΦ=0でも、全試行平均の曲線が完全に重なる必要はありません。',
            '下表は全試行平均・大流行確率・大流行時の平均規模を分けた実測値です。\n「大流行」はR∞≥1%とした分類です。大流行時平均も全node数Nが分母です。\n条件付きの規模が近くても、大流行確率の差は全試行平均に反映されます。'
        ]
        y=.88
        for text in paragraphs:
            fig.text(.08,y,text,fontsize=10,va='top',linespacing=1.6)
            y-=.105
        ax=fig.add_axes([.06,.16,.88,.29]);ax.axis('off')
        t=ax.table(cellText=table,colLabels=['網','P','モデル','平均R∞','大流行確率','大流行時平均'],
                   cellLoc='center',loc='center',colWidths=[.08,.07,.25,.18,.2,.22])
        t.auto_set_font_size(False);t.set_fontsize(8);t.scale(1,1.65)
        for (r,c),cell in t.get_celld().items():
            cell.set_edgecolor('#aab6c7')
            if r==0:cell.set_facecolor('#e4eaf3')
        fig.text(.08,.09,'点はP=0〜0.90の0.05刻みの実測平均です。数値の臨界点は推定していません。\n95%区間は固定graphでの試行間変動を表し、graph間の変動を含みません。',fontsize=9,linespacing=1.6)
        fig.savefig(OUT/'phi0_explanation.png',dpi=150)
        pdf.savefig(fig);plt.close(fig)
    pd.DataFrame(checks).to_csv(OUT/'prediction_checks.csv',index=False)
    assert pdf_pages(pdf_path)==2
    target=PARENT/'audited_observer_report_ja.pdf'
    backup=PARENT/'audited_observer_report_ja_before_phi0.pdf'
    if not backup.exists():shutil.copy2(target,backup)
    original_pages=pdf_pages(backup)
    assert original_pages==31
    merged=PARENT/'audited_observer_report_ja_phi0.tmp.pdf'
    subprocess.run(['/usr/local/bin/gs','-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite',
                    '-dCompatibilityLevel=1.7','-dAutoRotatePages=/None',f'-sOutputFile={merged}',str(backup),str(pdf_path)],check=True)
    assert pdf_pages(merged)==33
    merged.replace(target)
    verification=dict(conditions=len(d),runs_per_point=1000,total_runs=int(d.runs.sum()),N=100000,
        phi=0,raw_verified=True,source_verified=True,graph_hashes_verified=True,zero_rate_verified=True,
        undefined_observer_fractions_verified=True,report_pages=2,combined_report_pages=33,
        prediction_comparisons=checks,mean_Rinf_exceeds_SIR_count=sum(x['predictedDirectionObserved'] for x in checks),
        pdf_sha256=digest(pdf_path),combined_pdf_sha256=digest(target))
    write_json(OUT/'verification.json',verification)
    write_json(OUT/'RUN_STATUS.json',{'stage':'complete','conditions':len(d),'runs_per_point':1000,'total_runs':int(d.runs.sum())})
    print(json.dumps(verification,ensure_ascii=False,indent=2))
    print(png);print(pdf_path);print(target)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('command',choices=['prepare','validate-smoke','report'])
    command=parser.parse_args().command
    if command=='prepare':prepare()
    elif command=='validate-smoke':
        data=validate(20,True)
        print(f'SMOKE VERIFIED: {len(data)} conditions x 20 runs')
    else:report()
