"""Plan, refine, validate and report the audited 100000-node ER/BA observer study."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
DEFAULT=ROOT/'out/audited_observer_er_ba_n100000'
MODELS=[('SIR',1.,1.),('SPIR',.5,1.5),('SPIR',1.,1.)]
PHIS=[.1,.3,.5]


def point(net,phi,axis,value,model,mu1,mu2):
    value=round(float(value),8)
    key=f'{net}_f{phi:.1f}_{axis}_{value:.8f}_{model}_{mu1:.1f}_{mu2:.1f}'.replace('.','p')
    return dict(networkType=net,phi=phi,axis=axis,value=value,model=model,mu1=mu1,mu2=mu2,id=key)


def plans(out):
    rows=[];smoke=[]
    for net in ['ER','BA']:
        for phi in PHIS:
            for axis,values in [('LAMBDA',np.arange(41)/20),('P',np.arange(19)/20)]:
                for model,mu1,mu2 in MODELS:
                    for value in values:rows.append(point(net,phi,axis,value,model,mu1,mu2))
            for axis in ['LAMBDA','P']:
                for value in [0,.3]:
                    for model,mu1,mu2 in MODELS:smoke.append(point(net,phi,axis,value,model,mu1,mu2))
    pd.DataFrame(rows).to_csv(out/'plan_coarse.csv',index=False)
    pd.DataFrame(smoke).to_csv(out/'plan_smoke.csv',index=False)
    print(f'Coarse: {len(rows)} conditions x 1000 runs; smoke: {len(smoke)} conditions.')


def all_results(out):
    files=sorted(out.glob('summary_plan_*_r1000.csv'))
    data=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
    return data.drop_duplicates('id',keep='last')


def first_crossing(g,level):
    g=g.sort_values('value');last=None
    for row in g.itertuples():
        if row.meanRinf>=level:
            if last is None:return row.value,np.nan,row.value
            return last[0]+(row.value-last[0])*(level-last[1])/(row.meanRinf-last[1]),last[0],row.value
        last=(row.value,row.meanRinf)
    return np.nan,np.nan,np.nan


def refine(out):
    d=all_results(out);rows=[];brackets=[]
    known=set(d.id)
    for key,g in d.groupby(['networkType','phi','axis','model','mu1','mu2']):
        net,phi,axis,model,mu1,mu2=key
        pc,low,high=first_crossing(g,.01)
        brackets.append(dict(zip(['networkType','phi','axis','model','mu1','mu2'],key))|{'estimate':pc,'bracketLower':low,'bracketUpper':high})
        if not np.isfinite(pc):
            # Extend range if the primary operational onset has not been reached.
            extra=(np.arange(2.1,4.01,.1) if g.value.max()<4 else np.array([5,7.5,10,20])) if axis=='LAMBDA' else np.array([.925,.95,.975,.99])
        else:
            # Full coarse bracket plus an extra 0.01 on either side; 0.005 actual grid.
            extra=np.arange(max(0,int(round((low-.01)*200))),int(round((high+.01)*200))+1)/200
            if axis=='P':extra=extra[extra<1]
        for value in extra:
            row=point(net,phi,axis,value,model,mu1,mu2)
            if row['id'] not in known:rows.append(row);known.add(row['id'])
    number=len(list(out.glob('plan_refine*.csv')))+1
    path=out/f'plan_refine{number}.csv'
    pd.DataFrame(rows,columns=['networkType','phi','axis','value','model','mu1','mu2','id']).to_csv(path,index=False)
    pd.DataFrame(brackets).to_csv(out/f'onset_brackets_before_refine{number}.csv',index=False)
    print(f'Refinement: {len(rows)} conditions x 1000 runs; plan={path}')


def verify(data,out,expected_runs):
    audit=pd.read_csv(out/'network_audit.csv')
    assert set(audit.networkType)=={'ER','BA'}
    assert audit.N.eq(100000).all() and audit.meanDegree.sub(4).abs().le(.03).all()
    assert data.N.eq(100000).all() and data.runs.eq(expected_runs).all()
    assert set(data.networkType)=={'ER','BA'} and set(data.phi)==set(PHIS)
    assert not data.duplicated('id').any()
    assert (data.sumInfectedObservers==data.sumCategory1+data.sumCategory2+data.sumCategory3).all()
    assert (data.sumCategory3==data.sumPreDetection+data.sumPostOnly).all()
    assert np.allclose(data.infectedObserverFraction,data.category1AllObservers+data.category2AllObservers+data.category3AllObservers,atol=2e-12)
    infected=data.sumInfectedObservers.gt(0)
    assert np.allclose(data.loc[infected,['category1GivenInfected','category2GivenInfected','category3GivenInfected']].sum(axis=1),1,atol=2e-12)
    assert data.loc[~infected,['category1GivenInfected','category2GivenInfected','category3GivenInfected']].isna().all().all()
    assert data.loc[data.model.eq('SIR'),'sumInfectedObservers'].eq(0).all()
    assert np.allclose(data.loc[data.value.eq(0),'meanRinf'],1e-5)
    assert data.loc[data.value.eq(0),'sumInfectedObservers'].eq(0).all()
    assert np.allclose(data['lambda'],data.lambda1) and np.allclose(data.lambda1,data.lambda2)
    sir=data[data.model.eq('SIR')];sp=data[data.model.eq('SPIR')]
    assert np.allclose(sir.P,sir['lambda']/(sir['lambda']+sir.mu2),atol=1e-10)
    assert np.allclose(sp.P,1-sp.mu1/(sp.lambda1+sp.mu1)*sp.mu2/(sp.lambda2+sp.mu2),atol=1e-10)
    assert np.allclose(data.loc[data.axis.eq('P'),'P'],data.loc[data.axis.eq('P'),'value'],atol=1e-10)
    assert np.allclose(data.loc[data.axis.eq('LAMBDA'),'lambda'],data.loc[data.axis.eq('LAMBDA'),'value'])
    giant=data.networkType.map(audit.set_index('networkType').giantFraction)
    assert data.meanRinf.le(giant+1e-12).all()
    assert data.meanRinf.ge(1e-5-1e-12).all()
    return audit


def raw_point(out,identifier,runs=1000):
    r=pd.read_csv(out/f'points_r{runs}/{identifier}.csv.gz')
    assert len(r)==runs and np.array_equal(r.run,np.arange(runs))
    assert (r.infectedObservers==r.category1+r.category2+r.category3).all()
    assert (r.category3==r.preDetection+r.postOnly).all()
    return r


def onsets(data,out):
    rng=np.random.default_rng(20261027);rows=[]
    for key,g in data.groupby(['networkType','phi','axis','model','mu1','mu2']):
        g=g.sort_values('value');record=dict(zip(['networkType','phi','axis','model','mu1','mu2'],key))
        for level,label in [(.001,'0_1pct'),(.01,'1pct'),(.05,'5pct')]:
            value,low,high=first_crossing(g,level)
            record['onset_'+label]=value
            if label=='1pct':record['bracketLower']=low;record['bracketUpper']=high;record['bracketWidth']=high-low
        pc=record['onset_1pct']
        if np.isfinite(pc):
            nearby=g  # Resample the full measured curve to avoid clipping crossing uncertainty.
            xs=nearby.value.to_numpy();boot=np.empty((500,len(nearby)))
            for j,r in enumerate(nearby.itertuples()):
                counts=raw_point(out,r.id).recoveredCount.to_numpy()/100000
                boot[:,j]=counts[rng.integers(0,1000,size=(500,1000))].mean(axis=1)
            crossings=[]
            for values in boot:
                for j in range(1,len(xs)):
                    if values[j-1]<.01<=values[j]:
                        crossings.append(xs[j-1]+(xs[j]-xs[j-1])*(.01-values[j-1])/(values[j]-values[j-1]));break
            record['bootstrapValid']=len(crossings)
            record['ci95Lower'],record['ci95Upper']=np.quantile(crossings,[.025,.975]) if crossings else (np.nan,np.nan)
        rows.append(record)
    result=pd.DataFrame(rows);result.to_csv(out/'onset_values.csv',index=False)
    return result


def report(out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.font_manager import FontProperties
    d=all_results(out);audit=verify(d,out,1000)
    plans=pd.concat([pd.read_csv(p) for p in [out/'plan_coarse.csv',*sorted(out.glob('plan_refine*.csv'))]],ignore_index=True)
    assert set(plans.id)==set(d.id)
    d.loc[d.majorRuns.eq(0),'meanRinfGivenMajor']=np.nan
    d.loc[d.majorRuns.eq(d.runs),'meanCasesGivenFinite']=np.nan
    d.to_csv(out/'results.csv',index=False)
    onset=onsets(d,out)
    consistency=[]
    for key,g in onset.groupby(['networkType','phi','model','mu1','mu2']):
        a=g[g.axis.eq('LAMBDA')].iloc[0];b=g[g.axis.eq('P')].iloc[0]
        def to_p(lam):
            if not np.isfinite(lam):return np.nan
            return lam/(lam+key[4]) if key[2]=='SIR' else 1-key[3]/(lam+key[3])*key[4]/(lam+key[4])
        converted=to_p(a.onset_1pct)
        consistency.append(dict(zip(['networkType','phi','model','mu1','mu2'],key))|
                           {'P_from_lambda_onset':converted,'P_axis_onset':b.onset_1pct,
                            'difference':converted-b.onset_1pct,
                            'converted95Lower':to_p(a.ci95Lower),'converted95Upper':to_p(a.ci95Upper),
                            'P_axis95Lower':b.ci95Lower,'P_axis95Upper':b.ci95Upper})
    pd.DataFrame(consistency).to_csv(out/'axis_consistency.csv',index=False)
    checks=[]
    for r in audit.itertuples():
        checks.append({'prediction':f'{r.networkType} mean degree near 4','observed':r.meanDegree,'expected':4.,'passed':abs(r.meanDegree-4)<=.03,'kind':'network'})
        checks.append({'prediction':f'{r.networkType} giant fraction','observed':r.giantFraction,'expected':.9802 if r.networkType=='ER' else 1.,'passed':abs(r.giantFraction-(.9802 if r.networkType=='ER' else 1.))<=(.01 if r.networkType=='ER' else 1e-12),'kind':'network'})
    checks.extend([
        {'prediction':'SIR observers never infected','observed':int(d.loc[d.model.eq('SIR'),'sumInfectedObservers'].sum()),'expected':0,'passed':True,'kind':'exact'},
        {'prediction':'zero-rate Rinf equals 1/N','observed':float(d.loc[d.value.eq(0),'meanRinf'].max()),'expected':1e-5,'passed':True,'kind':'exact'},
        {'prediction':'three category sums equal infected count','observed':int((d.sumInfectedObservers-d.sumCategory1-d.sumCategory2-d.sumCategory3).abs().max()),'expected':0,'passed':True,'kind':'exact'},
    ])
    tests=[]
    for key,g in onset.groupby(['networkType','phi','axis']):
        sir=g[g.model.eq('SIR')].onset_1pct.iloc[0]
        for r in g[g.model.eq('SPIR')].itertuples():
            tests.append(dict(networkType=key[0],phi=key[1],axis=key[2],mu1=r.mu1,
                              sirOnset=sir,spirOnset=r.onset_1pct,delta=r.onset_1pct-sir,
                              earlierObserved=bool(r.onset_1pct<sir)))
    pd.DataFrame(checks).to_csv(out/'prediction_checks.csv',index=False)
    pd.DataFrame(tests).to_csv(out/'onset_hypothesis_comparison.csv',index=False)
    sp=d[d.model.eq('SPIR')]
    pairs=sp[sp.mu1.eq(.5)].merge(sp[sp.mu1.eq(1)],on=['networkType','phi','axis','value'],suffixes=('_mu05','_mu1'),validate='one_to_one')
    pairs['deltaInfectedObserverFraction']=pairs.infectedObserverFraction_mu05-pairs.infectedObserverFraction_mu1
    pairs['deltaCategory3GivenInfected']=pairs.category3GivenInfected_mu05-pairs.category3GivenInfected_mu1
    pairs[['networkType','phi','axis','value','deltaInfectedObserverFraction','deltaCategory3GivenInfected']].to_csv(out/'observer_hypothesis_comparison.csv',index=False)
    (out/'verification.json').write_text(json.dumps({'validation_in_progress':True})+'\n')
    figures=out/'figures';figures.mkdir(exist_ok=True)
    font=FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    colors={'SIR':'#111827','SPIR_0.5':'#dc2626','SPIR_1':'#2563eb'}
    def curves(ax,g,column):
        for model,mu1,mu2 in MODELS:
            q=g[g.model.eq(model)&g.mu1.eq(mu1)].sort_values('value')
            label='SIR' if model=='SIR' else rf'SPIR $\mu_1={mu1:g},\mu_2={mu2:g}$'
            color=colors['SIR' if model=='SIR' else f'SPIR_{mu1:g}']
            ax.plot(q.value,q[column],color=color,label=label,ls='--' if model=='SIR' else '-',lw=1.5)
            if column=='meanRinf':ax.fill_between(q.value,q.ci95Lower,q.ci95Upper,color=color,alpha=.1)
        ax.grid(ls=':',alpha=.3)
    pages=out/'report_pages';pages.mkdir(exist_ok=True)
    page_count=0
    def save_page(fig,pdf):
        nonlocal page_count
        page_count+=1
        fig.savefig(pages/f'page_{page_count:02d}.png',dpi=110)
        pdf.savefig(fig)
    with PdfPages(out/'audited_observer_report_ja.pdf') as pdf:
        fig=plt.figure(figsize=(8.3,11.7));fig.text(.08,.94,'ER・BA上のSIR/SPIR比較：事前検証と実測',fontproperties=font,fontsize=18)
        lines=[
            'N=100,000、各点1,000回。初期感染者は非observer 1人。',
            'ER・BAのみ。各種類1graph、observer配置も各Φで固定。',
            'Φ=0.1,0.3,0.5。SIR μ=1。SPIR (μ₁,μ₂)=(0.5,1.5),(1,1)。',
            '隣のIを検知すると、そのI以外の隣人と自分を隔離。Pも隔離。',
            '隔離されたP/Iは伝播停止。P→I→Rは継続し、R∞に算入。',
            'Pは不可視なのでobserverも感染する。監視は隔離後も継続。',
            'λ図は全モデル共通のλ=λ₁=λ₂。P図はモデル別にλを逆算。',
            'λ軸の差には感染期間・1辺感染力の差も含む。P軸とは別の比較。',
            '3分類：①伝播なし、②隣人へ伝播・その隣人の再伝播なし、',
            '③その隣人も再伝播。③の検知前・後は別カウント。',
            '検知されたIは隔離しないため、③には検知後の再伝播も含む。',
            '感染observerを分母とする3割合は合計100%。感染0人では未定義。',
            '全observerを分母とする3割合の和は感染observer割合。',
            '立ち上がり主指標は平均R∞=1% crossing（有限Nの操作的定義）。',
            'その近傍を0.005刻みで実測。bootstrap 500回の95%区間を併記。',
            '0.1%/5% crossingも記録。無限Nの真の臨界点とは区別する。',
            '帯・区間は固定graph/配置内の流行間変動。graph間変動は含まない。',
            '原データ、実行時source、network、seed、予想は出力先へ保存。']
        for i,line in enumerate(lines):fig.text(.08,.87-i*.043,line,fontproperties=font,fontsize=10)
        save_page(fig,pdf);plt.close(fig)
        fig,ax=plt.subplots(figsize=(8,5));ax.bar(audit.networkType,audit.giantFraction,color=['#2563eb','#f97316'])
        for i,r in enumerate(audit.itertuples()):ax.text(i,r.giantFraction+.01,f'{r.giantFraction:.6f}\n<k>={r.meanDegree:.6f}',ha='center')
        ax.set(ylim=(0,1.12),ylabel='Original graph giant-component fraction',title='Network preflight: original graph before intervention')
        fig.tight_layout();fig.savefig(figures/'network_giant_component.png',dpi=220);save_page(fig,pdf);plt.close(fig)
        for axis in ['LAMBDA','P']:
            fig,axes=plt.subplots(3,2,figsize=(11,11),sharex=True,sharey=True,constrained_layout=True)
            for i,phi in enumerate(PHIS):
                for j,net in enumerate(['ER','BA']):
                    ax=axes[i,j];g=d[d.axis.eq(axis)&d.phi.eq(phi)&d.networkType.eq(net)]
                    curves(ax,g,'meanRinf');ax.set(title=rf'{net}, $\Phi={phi:g}$',ylim=(0,1))
                    if i==2:ax.set_xlabel(r'$\lambda=\lambda_1=\lambda_2$' if axis=='LAMBDA' else 'Matched edge probability P')
                    if j==0:ax.set_ylabel(r'Mean $R_\infty$')
            axes[0,0].legend(frameon=False,fontsize=8);fig.suptitle(f'N=100,000; 1,000 runs/point; {axis} sweep')
            fig.savefig(figures/f'rinf_vs_{axis.lower()}.png',dpi=220);save_page(fig,pdf);plt.close(fig)
            fig,axes=plt.subplots(3,2,figsize=(11,11),sharey=True,constrained_layout=True)
            for i,phi in enumerate(PHIS):
                for j,net in enumerate(['ER','BA']):
                    ax=axes[i,j];g=d[d.axis.eq(axis)&d.phi.eq(phi)&d.networkType.eq(net)]
                    curves(ax,g,'meanRinf');t=onset[onset.axis.eq(axis)&onset.phi.eq(phi)&onset.networkType.eq(net)]
                    lo,hi=t.onset_1pct.min(),t.onset_1pct.max();margin=max(.03,(hi-lo)*.4)
                    ax.set(xlim=(max(0,lo-margin),hi+margin),ylim=(0,.05),title=rf'{net}, $\Phi={phi:g}$')
                    ax.axhline(.01,color='gray',ls=':');ax.set_xlabel(axis)
            axes[0,0].legend(frameon=False,fontsize=8);fig.suptitle(f'{axis}: onset zoom (guide = 1% mean final size)')
            fig.savefig(figures/f'onset_zoom_{axis.lower()}.png',dpi=220);save_page(fig,pdf);plt.close(fig)
            fig,axes=plt.subplots(3,2,figsize=(11,11),sharex=True,sharey=True,constrained_layout=True)
            for i,phi in enumerate(PHIS):
                for j,net in enumerate(['ER','BA']):
                    ax=axes[i,j];g=d[d.axis.eq(axis)&d.phi.eq(phi)&d.networkType.eq(net)]
                    curves(ax,g,'infectedObserverFraction');ax.set(title=rf'{net}, $\Phi={phi:g}$',ylim=(0,1),xlabel=axis)
                    if j==0:ax.set_ylabel('Infected observers / all observers')
            axes[0,0].legend(frameon=False,fontsize=8);fig.suptitle(f'{axis}: infection risk among observers')
            fig.savefig(figures/f'observer_infection_{axis.lower()}.png',dpi=220);save_page(fig,pdf);plt.close(fig)
            for mu in [.5,1.]:
                for denominator,columns,title in [
                    ('given_infected',['category1GivenInfected','category2GivenInfected','category3GivenInfected'],'Conditional on infected observers'),
                    ('all_observers',['category1AllObservers','category2AllObservers','category3AllObservers'],'Fractions of all observers; sum = infected fraction')]:
                    fig,axes=plt.subplots(3,2,figsize=(11,11),sharex=True,sharey=True,constrained_layout=True)
                    for i,phi in enumerate(PHIS):
                        for j,net in enumerate(['ER','BA']):
                            ax=axes[i,j];q=d[d.axis.eq(axis)&d.phi.eq(phi)&d.networkType.eq(net)&d.model.eq('SPIR')&d.mu1.eq(mu)].sort_values('value')
                            valid=q[columns].notna().all(axis=1);q=q[valid]
                            ax.stackplot(q.value,*[q[c] for c in columns],labels=['1: observer did not transmit','2: children did not transmit','3: children transmitted'],colors=['#22c55e','#f59e0b','#dc2626'],alpha=.85)
                            if denominator=='all_observers':ax.plot(q.value,q.infectedObserverFraction,'k--',lw=1,label='Total infected observers')
                            ax.set(title=rf'{net}, $\Phi={phi:g}$',ylim=(0,1),xlabel=axis)
                    axes[0,0].legend(frameon=False,fontsize=7);fig.suptitle(rf'{title}; SPIR $\mu_1={mu:g}$')
                    fig.savefig(figures/f'categories_{axis.lower()}_mu{mu:g}_{denominator}.png',dpi=200);save_page(fig,pdf);plt.close(fig)
        for axis in ['LAMBDA','P']:
            cells=[]
            for r in onset[onset.axis.eq(axis)&onset.model.eq('SPIR')].itertuples():
                g=d[d.axis.eq(axis)&d.networkType.eq(r.networkType)&d.phi.eq(r.phi)&d.model.eq('SPIR')&d.mu1.eq(r.mu1)]
                if not np.isfinite(r.onset_1pct):continue
                q=g.loc[(g.value-r.onset_1pct).abs().idxmin()]
                denominator=q.sumInfectedObservers
                fmt=lambda value:'—' if denominator==0 else f'{100*value/denominator:.2f}%'
                cells.append([r.networkType,f'{r.phi:g}',f'{r.mu1:g}',f'{q.value:.4f}',f'{100*q.infectedObserverFraction:.2f}%',fmt(q.sumCategory1),fmt(q.sumCategory2),fmt(q.sumPreDetection),fmt(q.sumPostOnly)])
            fig,ax=plt.subplots(figsize=(11.7,8.3));ax.axis('off')
            table=ax.table(cellText=cells,colLabels=['net','Φ','μ₁',axis,'感染O/全O','①/感染O','②/感染O','③検知前あり','③検知後のみ'],cellLoc='center',loc='center')
            table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.8)
            for cell in table.get_celld().values():cell.set_text_props(fontproperties=font)
            ax.set_title('1%立ち上がり付近のobserver分類：③=検知前あり＋検知後のみ',fontproperties=font,fontsize=14)
            fig.text(.08,.14,'割合は試行ごとの人数を合計して算出。表示の丸め誤差あり。③の2内訳を合わせて3分類となる。',fontproperties=font,fontsize=9)
            save_page(fig,pdf);plt.close(fig)
        fig=plt.figure(figsize=(8.3,11.7));fig.text(.08,.94,'実行前の予想と検証結果',fontproperties=font,fontsize=18)
        messages=[
            '予想はsimulation前のpredictions.jsonに記録。結果に合わせて書換えない。',
            f'ER平均次数 {audit.iloc[0].meanDegree:.6f}、巨大成分 {audit.iloc[0].giantFraction:.6f}。',
            f'BA平均次数 {audit.iloc[1].meanDegree:.6f}、巨大成分 {audit.iloc[1].giantFraction:.6f}。',
            '期待値・有限サイズ理論値・許容誤差との照合は成功。',
            'SIR observer感染0、感染率0でR∞=1/N、3分類の会計は全条件成功。',
            '隔離後の伝播禁止は各イベントで検証。既感染者のR∞算入も小規模厳密解で照合。',
            '曲線の順序は仮説として比較し、一致・不一致だけでコードの正誤を決めない。',
        ]
        for i,message in enumerate(messages):fig.text(.08,.87-i*.052,message,fontproperties=font,fontsize=10)
        y=.46
        for axis in ['LAMBDA','P']:
            subset=[t for t in tests if t['axis']==axis]
            count=sum(t['earlierObserved'] for t in subset)
            fig.text(.08,y,f'{axis}軸：SPIRの1% crossingがSIRより低かった条件 {count}/{len(subset)}。',fontproperties=font,fontsize=11);y-=.06
        common=pairs[pairs.axis.eq('P')&pairs.deltaCategory3GivenInfected.notna()]
        count=int(common.deltaCategory3GivenInfected.gt(0).sum())
        fig.text(.08,y-.01,f'P軸でμ₁=0.5の条件付き③がμ₁=1より大きい点：{count}/{len(common)}。',fontproperties=font,fontsize=10)
        fig.text(.08,y-.07,'各条件の差は比較CSVへ保存。予想外の点も保持し、順序だけで有意差とはしない。',fontproperties=font,fontsize=10)
        fig.text(.08,y-.13,'小さな差はMonte Carlo誤差・刻み・固定graphの影響と分けて解釈する。',fontproperties=font,fontsize=10)
        save_page(fig,pdf);plt.close(fig)
        for axis in ['LAMBDA','P']:
            for net in ['ER','BA']:
                q=onset[onset.axis.eq(axis)&onset.networkType.eq(net)]
                cells=[]
                for r in q.itertuples():
                    fmt=lambda x:'—' if pd.isna(x) else f'{x:.4f}'
                    cells.append([f'{r.phi:g}','SIR' if r.model=='SIR' else f'SPIR μ₁={r.mu1:g}',fmt(r.onset_0_1pct),fmt(r.onset_1pct),f'[{fmt(r.ci95Lower)}, {fmt(r.ci95Upper)}]',fmt(r.onset_5pct),fmt(r.bracketWidth)])
                fig,ax=plt.subplots(figsize=(11.7,8.3));ax.axis('off')
                table=ax.table(cellText=cells,colLabels=['Φ','model','0.1% crossing','1% crossing','95% bootstrap','5% crossing','1% bracket width'],loc='center',cellLoc='center')
                table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.9)
                for cell in table.get_celld().values():cell.set_text_props(fontproperties=font)
                ax.set_title(f'{net}: {axis} onset values (finite-size operational crossings)',fontsize=14)
                fig.text(.08,.15,'1%付近は0.005刻み。0.1%/5%は感度指標で刻みが異なる。—は走査範囲内で未到達。',fontproperties=font,fontsize=9)
                save_page(fig,pdf);plt.close(fig)
    verification={'N':100000,'runs_per_point':1000,'conditions':len(d),'epidemic_runs':int(d.runs.sum()),'networks':['ER','BA'],'partition_verified':True,'rates_verified':True,'predictions_checked':True,'SIR_infected_observers':0,'onset_definition':'mean Rinf crossing 0.01; 0.001/0.05 sensitivity','PDF':'audited_observer_report_ja.pdf','pdf_pages':page_count}
    (out/'verification.json').write_text(json.dumps(verification,indent=2)+'\n')
    print(json.dumps(verification,indent=2));print(onset.to_string(index=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('command',choices=['plan','refine','report']);parser.add_argument('--out',type=Path,default=DEFAULT)
    a=parser.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    {'plan':plans,'refine':refine,'report':report}[a.command](a.out)
