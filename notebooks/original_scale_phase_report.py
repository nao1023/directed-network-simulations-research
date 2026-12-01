"""Original-scale production reports; never publish pilot/smoke data."""
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
import original_scale_phase_plane as study
from original_scale_phase_plane import ROOT,OUT,GRAPHS,POLICIES,crossing,write,sha,pdf_count


def heat(ax,q,metric,title):
    a=q.pivot(index='phi',columns='P',values=metric).sort_index().sort_index(axis=1)
    xs=np.asarray(a.columns);ys=np.asarray(a.index)
    xe=np.r_[0,(xs[:-1]+xs[1:])/2,1]
    ye=np.r_[0,(ys[:-1]+ys[1:])/2,.95]
    im=ax.pcolormesh(xe,ye,a.to_numpy(),vmin=0,vmax=1,cmap='viridis',shading='flat',rasterized=True)
    ax.set(xlabel='P（無介入の1辺感染確率）',ylabel='φ（observer割合）',title=title,xlim=(0,1),ylim=(0,.95))
    return im


def bootstrap(d):
    file=OUT/'onset_bootstrap_fixed_graph.csv'
    if file.exists():return pd.read_csv(file)
    rng=np.random.default_rng(2026110409);rows=[];B=300
    for g in GRAPHS:
        for phi in [.1,.3,.5,.7,.9]:
            sub=d[(d.graph==g)&np.isclose(d.phi,phi)&(d.policy=='QUARANTINE')&(d.lambdaRatio==1)&(d.muRatio==1)]
            ps=np.sort(sub.P.unique());assert len(ps)==100
            v=np.empty((2,len(ps),100))
            for mi,model in enumerate(['SIR','SPIR']):
                for pi,p in enumerate(ps):
                    r=sub[(sub.model==model)&np.isclose(sub.P,p)].iloc[0]
                    raw=pd.read_csv(OUT/f'points_r100/{r.id}.csv.gz',usecols=['recovered'])
                    assert len(raw)==100;v[mi,pi]=raw.recovered.to_numpy()/100000
            means=np.empty((2,B,len(ps)));probs=np.empty_like(means)
            for pi in range(len(ps)):
                draw=rng.integers(0,100,(B,100));sample=v[:,pi,:][:,draw]
                means[:,:,pi]=sample.mean(axis=2);probs[:,:,pi]=(sample>=.05).mean(axis=2)
            for definition,curves,level,base in [('mean1%',means,.01,v.mean(axis=2)),
                                              ('Pr(size5%)=10%',probs,.1,(v>=.05).mean(axis=2))]:
                a=np.array([crossing(ps,y,level)[0] for y in curves[0]])
                b=np.array([crossing(ps,y,level)[0] for y in curves[1]])
                finite=np.isfinite(a)&np.isfinite(b)
                av,alo,ahi,_=crossing(ps,base[0],level);bv,blo,bhi,_=crossing(ps,base[1],level)
                lo,hi=np.quantile(b-a,[.025,.975]) if finite.all() else (np.nan,np.nan)
                situation=('両者到達' if np.isfinite(av) and np.isfinite(bv) else
                           'SIR未到達／SPIR到達' if np.isfinite(bv) else
                           'SIR到達／SPIR未到達' if np.isfinite(av) else '両者未到達')
                evidence='未確定' if not np.isfinite(lo) else ('SPIRが低い' if hi<0 else 'SPIRが高い' if lo>0 else '0を含む')
                rows.append(dict(graph=g,phi=phi,definition=definition,sirOnset=av,spirOnset=bv,delta=bv-av,
                      sirBracketLow=alo,sirBracketHigh=ahi,spirBracketLow=blo,spirBracketHigh=bhi,
                      lower95=lo,upper95=hi,jointCrossingFraction=finite.mean(),situation=situation,evidence=evidence,
                      bootstrapReplicates=B,unit='100 epidemic trials conditional on one fixed original graph/placement; no ensemble uncertainty'))
    result=pd.DataFrame(rows);result.to_csv(file,index=False);return result


def boundary_csv(d):
    keys=['graph','phi','policy','model','lambdaRatio','muRatio'];rows=[]
    for key,q in d.groupby(keys):
        q=q.sort_values('P')
        for metric,level,label in [('meanRinf',.005,'mean0.5%'),('meanRinf',.01,'mean1%'),('meanRinf',.05,'mean5%'),
                                  ('major1',.1,'Pr(size1%)=10%'),('major5',.1,'Pr(size5%)=10%'),('major10',.1,'Pr(size10%)=10%')]:
            value,lo,hi,count=crossing(q.P,q[metric],level)
            if np.isfinite(value):assert hi-lo<=.010001
            rows.append(dict(zip(keys,key))|dict(definition=label,estimate=value,bracketLow=lo,bracketHigh=hi,upwardCrossings=count,
                     status='not reached' if np.isnan(value) else 'finite-size operational crossing'))
    pd.DataFrame(rows).to_csv(OUT/'onset_values.csv',index=False)


def report(d):
    assert len(d)==78400 and d.N.eq(100000).all() and d.initial.eq(100).all() and d.runs.eq(100).all()
    assert __import__('json').loads((OUT/'plan_all_VERIFIED.json').read_text())['complete']
    plt.rcParams.update({'font.family':FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf').get_name(),
                         'font.size':10,'pdf.fonttype':42,'axes.unicode_minus':False})
    boundary_csv(d);b=bootstrap(d)
    # The established all-rate layout has already been visually checked. Adapt only
    # narrative and provenance: this report uses one fixed original graph and100 seeds.
    path=OUT/'source_snapshot/notebooks/phase_plane_report.py';code=path.read_text()
    code=code.replace("OUT=ROOT/'out/phase_plane_sir_spir_20261104'","OUT=ROOT/'out/phase_plane_original_n100000_20261104'")
    code=code.replace('import phase_plane_study as study','import original_scale_phase_plane as study')
    replacements={
      '完了した段階のみの報告':'元研究と同じ規模の本計算',
      'この段階の実測':'本計算の実測',
      '独立graph {graphs}個／種類':'保存graph {graphs}個／種類（元と同じ）',
      'このPDFは完了・検証した段階の結果だけ。後続の本計算や無限サイズの結論ではない。':'N100000・初期100人・各100回の本計算。無限サイズの臨界点とは区別する。',
      'この段階から言えること／まだ言えないこと':'本計算の結論を読む際の注意',
      '粗いP・φ格子で見える境界は有限サイズの目安。これだけで転移点移動とは結論しない。':'P=.01・φ=.1格子の境界は有限サイズの目安。無限サイズの転移点移動とは区別する。',
      '境界の実測細分化、独立graph、N、初期人数を変えた確認が次段階。':'全ての測定crossingをP=.01幅以下で挟んだ。区間は固定graph内の100試行の変動。',
      'φの増加では同じランダム順のobserver集合を包含させる。':'φごとに元研究のseedで配置し、既存φ=.1/.3/.5の配置を保持する。',
      'その後に本結果の平均へ混ぜていない。':'本結果の平均へ混ぜていない。',
    }
    for old,new in replacements.items():code=code.replace(old,new)
    render=OUT/'report_layout_source.py';render.write_text(code)
    module=importlib.util.module_from_spec(importlib.util.spec_from_loader('original_scale_layout',loader=None))
    module.__file__=str(ROOT/'notebooks/phase_plane_report.py');exec(compile(code,str(render),'exec'),module.__dict__)
    main=module.report('production',d,final=False)
    target=OUT/'P_phi_SIR_SPIR_report_ja.pdf';__import__('shutil').copy2(main,target)
    overview(d,b)
    write('REPORT_VERIFIED.json',dict(complete=True,detail_pages=pdf_count(target),overview_pages=pdf_count(OUT/'P_phi_read_this_first_ja.pdf'),
          N=100000,initial=100,runs=100,conditions=78400,all_onset_brackets_at_most=.01,
          hashes={p.name:sha(p) for p in [target,OUT/'P_phi_read_this_first_ja.pdf']},layout_source_sha256=sha(render)))


def overview(d,b):
    target=OUT/'P_phi_read_this_first_ja.pdf';pages=[]
    with PdfPages(target) as pdf:
        def finish(fig,title):
            pages.append(title);fig.text(.96,.02,str(len(pages)),ha='right',fontsize=9);pdf.savefig(fig);plt.close(fig)
        def textpage(title,texts):
            fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,title,fontsize=20);y=.83
            for text in texts:fig.text(.06,y,text,fontsize=11,va='top',linespacing=1.7);y-=.135
            finish(fig,title)
        textpage('元研究と同じ規模：P–φ平面のSIR/SPIR本計算',[
            'N=100,000、初期非observer100人、各条件100回平均。\nER/SF、平均次数4/8、全3介入・全6率比。P=0〜0.99・0.01刻み、φ=0〜0.9・0.1刻み。',
            '小規模計算は検証のために行い、このPDFの本結果には混ぜていない。\n全78,400条件・784万試行分。既存28,000条件を再検証して再利用し、新規50,400条件を追加。',
            '元と同じ保存graph・master seed・初期人数・率・平均回数を使う。\nφ=.1/.3/.5のobserver配置と既存試行を保持し、それ以外のφを同じseed規則で追加。',
            'SIRは初期I、SPIRは初期P。Pは感染性があり検知不能。\n検知したIも介入対象。自己発症でも発動し、隔離・回復後も監視する。',
            '平均R∞・大流行確率・大流行時規模を分け、色の違いと境界の違いを確認する。\n1種類につき元と同じ固定graph1個。区間は100試行内の変動で、graph間の変動を含まない。'])
        for names in [['ER4','SF4'],['ER8','SF8']]:
            fig,axs=plt.subplots(2,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.79,bottom=.1,wspace=.3,hspace=.45,right=.9)
            fig.text(.04,.95,'P–φ平面：平均最終感染割合（モデル1・率比とも1:1）',fontsize=17)
            fig.text(.04,.87,'左SIR、右SPIR。N100000・初期100人・各100回。色は全図0〜1。\n横軸P、縦軸observer割合φ。実測セルの着色で、追加の補間simulation値は作らない。',fontsize=10)
            for i,g in enumerate(names):
                for j,model in enumerate(['SIR','SPIR']):
                    q=d[(d.graph==g)&((d.policy=='QUARANTINE')|(d.phi==0))&(d.model==model)&(d.lambdaRatio==1)&(d.muRatio==1)]
                    im=heat(axs[i,j],q,'meanRinf',g+' '+model)
            fig.colorbar(im,cax=fig.add_axes([.94,.2,.015,.5]));finish(fig,'平均R∞ '+','.join(names))
        fig,axs=plt.subplots(3,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.79,bottom=.09,hspace=.55,wspace=.28,right=.9)
        fig.text(.04,.95,'ER4：平均・流行確率・大流行時規模を分ける',fontsize=17)
        fig.text(.04,.87,'モデル1・率比とも1:1。左SIR、右SPIR、色は0〜1で共通。\n平均が変わる理由が、流行する確率なのか、流行後の規模なのかを見比べる。白は大流行0回で未定義。',fontsize=10)
        for i,(metric,label) in enumerate([('meanRinf','平均R∞'),('major5','5%以上の大流行確率'),('conditionalR5','大流行時の平均規模')]):
            for j,model in enumerate(['SIR','SPIR']):
                q=d[(d.graph=='ER4')&((d.policy=='QUARANTINE')|(d.phi==0))&(d.model==model)&(d.lambdaRatio==1)&(d.muRatio==1)]
                im=heat(axs[i,j],q,metric,model+' '+label)
        fig.colorbar(im,cax=fig.add_axes([.94,.2,.015,.5]));finish(fig,'流行確率と規模')
        fig,axs=plt.subplots(2,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.78,bottom=.1,wspace=.3,hspace=.4)
        fig.text(.04,.95,'立ち上がりの位置：2つの定義で比較する',fontsize=17)
        fig.text(.04,.87,'青：平均R∞=1%。橙：Pr(R∞>=5%)=10%。実線SPIR、破線SIR。モデル1・率比1:1/1:1。\nP=.01幅の実測点間を補間した操作的な境界。未到達は空白。無限サイズの臨界点とは区別する。',fontsize=10)
        for ax,g in zip(axs.flat,GRAPHS):
            for metric,level,color,label in [('meanRinf',.01,'#0072b2','平均1%'),('major5',.1,'#d55e00','流行確率10%')]:
                for model in ['SIR','SPIR']:
                    xy=[]
                    q=d[(d.graph==g)&((d.policy=='QUARANTINE')|(d.phi==0))&(d.model==model)&(d.lambdaRatio==1)&(d.muRatio==1)]
                    for phi,z in q.groupby('phi'):
                        z=z.sort_values('P');value,*_=crossing(z.P,z[metric],level);xy.append((value,phi))
                    a=np.array(xy);ax.plot(a[:,0],a[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',ms=3,label=label+' '+model)
            ax.set(title=g,xlabel='操作的な境界P',ylabel='φ',xlim=(0,1),ylim=(0,.95));ax.grid(alpha=.2);ax.legend(fontsize=7)
        finish(fig,'境界線')
        fig,axs=plt.subplots(2,3,figsize=(11.7,8.3));fig.subplots_adjust(top=.79,bottom=.11,wspace=.4,hspace=.45,right=.9)
        fig.text(.04,.95,'介入モデルの比較：ER4、平均R∞',fontsize=17)
        fig.text(.04,.87,'上段SIR、下段SPIR（率比1:1/1:1）。モデル1は全隣人隔離、モデル2は各隣人50％隔離。\nモデル3は忠告ごとに受け手の感染率を半減。検知したIも隣人介入の対象。自分の隔離は全モデル共通。',fontsize=10)
        for j,policy in enumerate(POLICIES):
            for i,model in enumerate(['SIR','SPIR']):
                q=d[(d.graph=='ER4')&((d.policy==policy)|(d.phi==0))&(d.model==model)&(d.lambdaRatio==1)&(d.muRatio==1)]
                im=heat(axs[i,j],q,'meanRinf',f'{model} モデル{j+1}')
        fig.colorbar(im,cax=fig.add_axes([.94,.2,.015,.5]));finish(fig,'3介入モデル')
        for definition,q in b.groupby('definition'):
            fig,ax=plt.subplots(figsize=(11.7,8.3));ax.axis('off')
            fig.text(.04,.95,'境界差と不確かさ：'+definition,fontsize=17)
            fig.text(.04,.87,'Δ=SPIR境界−SIR境界。N100000・初期100人・モデル1・率比1:1/1:1。\n同じseedの100試行をpaired bootstrap300回で再標本化。区間は固定graph/配置に条件付けた点ごとの区間。\ngraph間の不確かさ・全条件同時の保証は含まない。打切りがある場合は無理に区間を出さない。',fontsize=9)
            cells=[]
            for r in q.itertuples():
                cells.append([r.graph,f'{r.phi:g}',f'{r.delta:.4f}' if np.isfinite(r.delta) else '未到達',
                    f'[{r.lower95:.4f},{r.upper95:.4f}]' if np.isfinite(r.lower95) else '未確定',r.evidence if np.isfinite(r.delta) else r.situation])
            tab=ax.table(cellText=cells,colLabels=['graph','φ','Δ','bootstrap95%区間','状況'],bbox=[.04,.1,.92,.64],cellLoc='center')
            tab.auto_set_font_size(False);tab.set_fontsize(9);finish(fig,'境界差 '+definition)
        finite=b[b.lower95.notna()]
        low=int((finite.upper95<0).sum());high=int((finite.lower95>0).sum());overlap=int(((finite.lower95<=0)&(finite.upper95>=0)).sum())
        textpage('本計算から言えることと限界',[
            f'重点比較40件（4network×5つのφ×2つの境界定義）の探索的な区間：\nSPIRが低い{low}件、高い{high}件、0を含む{overlap}件、打切り等で区間未確定{len(b)-len(finite)}件。',
            '色の差だけで転移点移動とは判断しない。流行確率・条件付き規模・境界線を併せて読む。\n未到達は差なしを意味せず、真の転移点を0や1と決める根拠にもならない。',
            '今回の本結果は、元と同じN100000・初期100人・各100回平均。\n小規模検証の試行や、別の初期人数のデータを本結果へ混ぜていない。',
            '各network1個の固定graph・observer配置での結果。\n初期100人による消滅確率の変化、有限N、SF cutoff、φ=.1刻みへの依存を残す。',
            '本計算の操作的な境界と、無限サイズの厳密な臨界点は別。\n条件ごとの図・全率比・raw人数とseed・予想と検証記録は詳細PDFと同じ出力フォルダに保存。'])
    pd.DataFrame(dict(page=i+1,title=t) for i,t in enumerate(pages)).to_csv(OUT/'overview_page_index.csv',index=False)
    assert pdf_count(target)==len(pages)
