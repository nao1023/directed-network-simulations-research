"""Audit a one-rule change and reproduce the original printed page14 as matched 2x3 panels."""
from pathlib import Path
from datetime import datetime
import json,hashlib,subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/include_trigger_quarantine_page14_20261103'
OLD=ROOT/'out/overnight_sir_spir_20261030/initial100'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    plan=pd.read_csv(OUT/'plan_all.csv');assert len(plan)==700
    assert len(list((OUT/'points_r100').glob('*.csv.gz')))==700
    config=json.loads((OUT/'experiment.json').read_text())
    assert sha(OUT/'networks/ER4.bin')==config['graph_sha256']['ER4']
    mask=np.frombuffer((OUT/'observers/ER4_3.bin').read_bytes(),dtype='u1')
    assert len(mask)==100000 and mask.sum()==30000
    assert (OUT/'observers/ER4_3.bin').read_bytes()==(OLD/'observers/ER4_3.bin').read_bytes()
    for name,h in json.loads((OUT/'source_manifest.json').read_text()).items():
        assert sha(ROOT/name)==h and sha(OUT/'source_snapshot'/name)==h
    old_kernel=OLD/'source_snapshot/app/src/main/java/observermodel/comparison/ComparisonSimulator.java'
    expected=old_kernel.read_text().replace('ComparisonSimulator','IncludeTriggerSimulator').replace('if(target==trigger)continue;','/* Include the triggering I in quarantine. */')
    assert (ROOT/'notebooks/IncludeTriggerSimulator.java').read_text()==expected
    old_hashes=json.loads((OLD/'raw_sha256.json').read_text())
    summary_new=pd.read_csv(OUT/'summary_plan_all_r100.csv')
    assert len(summary_new)==700
    all_old=pd.read_csv(OLD/'results.csv');summary_old=all_old[all_old.id.isin(plan.id)].copy();assert len(summary_old)==700
    rate_columns=['lambda1','lambda2','mu1','mu2','N','initial','runs','P','phi','lambdaRatio','muRatio']
    assert np.allclose(summary_new.set_index('id').loc[plan.id,rate_columns].to_numpy(),summary_old.set_index('id').loc[plan.id,rate_columns].to_numpy(),rtol=0,atol=1e-12)
    rows=[];raw_hashes={};identical_initials=0
    for row in plan.itertuples():
        newpath=OUT/f'points_r100/{row.id}.csv.gz';oldpath=OLD/f'points_r100/{row.id}.csv.gz'
        assert sha(oldpath)==old_hashes[oldpath.name]
        raw_hashes[newpath.name]=sha(newpath)
        new=pd.read_csv(newpath,dtype={'initialNodes':str});old=pd.read_csv(oldpath,dtype={'initialNodes':str})
        assert len(new)==len(old)==100 and new.run.tolist()==list(range(100))
        assert new.randomSeed.equals(old.randomSeed) and new.initialNodes.equals(old.initialNodes)
        identical_initials+=100
        for ids in new.initialNodes:
            initial=np.array([int(x) for x in ids.split(';')]);assert len(initial)==100 and len(np.unique(initial))==100 and not mask[initial].any()
        assert (new.recovered==100+new.transmissions).all() and new.recovered.between(100,100000).all()
        assert (new.selfDetections==new.infectedObservers).all()
        if row.model=='SIR':assert new.infectedObservers.eq(0).all()
        if row.P==0:assert new.recovered.eq(100).all()
        a=new.recovered.to_numpy()/100000;b=old.recovered.to_numpy()/100000;diff=a-b;se=diff.std(ddof=1)/10
        saved=summary_new[summary_new.id==row.id].iloc[0];old_saved=summary_old[summary_old.id==row.id].iloc[0]
        assert abs(a.mean()-saved.meanRinf)<1e-10 and abs(b.mean()-old_saved.meanRinf)<1e-10
        rows.append(dict(id=row.id,model=row.model,lambdaRatio=row.lambdaRatio,muRatio=row.muRatio,P=row.P,
            oldR=b.mean(),newR=a.mean(),difference=diff.mean(),pairedSE=se,lower95=diff.mean()-1.96*se,upper95=diff.mean()+1.96*se,
            oldMeanCount=old.recovered.mean(),newMeanCount=new.recovered.mean(),runs=100))
    comparison=pd.DataFrame(rows);comparison.to_csv(OUT/'old_vs_new.csv',index=False)
    summary_new.to_csv(OUT/'results.csv',index=False)
    validation=pd.read_csv(OUT/'independent_validation.csv');assert len(validation)==112
    assert ((validation.sampleMean-validation.exactMean).abs()<=6*validation.SE+.003).all()

    font=FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family':font.get_name(),'font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42})
    pdf_path=OUT/'page14_include_trigger_comparison_ja.pdf';pages=[];colors={1:'#0072b2',2:'#e69f00',3:'#009e73'}
    def start(title,text):
        fig=plt.figure(figsize=(12,8.5));fig.text(.06,.95,title,fontsize=17)
        fig.text(.06,.84,text,fontsize=10.5,linespacing=1.5)
        axes=fig.subplots(2,3,gridspec_kw=dict(left=.075,right=.97,bottom=.12,top=.73,wspace=.27,hspace=.43))
        return fig,axes
    def finish(pdf,fig,title,png=None):
        pages.append(dict(page=len(pages)+1,title=title));fig.text(.06,.035,
            f'ER4・N=100,000・初期100人・φ=0.3・各点100回平均。P=0〜0.99、0.01刻み。  {len(pages)}',fontsize=9)
        pdf.savefig(fig)
        if png:fig.savefig(OUT/png,dpi=140)
        plt.close(fig)
    def data(model,lr=1,mr=1):
        z=comparison[(comparison.model==model)&(comparison.lambdaRatio==lr)&(comparison.muRatio==mr)]
        return z.sort_values('P')
    sir=data('SIR')
    def panel(ax,lr,mr):
        ax.set_title(f'λ₁:λ₂={lr}:1、μ₁:μ₂={mr}:1',fontsize=11)
        ax.set_xlabel('P（1辺感染確率）');ax.set_ylabel('平均R∞');ax.grid(alpha=.2)
        ax.set_xlim(0,1);ax.set_ylim(0,1);ax.set_xticks(np.arange(0,1.01,.2))
    with PdfPages(pdf_path) as pdf:
        for rule,label in [('newR','新規則：認識したIも含めて全隣人を隔離'),('oldR','元の規則：認識したIだけを隔離対象から除く')]:
            fig,axes=start(label,
                '以前の図中14ページと同じネットワーク・observer配置・初期ノード・乱数seed・率・試行回数で比較。\n'
                '自身の発症時には自身と全隣人を隔離する規則は共通。SIRは初期I、SPIRは初期P。隔離中P/Iも最後はRに数える。')
            for (lr,mr),ax in zip([(l,m) for l in [1,2] for m in [1,2,3]],axes.flat):
                sp=data('SPIR',lr,mr)
                ax.plot(sp.P,sp[rule],color=colors[mr],label='SPIR',lw=1.6,zorder=2)
                ax.plot(sir.P,sir[rule],color='black',ls='--',marker='o',markevery=10,ms=3,mfc='none',label='SIR',lw=1.5,zorder=4)
                panel(ax,lr,mr);ax.legend(fontsize=8)
            finish(pdf,fig,label,'new_rule_6panels.png' if rule=='newR' else 'original_rule_6panels.png')
        for zoom in [False,True]:
            fig,axes=start('元の規則と新規則を重ねて比較'+('：立ち上がり付近の拡大' if zoom else ''),
                '実線＝新規則（引き金のIも隔離）、破線＝元の規則（引き金のIは除外）。黒＝SIR、色＝SPIR。\n'
                '測定した全100点を結んだ図。元と新の対応する試行は初期ノード・seedが一致している。曲線の高さは臨界点の証明ではない。')
            for (lr,mr),ax in zip([(l,m) for l in [1,2] for m in [1,2,3]],axes.flat):
                sp=data('SPIR',lr,mr)
                ax.plot(sir.P,sir.oldR,'--',color='black',lw=1.1,alpha=.65,label='SIR 元',zorder=3)
                ax.plot(sir.P,sir.newR,'-',color='black',lw=1.6,marker='o',markevery=10,ms=3,mfc='none',label='SIR 新',zorder=5)
                ax.plot(sp.P,sp.oldR,'--',color=colors[mr],lw=1.2,alpha=.65,label='SPIR 元',zorder=1)
                ax.plot(sp.P,sp.newR,'-',color=colors[mr],lw=1.6,label='SPIR 新',zorder=2)
                panel(ax,lr,mr)
                if zoom:ax.set_xlim(0,.7);ax.set_ylim(0,.25);ax.set_xticks(np.arange(0,.71,.1))
                ax.legend(fontsize=7)
            finish(pdf,fig,'元と新の重ね合わせ'+('拡大' if zoom else ''),'old_vs_new_zoom.png' if zoom else 'old_vs_new_6panels.png')
        fig,axes=start('規則変更による差：新規則 − 元の規則',
            '0より下なら新規則で最終感染人数が減った。帯は同じ初期ノード・seedの100試行差から計算した近似95％区間。\n'
            '固定された1ネットワークでの試行変動であり、ネットワーク間の変動は含まない。下がることを条件にデータを選んでいない。')
        for (lr,mr),ax in zip([(l,m) for l in [1,2] for m in [1,2,3]],axes.flat):
            sp=data('SPIR',lr,mr)
            for z,color,label in [(sir,'black','SIR'),(sp,colors[mr],'SPIR')]:
                ax.plot(z.P,z.difference,color=color,label=label,lw=1.4)
                ax.fill_between(z.P,z.lower95,z.upper95,color=color,alpha=.12)
            ax.axhline(0,color='gray',ls='--');panel(ax,lr,mr)
            ymin=min(sir.lower95.min(),sp.lower95.min(),-.005);ymax=max(sir.upper95.max(),sp.upper95.max(),.005)
            ax.set_ylim(ymin*1.08,ymax*1.08);ax.set_ylabel('新 − 元のR∞');ax.legend(fontsize=8)
        finish(pdf,fig,'新規則と元の規則の差')
        fig=plt.figure(figsize=(12,8.5));fig.text(.06,.95,'比較条件と、代表点の正確な人数',fontsize=18)
        fig.text(.06,.83,
            'ER4の実測平均次数4.00076、最大連結成分97,991人。observerは30,000人。初期100人は全員非observer。\n'
            'SPIRはμ₁+μ₂=2を固定し、μ比1:1／2:1／3:1、λ比1:1／2:1。SIRはμ=1。\n'
            'ここではλ比・μ比とも1:1の代表点を示す。単位は人数で、各100回の平均なので小数がある。',fontsize=11,linespacing=1.6)
        rows=[];sp=data('SPIR')
        for p in [.3,.4,.5,.6,.7,.9,.99]:
            a=sir[np.isclose(sir.P,p)].iloc[0];b=sp[np.isclose(sp.P,p)].iloc[0]
            rows.append([f'{p:.2f}',f'{a.oldMeanCount:,.2f}',f'{a.newMeanCount:,.2f}',f'{b.oldMeanCount:,.2f}',f'{b.newMeanCount:,.2f}'])
        ax=fig.add_axes([.07,.38,.86,.32]);ax.axis('off');table=ax.table(cellText=rows,colLabels=['P','SIR 元','SIR 新','SPIR 元','SPIR 新'],cellLoc='center',bbox=[0,0,1,1]);table.auto_set_font_size(False);table.set_fontsize(11)
        fig.text(.06,.14,
            '検証：112条件の独立CTMCとの照合、毎イベントの状態・感染候補チェック、引き金Iの隔離確認を実施。\n'
            '隔離なしでは元の実装と200試行で人数・時刻・初期ノードが完全一致。\n'
            '本計算70,000試行は元の各試行とseed・初期ノードが一致し、元データのhashも照合済み。\n'
            '条件の変更は隣のIを隔離対象に含めることだけ。元のコード・元のPDF・元データは上書きしていない。\n'
            '図中ページ番号14を対象にした。302ページPDFでは先頭の表紙があるためビューア上は15枚目。',fontsize=11,linespacing=1.6)
        finish(pdf,fig,'条件と代表点の人数')
    count=int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={pdf_path}',f'-sPDFFile={pdf_path}','-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())
    assert count==6
    pd.DataFrame(pages).to_csv(OUT/'page_index.csv',index=False)
    target=OUT/'source_snapshot/notebooks/report_include_trigger_page14.py';target.write_bytes(Path(__file__).read_bytes())
    result=dict(completed_at=datetime.now().astimezone().isoformat(),target='printed page14 ER4 phi.3; viewer page15',N=100000,initial=100,phi=.3,
        production_conditions=700,production_runs=70000,validation_cases=112,validation_runs=2240000,NONE_bitwise_regressions=200,
        original_data_hashes_verified=True,identical_initial_trials=identical_initials,same_graph=True,same_observer_mask=True,
        only_scientific_change='Triggering neighbor I included in quarantine; self-onset unchanged',
        raw_sha256=raw_hashes,graph_sha256=sha(OUT/'networks/ER4.bin'),observer_mask_sha256=sha(OUT/'observers/ER4_3.bin'),
        pdf=str(pdf_path),pages=count,pdf_sha256=sha(pdf_path),report_source_sha256=sha(Path(__file__)))
    (OUT/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    (OUT/'STATUS.json').write_text(json.dumps(dict(stage='complete',**result),ensure_ascii=False,indent=2)+'\n')
    (OUT/'README.md').write_text('# 図中14ページの再計算：引き金Iも隔離\n\n'
        'page14_include_trigger_comparison_ja.pdf（6ページ）。ER4、N100000、初期100人、φ=.3、モデル1、各P100回、P0〜.99刻み.01。\n'
        '新規則／元規則／重ね合わせ／拡大／差／人数表。元の図は302ページ版の図中14、ビューアでは15枚目。\n'
        'λ比とμ比は元の6条件。元graph・observer配置・初期ノード・seedをそのまま使用。自己発症・進行・監視規則は不変。\n'
        '変更は隣の引き金Iを隔離に含めることのみ。元コード・データ・PDFは保存。\n'
        'results.csv、old_vs_new.csv、points_r100/、predictions.json、experiment.json、source_snapshot/、verification.json。\n')
    print(json.dumps({k:result[k] for k in ['pdf','pages','production_runs','identical_initial_trials']},ensure_ascii=False))
    print(comparison[(comparison.model.isin(['SIR','SPIR']))&(comparison.lambdaRatio==1)&(comparison.muRatio==1)&comparison.P.isin([.4,.5,.7,.99])][['model','P','oldMeanCount','newMeanCount']].to_string(index=False))


if __name__=='__main__':main()
