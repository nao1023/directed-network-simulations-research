"""Replot only existing first-97-page data, one large comparison per page."""
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

SOURCE=ROOT/'out/include_trigger_full_20261103/initial100'
OUT=ROOT/'out/include_trigger_equal_rates_comparisons_20261105'
POLICIES=['QUARANTINE','HALF_QUARANTINE','ADVICE']
NAMES={'QUARANTINE':'モデル1：全隣人隔離','HALF_QUARANTINE':'モデル2：50％隔離','ADVICE':'モデル3：累積忠告'}
COLORS=['#0072b2','#d55e00','#009e73','#cc79a7']


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    OUT.mkdir(exist_ok=True)
    verification=json.loads((SOURCE/'verification.json').read_text())
    assert verification['complete'] and verification['raw_verified']
    d=pd.read_csv(SOURCE/'results.csv')
    d=d[(d.lambdaRatio==1)&(d.muRatio==1)].copy()
    assert len(d)==8000 and d.N.eq(100000).all() and d.initial.eq(100).all() and d.runs.eq(100).all()
    assert d.groupby(['graph','phi','policy','model']).size().eq(100).all()
    assert np.allclose(d.mu1,1) and np.allclose(d.mu2,1)
    assert np.allclose(d[d.model=='SPIR'].lambda1,d[d.model=='SPIR'].lambda2)
    d.to_csv(OUT/'selected_results.csv',index=False)
    plt.rcParams.update({'font.family':FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf').get_name(),
                         'font.size':13,'axes.unicode_minus':False,'pdf.fonttype':42})
    pages=[];pdfpath=OUT/'equal_rates_comparisons_ja.pdf'
    def get(g,phi,policy,model):
        q=d[(d.graph==g)&np.isclose(d.phi,phi)&(d.policy==('NONE' if phi==0 else policy))&(d.model==model)].sort_values('P')
        assert len(q)==100 and np.allclose(q.P,np.arange(100)/100)
        return q
    with PdfPages(pdfpath) as pdf:
        def finish(fig,title,preview=False):
            pages.append(dict(page=len(pages)+1,title=title))
            fig.text(.96,.025,str(len(pages)),ha='right',fontsize=10)
            pdf.savefig(fig)
            if preview:fig.savefig(OUT/f'preview_{len(pages):03d}.png',dpi=120)
            plt.close(fig)
        def start(title,description,zoom=False):
            fig,ax=plt.subplots(figsize=(11.7,8.3))
            fig.subplots_adjust(left=.10,right=.96,bottom=.13,top=.76)
            fig.text(.06,.95,title,fontsize=19,va='top')
            fig.text(.06,.87,description+'\nN=100,000、初期100人、各点100回平均。破線・白抜き丸＝SIR、実線＝SPIR。',fontsize=11,va='top',linespacing=1.7)
            ax.set(xlabel='P（無介入の1辺感染確率）',ylabel='最終感染者割合 R∞',xlim=(0,.7 if zoom else 1),ylim=(0,1))
            ax.grid(alpha=.25,ls=':');return fig,ax
        def line(ax,q,color,label,model,band=True,marker=10):
            sir=model=='SIR'
            ax.plot(q.P,q.meanRinf,label=label,color=color,ls='--' if sir else '-',lw=2.0,
                    marker='o' if sir else None,markevery=marker,ms=4,mfc='white',zorder=5 if sir else 3)
            if band:ax.fill_between(q.P,q.ci95Lower,q.ci95Upper,color=color,alpha=.09,zorder=1)
        def end(ax):
            ax.legend(fontsize=11,loc='best',ncol=2,framealpha=.92)
        fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,'等率条件だけを大きく比較する：97ページ版の再作図',fontsize=21)
        texts=[
            'λ₁:λ₂=1:1、μ₁:μ₂=1:1だけを掲載。1ページに大きなグラフ1つ。\n以前の6分割図から、ER4とER8、SF4とSF8、Φ、network、介入モデルの比較へ組み替えた。',
            '元の97ページ版と同じN100000・初期非observer100人・100回平均。\nP=0〜0.99を0.01刻み。SIR μ=1、SPIR μ₁=μ₂=1。各Pに合わせて感染率λを逆算。',
            '検知したIも介入対象。observer自身の発症でも発動し、隔離・回復後も監視を継続。\n隔離P/Iも進行してR∞へ入る。モデル1/2/3の規則は変更していない。',
            '色は比較する条件、破線・丸はSIR、実線はSPIR。薄い帯は固定graph・配置での平均の95％区間。\n各図は100点の既存の実測平均を結んだもの。新しい感染simulationは実行していない。',
            '前半：ER同士/SF同士の次数比較。中盤：Φごとの比較とER/SF比較。\n後半：介入モデル・拡大図。末尾にΦ=0.1のER/SF比較・介入モデル比較を追加。']
        y=.82
        for text in texts:fig.text(.06,y,text,fontsize=12,va='top',linespacing=1.7);y-=.14
        finish(fig,'条件と読み方',True)
        # Same topology family, same phi and policy: distinguish mean degrees by colour.
        for family in ['ER','SF']:
            for policy in POLICIES:
                for phi in [.1,.3,.5]:
                    title=f'{family}同士：平均次数4と8 ／ Φ={phi:g} ／ {NAMES[policy]}'
                    fig,ax=start(title,'色は平均次数。感染力P・observer割合・介入モデルをそろえ、次数による違いを見る。')
                    for g,color in [(family+'4',COLORS[0]),(family+'8',COLORS[1])]:
                        for model in ['SPIR','SIR']:line(ax,get(g,phi,policy,model),color,f'{g} {model}',model)
                    end(ax);finish(fig,title,preview=(family=='ER' and policy=='QUARANTINE' and phi==.3))
        # Each page fixes one graph/policy and compares all original observer fractions.
        for g in ['ER4','ER8','SF4','SF8']:
            for policy in POLICIES:
                title=f'{g}：observer割合Φを比較 ／ {NAMES[policy]}'
                fig,ax=start(title,'色はΦ=0 / 0.1 / 0.3 / 0.5。同じgraphでobserverを増やした場合を比較する。')
                for phi,color in zip([0,.1,.3,.5],COLORS):
                    for model in ['SPIR','SIR']:line(ax,get(g,phi,policy,model),color,f'Φ={phi:g} {model}',model,band=False)
                end(ax);finish(fig,title)
        for degree in [4,8]:
            for policy in POLICIES:
                phi=.3;title=f'ERとSF：平均次数{degree} ／ Φ=0.3 ／ {NAMES[policy]}'
                fig,ax=start(title,'色はnetwork。目標平均次数をそろえ、ERとconfiguration SFの違いを見る。')
                for g,color in [('ER'+str(degree),COLORS[0]),('SF'+str(degree),COLORS[1])]:
                    for model in ['SPIR','SIR']:line(ax,get(g,phi,policy,model),color,f'{g} {model}',model)
                end(ax);finish(fig,title)
        for g in ['ER4','ER8','SF4','SF8']:
            title=f'{g}：3つの介入モデルを比較 ／ Φ=0.3'
            fig,ax=start(title,'色は介入モデル。モデル1＝全隣人隔離、モデル2＝50％隔離、モデル3＝累積忠告。')
            for i,(policy,color) in enumerate(zip(POLICIES,COLORS),1):
                for model in ['SPIR','SIR']:line(ax,get(g,.3,policy,model),color,f'モデル{i} {model}',model,band=False)
            end(ax);finish(fig,title)
        for g in ['ER4','ER8']:
            title=f'拡大：{g}のΦ比較 ／ モデル1：全隣人隔離'
            fig,ax=start(title,'P≤0.7に拡大。全てのΦ=.1/.3/.5の曲線を残し、縦軸だけ実測範囲に合わせる。',zoom=True)
            upper=.001
            for phi,color in zip([.1,.3,.5],COLORS):
                for model in ['SPIR','SIR']:
                    q=get(g,phi,'QUARANTINE',model);q=q[q.P<=.7]
                    upper=max(upper,float(q.ci95Upper.max()))
                    line(ax,q,color,f'Φ={phi:g} {model}',model,marker=5)
            ax.set_ylim(0,min(1,upper*1.1));end(ax);finish(fig,title)
        # Append matching phi=.1 comparisons, keeping the existing graph-page order.
        for degree in [4,8]:
            for policy in POLICIES:
                phi=.1;title=f'ERとSF：平均次数{degree} ／ Φ=0.1 ／ {NAMES[policy]}'
                fig,ax=start(title,'Φ=0.3の比較と同じ描き方。observer割合だけを0.1にしてERとSFを比較する。')
                for g,color in [('ER'+str(degree),COLORS[0]),('SF'+str(degree),COLORS[1])]:
                    for model in ['SPIR','SIR']:line(ax,get(g,phi,policy,model),color,f'{g} {model}',model)
                end(ax);finish(fig,title,preview=(degree==4 and policy=='QUARANTINE'))
        for g in ['ER4','ER8','SF4','SF8']:
            title=f'{g}：3つの介入モデルを比較 ／ Φ=0.1'
            fig,ax=start(title,'Φ=0.3の比較と同じ描き方。observer割合だけを0.1にして3介入モデルを比較する。')
            for i,(policy,color) in enumerate(zip(POLICIES,COLORS),1):
                for model in ['SPIR','SIR']:line(ax,get(g,.1,policy,model),color,f'モデル{i} {model}',model,band=False)
            end(ax);finish(fig,title)
    pd.DataFrame(pages).to_csv(OUT/'page_index.csv',index=False)
    import subprocess
    count=int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={pdfpath}',f'-sPDFFile={pdfpath}',
          '-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())
    assert count==len(pages)==53
    assert all('Φ=0.1' in p['title'] for p in pages[43:])
    (OUT/'verification.json').write_text(json.dumps(dict(complete=True,pdf=str(pdfpath),pages=count,
      source=str(SOURCE/'results.csv'),source_csv_sha256=sha(SOURCE/'results.csv'),selected_conditions=len(d),
      N=100000,initial=100,runs=100,lambdaRatio=1,muRatio=1,new_simulations=0,
      pdf_sha256=sha(pdfpath),report_source_sha256=sha(__file__)),ensure_ascii=False,indent=2)+'\n')
    print(pdfpath,flush=True)


if __name__=='__main__':main()
