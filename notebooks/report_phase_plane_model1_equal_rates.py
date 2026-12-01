"""Only model1 and equal-rate plots from completed original-scale data."""
from pathlib import Path
import os,json,hashlib
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from original_scale_phase_report import heat
from original_scale_phase_plane import crossing,pdf_count

SOURCE=ROOT/'out/phase_plane_original_n100000_20261104'
OUT=ROOT/'out/phase_plane_model1_equal_rates_20261105'


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    OUT.mkdir(exist_ok=True)
    assert json.loads((SOURCE/'PUBLISHED.json').read_text())['complete']
    d=pd.read_csv(SOURCE/'results.csv')
    d=d[(d.lambdaRatio==1)&(d.muRatio==1)&((d.policy=='QUARANTINE')|((d.phi==0)&(d.policy=='NONE')))].copy()
    assert len(d)==8000 and d.N.eq(100000).all() and d.initial.eq(100).all() and d.runs.eq(100).all()
    assert d[d.phi>0].policy.eq('QUARANTINE').all()
    assert d.groupby(['graph','phi','model']).size().eq(100).all()
    assert np.allclose(d.mu1,1) and np.allclose(d.mu2,1)
    assert np.allclose(d[d.model=='SPIR'].lambda1,d[d.model=='SPIR'].lambda2)
    d.to_csv(OUT/'selected_results.csv',index=False)
    plt.rcParams.update({'font.family':FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf').get_name(),
                         'font.size':12,'axes.unicode_minus':False,'pdf.fonttype':42})
    pages=[];target=OUT/'P_phi_model1_equal_rates_ja.pdf'
    with PdfPages(target) as pdf:
        def finish(fig,title,preview=False):
            pages.append(dict(page=len(pages)+1,title=title))
            fig.text(.96,.025,str(len(pages)),ha='right',fontsize=10)
            pdf.savefig(fig)
            if preview:fig.savefig(OUT/f'preview_{len(pages):03d}.png',dpi=110)
            plt.close(fig)
        for metric,label in [('meanRinf','平均最終感染者割合 R∞'),('major5','大流行確率 Pr(R∞≥5%)'),('conditionalR5','大流行時の平均R∞')]:
            for g in ['ER4','ER8','SF4','SF8']:
                fig,axs=plt.subplots(1,2,figsize=(11.7,8.3))
                fig.subplots_adjust(top=.76,bottom=.13,left=.08,right=.88,wspace=.30)
                title=f'{g} ／ モデル1 ／ λ比1:1・μ比1:1 ／ {label}'
                fig.text(.04,.95,title,fontsize=17,va='top')
                fig.text(.04,.87,'N=100,000、初期非observer100人、各点100回平均。横軸P、縦軸Φ、色は0〜1で共通。\n検知したIも含めて自身と全隣人を隔離。Φ=0は介入なし。白は条件付き大流行0回で未定義。',fontsize=10,va='top',linespacing=1.7)
                for ax,model in zip(axs,['SIR','SPIR']):im=heat(ax,d[(d.graph==g)&(d.model==model)],metric,model)
                fig.colorbar(im,cax=fig.add_axes([.93,.2,.018,.48]));finish(fig,title,preview=(g=='ER4' and metric=='meanRinf'))
        for g in ['ER4','ER8','SF4','SF8']:
            q=d[d.graph==g];s=q[q.model=='SIR'][['phi','P','meanRinf']].rename(columns={'meanRinf':'sir'})
            z=q[q.model=='SPIR'].merge(s,on=['phi','P']);z['difference']=z.meanRinf-z.sir
            a=z.pivot(index='phi',columns='P',values='difference').sort_index().sort_index(axis=1)
            xs=a.columns.to_numpy();ys=a.index.to_numpy()
            fig,ax=plt.subplots(figsize=(11.7,8.3));fig.subplots_adjust(top=.77,bottom=.13,right=.87,left=.1)
            title=f'{g} ／ モデル1 ／ λ比1:1・μ比1:1 ／ SPIR−SIR'
            fig.text(.04,.95,title,fontsize=18,va='top')
            fig.text(.04,.87,'色は平均最終感染者割合の差。赤：SPIRが大きい、青：SPIRが小さい。全図−1〜1で共通。\nN=100,000、初期100人、100回平均。点推定の色だけで有意差と判断しない。',fontsize=10,va='top',linespacing=1.7)
            im=ax.pcolormesh(np.r_[0,(xs[:-1]+xs[1:])/2,1],np.r_[0,(ys[:-1]+ys[1:])/2,.95],a.to_numpy(),
                             cmap='RdBu_r',vmin=-1,vmax=1,shading='flat',rasterized=True)
            ax.set(xlabel='P（無介入の1辺感染確率）',ylabel='Φ（observer割合）',xlim=(0,1),ylim=(0,.95))
            fig.colorbar(im,cax=fig.add_axes([.92,.2,.018,.48]));finish(fig,title)
        for g in ['ER4','ER8','SF4','SF8']:
            fig,axs=plt.subplots(1,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.76,bottom=.13,wspace=.3)
            title=f'{g} ／ モデル1 ／ λ比1:1・μ比1:1 ／ 境界の比較'
            fig.text(.04,.95,title,fontsize=18,va='top')
            fig.text(.04,.87,'左：平均R∞=1%。右：Pr(R∞≥5%)=10%。最初の上向きcrossing。\nP=.01刻み実測点間の線形補間で、無限サイズの臨界点とは区別。未到達は空白。',fontsize=10,va='top',linespacing=1.7)
            for ax,(metric,level,label) in zip(axs,[('meanRinf',.01,'平均R∞=1%'),('major5',.1,'大流行確率=10%')]):
                for model,color in [('SIR','black'),('SPIR','#0072b2')]:
                    xy=[]
                    for phi,q in d[(d.graph==g)&(d.model==model)].groupby('phi'):
                        q=q.sort_values('P');value,*_=crossing(q.P,q[metric],level);xy.append((value,phi))
                    xy=np.array(xy);ax.plot(xy[:,0],xy[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',label=model)
                ax.set(xlabel='操作的な境界P',ylabel='Φ',title=label,xlim=(0,1),ylim=(0,.95));ax.legend();ax.grid(alpha=.2)
            finish(fig,title)
    pd.DataFrame(pages).to_csv(OUT/'page_index.csv',index=False)
    assert pdf_count(target)==len(pages)==20
    (OUT/'verification.json').write_text(json.dumps(dict(complete=True,pdf=str(target),pages=20,N=100000,initial=100,runs=100,
          lambdaRatio=1,muRatio=1,policy='QUARANTINE (NONE only at phi=0)',selected_conditions=8000,new_simulations=0,
          source=str(SOURCE/'results.csv'),source_sha256=sha(SOURCE/'results.csv'),pdf_sha256=sha(target)),ensure_ascii=False,indent=2)+'\n')
    print(target,flush=True)


if __name__=='__main__':main()
