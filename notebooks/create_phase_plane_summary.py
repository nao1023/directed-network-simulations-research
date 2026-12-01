"""Short reading guide, built only from completed and verified phase-plane data."""
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.matplotlib-cache'))
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from phase_plane_study import OUT, GRAPHS, crossing, pdf_count, write, sha
from phase_plane_report import heat, NAMES


def main():
    assert (OUT/'COMPLETED.json').exists()
    for stage in ['maps','density','refine','sizes','rules']:
        assert json.loads((OUT/f'{stage}_VERIFIED.json').read_text())['complete']
    d=pd.read_csv(OUT/'maps_aggregate.csv');boot=pd.read_csv(OUT/'refined_onset_bootstrap.csv')
    plt.rcParams.update({'font.family':FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf').get_name(),'font.size':10,'pdf.fonttype':42})
    target=OUT/'P_phi_read_this_first_ja.pdf';pages=[]
    with PdfPages(target) as pdf:
        def finish(fig,title):
            pages.append(title);fig.text(.96,.02,str(len(pages)),ha='right',fontsize=9);pdf.savefig(fig);plt.close(fig)
        fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,'最初に読む：教授の提案をどう検証したか',fontsize=20)
        texts=[
          '問い①：感染が広がり始める位置がSIR/SPIRで違うのか。\n問い②：位置は同じでも、広がる確率や広がった後の規模が違うだけなのか。',
          '横軸Pは無介入の1辺感染確率。縦軸φはobserverの割合。\n色の濃さは感染の大きさ。SIR/SPIRで同じ色の尺度を使う。',
          '小さく開始：N1000・1graph・20回 → 検証 → N2000・3graph・各30回。\nER/SF、平均次数4/8、3介入、6つのSPIR率比を走査。初期は非observer1人。',
          'さらに境界をP=.01刻みで測定、N1000/2000/8000、初期人数、旧/新隔離規則を確認。\n追加精査はモデル1・λ比/μ比とも1:1。全設定の無限サイズを精査したわけではない。',
          '現在の規則：隣のIを検知すると、そのIも介入対象。自分自身の発症でも介入する。\n隔離P/Iは感染を止めるが進行してR∞へ入る。隔離・回復後もobserverは監視する。',
          '結論は有限サイズの測定として読む。「色の境界＝真の臨界点」ではない。\n全条件の図・生データ・不確かさ・未到達の記録は詳細PDFとCSVへ保存。']
        y=.84
        for t in texts:fig.text(.06,y,t,fontsize=11,va='top',linespacing=1.7);y-=.12
        finish(fig,'問いと検証順序')
        for g in ['ER4','SF4']:
            q=d[(d.graph==g)&((d.policy=='QUARANTINE')|(d.phi==0))&(d.lambdaRatio==1)&(d.muRatio==1)]
            fig,axs=plt.subplots(3,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.80,bottom=.09,hspace=.55,wspace=.28,right=.89)
            fig.text(.04,.95,f'{g}：平均・流行確率・大流行時規模を分けて見る',fontsize=17)
            fig.text(.04,.88,'左SIR、右SPIR。モデル1・率比1:1/1:1、N2000・初期1人。色は全図0〜1。\n上段は平均、中央は5%以上の大流行確率、下段は大流行が起きたときだけの平均規模。白は該当0回。',fontsize=10)
            for i,(metric,label) in enumerate([('meanRinf','全試行平均R∞'),('major5','大流行する確率'),('conditionalR5','大流行時の規模')]):
                for j,model in enumerate(['SIR','SPIR']):
                    im=heat(axs[i,j],q[q.model==model],metric,f'{model}：{label}')
            fig.colorbar(im,cax=fig.add_axes([.93,.2,.015,.5]));finish(fig,f'{g}の色図')
        fig,axs=plt.subplots(2,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.79,bottom=.1,wspace=.28,hspace=.4)
        fig.text(.04,.95,'境界の位置を比較する：モデル1・率比1:1/1:1',fontsize=17)
        fig.text(.04,.88,'実線SPIR／破線SIR。横軸は操作的な境界P、縦軸φ。青は平均R∞=1%、橙は大流行確率10%。\n未到達は線を描かない。粗いP=.05格子の隣接実測点間を補間した線であり、臨界点の証明ではない。',fontsize=10)
        for ax,g in zip(axs.flat,GRAPHS):
            for metric,level,color,label in [('meanRinf',.01,'#0072b2','平均1%'),('major5',.1,'#d55e00','大流行確率10%')]:
                for model in ['SIR','SPIR']:
                    xy=[]
                    q=d[(d.graph==g)&((d.policy=='QUARANTINE')|(d.phi==0))&(d.lambdaRatio==1)&(d.muRatio==1)&(d.model==model)]
                    for phi,z in q.groupby('phi'):
                        z=z.sort_values('P');value,*_=crossing(z.P,z[metric],level);xy.append((value,phi))
                    a=np.array(xy);ax.plot(a[:,0],a[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',ms=3,label=f'{label} {model}')
            ax.set(title=g,xlabel='操作的な境界P',ylabel='φ',xlim=(0,1),ylim=(0,.95));ax.grid(alpha=.2);ax.legend(fontsize=7)
        finish(fig,'境界線')
        fig,axs=plt.subplots(2,3,figsize=(11.7,8.3));fig.subplots_adjust(top=.79,bottom=.12,wspace=.4,hspace=.5,right=.90)
        fig.text(.04,.95,'介入モデルによる違い：ER4、平均R∞',fontsize=17)
        fig.text(.04,.88,'上段SIR、下段SPIR（率比1:1/1:1）。色は0〜1で共通。全率比・全networkは詳細PDF。\nモデル1は全員隔離、モデル2は各隣人50％隔離、モデル3は忠告ごとに受け手の感染率半減。',fontsize=10)
        for j,policy in enumerate(['QUARANTINE','HALF_QUARANTINE','ADVICE']):
            for i,model in enumerate(['SIR','SPIR']):
                q=d[(d.graph=='ER4')&((d.policy==policy)|(d.phi==0))&(d.model==model)&(d.lambdaRatio==1)&(d.muRatio==1)]
                im=heat(axs[i,j],q,'meanRinf',f'{model} モデル{j+1}')
        fig.colorbar(im,cax=fig.add_axes([.93,.2,.015,.5]));finish(fig,'介入モデル比較')
        for definition,q in boot.groupby('definition'):
            fig,ax=plt.subplots(figsize=(11.7,8.3));ax.axis('off')
            fig.text(.04,.95,f'細分化した境界差の確認：{definition}',fontsize=17)
            fig.text(.04,.88,'Δ=SPIR境界−SIR境界。負ならSPIRがより小さいPで基準に届く。N2000、3graph×150回。\npaired階層bootstrap300回。打切りがある場合は、数値を無理に作らず未確定と表示。\n3graphによる探索的・点ごとの区間。無限サイズの臨界点の区間ではない。',fontsize=10)
            rows=[]
            for r in q.itertuples():
                rows.append([r.graph,f'{r.phi:g}',f'{r.delta:.4f}' if np.isfinite(r.delta) else '未到達',
                  f'[{r.lower95:.4f},{r.upper95:.4f}]' if np.isfinite(r.lower95) else '未確定',
                  r.evidence if np.isfinite(r.delta) else 'SIR未到達／SPIR到達'])
            table=ax.table(cellText=rows,colLabels=['graph','φ','Δ','bootstrap95%区間','判定'],bbox=[.04,.1,.92,.65],cellLoc='center')
            table.auto_set_font_size(False);table.set_fontsize(9)
            finish(fig,'境界差 '+definition)
        large=pd.read_csv(OUT/'existing_N100000_fixed_density.csv')
        sizes=pd.read_csv(OUT/('sizes_complete_aggregate.csv' if (OUT/'sizes_complete_aggregate.csv').exists() else 'sizes_aggregate.csv'))
        for metric,level,label in [('meanRinf',.01,'平均R∞=1%'),('major5',.1,'大流行確率10%')]:
            fig,axs=plt.subplots(2,2,figsize=(11.7,8.3));fig.subplots_adjust(top=.76,bottom=.1,wspace=.3,hspace=.4)
            title='人口比0.1%の初期感染：既存10万nodeも参照 ／ '+label
            fig.text(.04,.95,title,fontsize=15)
            fig.text(.04,.87,'N1000/2000/8000は3graph×各80回、初期1/2/8人。N100000は完成済み1graph×100回、初期100人。\nモデル1・率比1:1/1:1。既存32万試行をhash付きで再確認し、新しい独立標本へ混ぜていない。\nN100000は単一graphの補助比較。P=.01幅のbracketを横線で示す。未到達は空白。初期人数もNとともに変わる。',fontsize=9)
            for ax,g in zip(axs.flat,GRAPHS):
                for n,color in [(1000,'#009e73'),(2000,'#0072b2'),(8000,'#d55e00'),(100000,'#cc79a7')]:
                    for model in ['SIR','SPIR']:
                        sub=large[(large.graph==g)&(large.model==model)] if n==100000 else sizes[(sizes.graph==g)&(sizes.N==n)&(sizes.initial==round(n*.001))&(sizes.model==model)]
                        xy=[]
                        for phi,z in sub.groupby('phi'):
                            if not any(abs(phi-f)<1e-6 for f in [.1,.3,.5]):continue
                            z=z.sort_values('P');value,lo,hi,_=crossing(z.P,z[metric],level);xy.append((value,phi,lo,hi))
                        a=np.array(xy);ax.plot(a[:,0],a[:,1],color=color,ls='--' if model=='SIR' else '-',marker='o',ms=3,label=f'N{n} {model}')
                        finite=np.isfinite(a[:,0]);ax.hlines(a[finite,1],a[finite,2],a[finite,3],color=color,alpha=.3)
                ax.set(title=g,xlabel='操作的な境界P',ylabel='φ',xlim=(0,1),ylim=(0,.6));ax.grid(alpha=.2);ax.legend(fontsize=6.5,ncol=2)
            finish(fig,title)
        fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,'この結果からどう結論するか',fontsize=20)
        identified=boot[boot.lower95.notna()]
        lower=int((identified.upper95<0).sum());higher=int((identified.lower95>0).sum());overlap=int(((identified.lower95<=0)&(identified.upper95>=0)).sum())
        lines=[
          f'2定義×4network×5つのφ、計{len(boot)}比較の探索的な区間：\nSPIR境界が低い {lower}件、高い {higher}件、0を含む {overlap}件、区間未確定 {len(boot)-len(identified)}件。\n未確定32件ではSIRが基準未到達・SPIRは到達。差を数値化できないが「差がない」ではない。',
          'これは条件ごと・有限Nの操作的な立ち上がりについての結果。\n未確定の条件を「差がない」と読んではいけない。未到達の条件を転移点0や1とも読まない。',
          'サイズを変えた図、初期人数の感度、引き金I除外/包含の比較は詳細PDFの後半。\n測ったPの範囲とbracket幅を確認し、ずれの方向が残るか、初期条件で動くかを見る。',
          '大きな色の違いでも境界が同じなら、感染規模の違いが中心。\n同じ色の尺度で境界もずれ、反復やNでも残るなら、境界移動の候補として次の精査へ進める。',
          '今回だけで真の無限サイズの転移点移動が確定したとは結論しない。\n3graphのサイズ確認は最大N8000。N100000は既存1graphの補助比較で、SF cutoffや境界基準への依存も残す。']
        y=.84
        for text in lines:fig.text(.06,y,text,fontsize=11,va='top',linespacing=1.7);y-=.145
        finish(fig,'結論の範囲')
    assert pdf_count(target)==len(pages)
    write('summary_pdf_metadata.json',dict(pdf=str(target),pages=len(pages),sha256=sha(target)))
    print(target,flush=True)


if __name__=='__main__':main()
