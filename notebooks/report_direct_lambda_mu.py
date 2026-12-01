"""Readable direct-rate report: real lambda1/mu1 axes, observed counts, finite-size limits."""
from pathlib import Path
from datetime import datetime
import hashlib,json,subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'out/direct_lambda_mu_spread_20261103'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wilson(k,n):
    p=k/n;den=1+1.96**2/n;c=(p+1.96**2/(2*n))/den
    h=1.96*np.sqrt(p*(1-p)/n+1.96**2/(4*n*n))/den
    return max(0,c-h),min(1,c+h)


def main():
    assert (OUT/'COMPLETE').exists() and (OUT/'interior_refinement/COMPLETE').exists()
    for name,h in json.loads((OUT/'source_manifest.json').read_text()).items():
        assert sha(ROOT/name)==h and sha(OUT/'source_snapshot'/name)==h
    sources=['raw.csv','interior_refinement/raw.csv']
    raw=pd.concat([pd.read_csv(OUT/p) for p in sources],ignore_index=True)
    plans=pd.concat([pd.read_csv(OUT/'plan.csv'),pd.read_csv(OUT/'interior_refinement/plan.csv')])
    assert len(raw)==int(plans.runs.sum())==165000
    assert raw.groupby('id').size().eq(200).all() and len(raw.groupby('id'))==len(plans)
    assert (raw.recovered+raw.Sfinal+raw.Pfinal+raw.Ifinal==raw.N).all()
    assert raw.Pfinal.eq(0).all() and raw.Ifinal.eq(0).all()
    assert raw.loc[raw.model=='SIR','infectedObservers'].eq(0).all()
    assert raw.groupby(['N','graph','phi','P','run']).initialNode.nunique().max()==1
    for (n,g,phi),z in raw.groupby(['N','graph','phi']):
        obs=np.frombuffer((OUT/f'networks/obs_N{n}_g{g}_f{phi}.bin').read_bytes(),dtype='u1')
        assert len(obs)==n and obs.sum()==round(n*phi) and not obs[z.initialNode.to_numpy()].any()
    reconstructed=1-raw.mu1/(raw.mu1+raw.lambda1)/(1+raw.lambda2)
    assert max(abs(reconstructed-raw.P))<1e-9
    validation=pd.read_csv(OUT/'weighted_validation.csv')
    assert len(validation)==26 and ((validation.sampleMean-validation.exactMean).abs()<=6*validation.standardError+.003).all()
    group=['N','phi','P','model','mu1','lambda1']
    def summarize(keys):
        rows=[]
        for key,z in raw.groupby(keys):
            row=dict(zip(keys,key));n=int(z.N.iloc[0]);count=len(z)
            row.update(runs=count,lambda2=z.lambda2.iloc[0],meanR=z.recovered.mean(),medianR=z.recovered.median(),meanFraction=z.recovered.mean()/n)
            for percent in [1,5,10]:
                big=z.recovered>=np.ceil(percent*n/100);k=int(big.sum());lo,hi=wilson(k,count)
                row.update({f'count{percent}':k,f'prob{percent}':k/count,f'lower{percent}':lo,f'upper{percent}':hi})
            big=z.recovered>=np.ceil(.05*n)
            row['conditionalMeanR']=z.loc[big,'recovered'].mean() if big.any() else np.nan
            rows.append(row)
        return pd.DataFrame(rows)
    summary=summarize(group);bygraph=summarize(group+['graph'])
    summary.to_csv(OUT/'summary.csv',index=False);bygraph.to_csv(OUT/'summary_by_graph.csv',index=False)
    assert summary.runs.eq(600).all()
    def get(n,phi,model='SIR',mu=1,l=0,frame=summary):
        z=frame[(frame.N==n)&np.isclose(frame.phi,phi)&(frame.model==model)&np.isclose(frame.mu1,mu)&np.isclose(frame.lambda1,l,rtol=1e-8,atol=1e-12)]
        assert len(z)==1,(n,phi,model,mu,l,len(z));return z.iloc[0]
    def endpoint(phi):
        p=.55 if phi==.5 else .35
        return p/(1-p)
    def focus(phi):return .012 if phi==.5 else .00535
    keyrows=[]
    for phi in [.3,.5]:
        for n in [2000,8000,32000]:
            for label,model,mu,l in [('SIR','SIR',1,0),('SPIR：両感染率が正','SPIR',.01,focus(phi)),('SPIR：λ₂=0','SPIR',1,endpoint(phi))]:
                z=get(n,phi,model,mu,l)
                keyrows.append(dict(condition=label,**z.to_dict()))
    pd.DataFrame(keyrows).to_csv(OUT/'key_comparison.csv',index=False)
    font=FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family':font.get_name(),'font.size':10,'pdf.fonttype':42,'axes.unicode_minus':False})
    output=OUT/'SPIR_spread_direct_lambda_mu_ja.pdf';pages=[]
    def start(title,text='',rows=1,cols=1):
        fig=plt.figure(figsize=(12.8,8.5));fig.text(.06,.95,title,fontsize=18)
        fig.text(.06,.84,text,fontsize=11,linespacing=1.5)
        axes=fig.subplots(rows,cols,squeeze=False,gridspec_kw=dict(left=.09,right=.95,bottom=.12,top=.73,wspace=.27,hspace=.45))
        return fig,axes
    def save(pdf,fig,title):
        pages.append(dict(page=len(pages)+1,title=title));fig.text(.06,.035,f'ER4・初期1人・モデル1の再検証。各条件200試行×3graph＝600試行。  {len(pages)}',fontsize=9)
        pdf.savefig(fig)
        if len(pages) in [1,4,5,6]:fig.savefig(OUT/f'preview_{len(pages):02d}.png',dpi=95)
        plt.close(fig)
    with PdfPages(output) as pdf:
        fig,axes=start('知りたいこと：SIRが広がりにくい条件でSPIRは広がるか？',
            '下図は32,000ノードで、最終感染人数が1,600人以上（全体の5％）になった試行数。各条件600試行。\n'
            'SIRとφ・Pを同じにし、SPIRのμ₁・λ₁を変えた。棒の上に実際の回数を表示する。',1,2)
        for ax,phi in zip(axes.flat,[.3,.5]):
            z=[get(32000,phi),get(32000,phi,'SPIR',.01,focus(phi)),get(32000,phi,'SPIR',1,endpoint(phi))]
            ax.bar(['SIR','SPIR\nλ₁・λ₂とも正','SPIR\nλ₂=0'],[x.count5 for x in z],color=['#555555','#d55e00','#0072b2'])
            ax.set_ylabel('1,600人以上に広がった回数／600回');ax.set_ylim(0,max(30,max(x.count5 for x in z)*1.3))
            for j,x in enumerate(z):ax.text(j,x.count5+2,f'{int(x.count5)}/600',ha='center',fontsize=14)
            ax.set_title(f'φ={phi}、P={.55 if phi==.5 else .35}')
        fig.text(.06,.075,'有限サイズで「大きく広がる試行が増えるか」を調べた結果です。無限サイズの転移点の証明とは区別します。',fontsize=10)
        save(pdf,fig,'先に結果：大きく広がった回数')

        fig=plt.figure(figsize=(12.8,8.5));fig.text(.06,.94,'モデル1・2・3は何が違うか',fontsize=20)
        body=(
            '共通：observerは隣の人がIになるか、自分自身がIになった瞬間に作動します。P状態は認識しません。\n'
            '自分自身は必ず隔離します。隣のIがきっかけなら、そのIを除いた隣人が対象です。\n'
            '自分自身の発症がきっかけなら、隣人全員が対象です。\n\n'
            'モデル1：対象の隣人を全員、必ず隔離する。\n'
            '  Sなら感染を受けなくなる。P/Iなら他人へうつせなくなるが、病気は進んで最後はRになる。\n\n'
            'モデル2：対象の隣人を、1人ずつ50％の確率で隔離する。\n'
            '  隣人のちょうど半分を選ぶのではなく、それぞれ独立に抽選する。\n'
            '  別のIを認識して再び作動したら、まだ隔離されていない隣人について再抽選する。\n'
            '  ある人が対象として2回抽選されれば、少なくとも1回隔離される確率は75％。\n\n'
            'モデル3：対象の隣人を隔離せず、忠告する。\n'
            '  忠告を受けた人への感染率が半分。2回なら元の1/4、3回なら1/8になる。\n'
            '  その人から他人へうつす率を直接下げる設定ではない。\n'
            '  すでにP/Iなら、その感染を取り消す効果はなく、そこからの感染も直接は止めない。\n\n'
            '隔離・回復後もobserverの監視は続く。新しいIの認識や自身の発症で再び作動する。\n'
            '今回のμ₁・λ₁走査に使用したのはモデル1。他の2モデルの計算結果としては扱わない。'
        )
        fig.text(.06,.16,body,fontsize=12,linespacing=1.6);save(pdf,fig,'3モデルの詳しい説明')

        fig=plt.figure(figsize=(12.8,8.5));fig.text(.06,.94,'今回どう変えたか：μ₁とλ₁をそのまま指定',fontsize=20)
        body=(
            'λ₁：P状態の人が隣人にうつす速さ。μ₁：P状態からI状態へ進む速さ（平均待ち時間1/μ₁）。\n'
            'μ₁は0.01〜100、λ₁は0〜100の複数の実数値を直接指定した。図に補助変数は使わない。\n'
            'φ・Pは以前と同じ2条件に固定。μ₂=1。初期は非observerの1人：SIRはI、SPIRはP。\n\n'
            '同じPを保つため、λ₂を次の式で調整する。'
        )
        fig.text(.06,.70,body,fontsize=12,linespacing=1.7)
        fig.text(.09,.59,r'$\lambda_2=\left[P-\lambda_1/(\lambda_1+\mu_1)\right]/(1-P)$',fontsize=20)
        fig.text(.06,.12,
            'λ₂は負にできない。指定できる範囲は λ₁ ≤ μ₁ P/(1−P)。範囲外は灰色にして計算しない。\n'
            '8,000ノードでは広い格子を測定。端点近くは追加測定し、2,000・32,000ノードでも確認。\n'
            'すべて各条件600試行。新しい乱数で計算し、元の結果を図だけ変えたものではない。\n'
            '主計算143,400試行＋端点手前の追加21,600試行＝165,000試行。\n\n'
            '大きな感染の主基準は全体の5％。N=2,000なら100人、8,000なら400人、32,000なら1,600人。\n'
            '1％・10％基準、最終人数の平均・中央値・大きく広がった場合の平均もCSVに保存。\n'
            '独立CTMCの26条件・26万試行と照合し、感染候補の帳簿・人数保存・初期配置・Pの一致を確認。\n'
            'ネットワークの実測平均次数と最大連結成分も確認。詳細はnetwork_audit.csv。\n'
            '端点の小数丸めで停止した最初の実行は別保存し、正しい精度で計算し直した。部分結果は混ぜない。',fontsize=12,linespacing=1.65)
        save(pdf,fig,'直接変えた率・固定条件・判定基準')

        mus=[.01,.03,.1,.3,1,3,10,30,100]
        lambdas=[0,.0001,.0003,.001,.003,.01,.03,.1,.3,.5,1,3,10,30,100]
        cmap=plt.get_cmap('YlOrRd').copy();cmap.set_bad('#cccccc')
        for phi,p in [(.3,.35),(.5,.55)]:
            sir=get(8000,phi)
            fig,axes=start(f'λ₁・μ₁の地図：φ={phi}、P={p}、8,000ノード',
                f'各マスは「最終400人以上に広がった回数／600試行」の分子。SIRは {int(sir.count5)}/600回。\n'
                '横軸はλ₁、縦軸はμ₁の実際の値。灰色は設定不可。色の目盛りは回数で、分母は600回。')
            a=np.full((len(mus),len(lambdas)),np.nan)
            for i,mu in enumerate(mus):
                for j,l in enumerate(lambdas):
                    if l/(l+mu)<=p+1e-12:a[i,j]=get(8000,phi,'SPIR',mu,l).count5
            fig.subplots_adjust(bottom=.20)
            ax=axes[0,0];im=ax.imshow(a,origin='lower',aspect='auto',vmin=0,vmax=100,cmap=cmap)
            for i in range(len(mus)):
                for j in range(len(lambdas)):
                    ax.text(j,i,'×' if np.isnan(a[i,j]) else str(int(a[i,j])),ha='center',va='center',fontsize=9,
                            color='white' if np.isfinite(a[i,j]) and a[i,j]>320 else 'black')
            ax.set_xticks(range(len(lambdas)));ax.set_xticklabels([f'{x:g}' for x in lambdas],rotation=35,ha='right')
            ax.set_yticks(range(len(mus)));ax.set_yticklabels([f'{x:g}' for x in mus]);ax.set_xlabel('λ₁（P期にうつす速さ）');ax.set_ylabel('μ₁（PからIへ進む速さ）')
            fig.colorbar(im,ax=ax,label='400人以上に広がった回数／600試行',pad=.02)
            fig.text(.06,.075,'列・行は読みやすさのため等間隔です。間隔の長さは率の差を表しません。未測定点の補間はしていません。',fontsize=10)
            save(pdf,fig,f'λ1・μ1の地図：φ={phi}')

        fig,axes=start('ノード数を増やしても広がるか：2,000 → 8,000 → 32,000',
            '左：全体の5％以上に広がった割合とWilson95％区間。右：最終感染割合の平均。\n'
            '各線はμ₁・λ₁を固定。同じφ・PのままNを変える。確率や割合が下がる場合もそのまま示す。',2,2)
        for row,phi in enumerate([.3,.5]):
            for model,mu,l,label,color in [('SIR',1,0,'SIR','black'),('SPIR',.01,focus(phi),'SPIR：両感染率が正','#d55e00'),
                    ('SPIR',1,endpoint(phi),'SPIR：λ₂=0','#0072b2')]:
                vals=[get(n,phi,model,mu,l) for n in [2000,8000,32000]]
                axes[row,0].errorbar([2000,8000,32000],[v.prob5 for v in vals],yerr=[[v.prob5-v.lower5 for v in vals],[v.upper5-v.prob5 for v in vals]],fmt='o-',capsize=3,color=color,label=label)
                axes[row,1].plot([2000,8000,32000],[v.meanFraction for v in vals],'o-',color=color,label=label)
            for col in [0,1]:axes[row,col].set_xscale('log');axes[row,col].set_xticks([2000,8000,32000]);axes[row,col].set_xticklabels(['2,000','8,000','32,000']);axes[row,col].set_xlabel('ノード数');axes[row,col].set_title(f'φ={phi}、P={.55 if phi==.5 else .35}');axes[row,col].legend(fontsize=8);axes[row,col].grid(alpha=.2)
            axes[row,0].set_ylabel('全体の5％以上に広がる割合');axes[row,1].set_ylabel('最終感染割合の平均')
        save(pdf,fig,'3つのノード数での比較')

        fig,axes=start('「広がった」の基準を変えても違いは見えるか',
            '32,000ノード。1％は320人、5％は1,600人、10％は3,200人。分母は各条件600試行。\n'
            '小さい感染の増加と、全体の大きな割合を占める感染の増加を区別する。',1,2)
        for ax,phi in zip(axes.flat,[.3,.5]):
            for offset,model,mu,l,label,color in [(-.22,'SIR',1,0,'SIR','black'),(0,'SPIR',.01,focus(phi),'SPIR：両感染率が正','#d55e00'),(.22,'SPIR',1,endpoint(phi),'SPIR：λ₂=0','#0072b2')]:
                z=get(32000,phi,model,mu,l);vals=[z[f'count{k}'] for k in [1,5,10]]
                ax.bar(np.arange(3)+offset,vals,width=.22,color=color,label=label)
                for j,v in enumerate(vals):ax.text(j+offset,v+1,str(int(v)),ha='center',fontsize=9)
            ax.set_xticks(range(3));ax.set_xticklabels(['320人以上','1,600人以上','3,200人以上']);ax.set_title(f'φ={phi}、P={.55 if phi==.5 else .35}');ax.set_ylabel('該当する試行数／600');ax.legend(fontsize=8)
        save(pdf,fig,'感染人数の基準ごとの確認')

        fig,axes=start('λ₂が正のまま、端点の手前を詳しく確認',
            'φ=0.5、P=0.55、μ₁=0.01。横軸はλ₁そのもの。λ₁を増やすと、Pを保つためλ₂を小さくする。\n'
            '追加条件は新しい結果を見た後に計画し、計算前に予想を保存。これも探索的な検証として区別する。',1,2)
        for ax,n in zip(axes.flat,[8000,32000]):
            s=summary[(summary.N==n)&(summary.phi==.5)&(summary.model=='SPIR')&np.isclose(summary.mu1,.01)&(summary.lambda1>=.0099)].sort_values('lambda1')
            ax.errorbar(s.lambda1,s.prob5,yerr=[s.prob5-s.lower5,s.upper5-s.prob5],fmt='o-',capsize=4,color='#d55e00')
            ax.axhline(get(n,.5).prob5,color='black',ls='--',label='SIR');ax.set_xlabel('λ₁');ax.set_ylabel('全体の5％以上に広がる割合');ax.set_title(f'N={n:,}');ax.legend();ax.grid(alpha=.2)
            for z in s.itertuples():ax.annotate(f'λ₂={z.lambda2:.3g}',(z.lambda1,z.prob5),xytext=(0,9),textcoords='offset points',ha='center',fontsize=8)
        save(pdf,fig,'端点手前の実測')

        fig=plt.figure(figsize=(12.8,8.5));fig.text(.06,.94,'判断と、残っている限界',fontsize=20)
        s=get(32000,.5);a=get(32000,.5,'SPIR',.01,.012);e=get(32000,.5,'SPIR',1,endpoint(.5))
        earlier=get(32000,.5,'SPIR',.01,.01)
        body=(
            'φ=0.5、P=0.55、N=32,000、初期1人：\n'
            f'  SIR：平均{s.meanR:.2f}人、1,600人以上は {int(s.count5)}/600試行。\n'
            f'  SPIR μ₁=.01、λ₁=.012、λ₂={a.lambda2:.6f}：平均{a.meanR:.2f}人、{int(a.count5)}/600試行。\n'
            f'  SPIR λ₂=0の端点：平均{e.meanR:.2f}人、{int(e.count5)}/600試行。\n\n'
            '確認できたこと：\n'
            '・同じφ・Pでも、μ₁・λ₁の組み合わせによってSIRより大きく広がる試行が増える。\n'
            '・λ₂=0だけでなく、λ₁・λ₂が両方正の条件でも観測された。\n'
            '・一方、広い領域で必ず広がるわけではない。φ=.3、P=.35では今回の範囲で広がりが小さい。\n\n'
            '断定しないこと：\n'
            f'・以前の例 μ₁=.01、λ₁=.01 はN=32,000で5％以上が{int(earlier.count5)}/600回。\n'
            '  ノード数を増やすと頻度が下がるため、この例だけで無限サイズでも広がるとは言えない。\n'
            '・大きいNでも観測されたことは、無限サイズの転移点の移動を証明するものではない。\n'
            '・SIRで0回でも真の確率0を意味しない。600試行で0回のWilson95％上限は約0.64％。\n'
            '・3graphだけであり、graph間変動や多数条件の探索も考慮する必要がある。\n'
            '・初期IのSIRと初期PのSPIRという、現在の定義での比較である。\n\n'
            '次は、この広がる領域でφを固定しPを細かく走査し、さらに複数Nで境目の収束を調べる。'
        )
        fig.text(.06,.14,body,fontsize=12,linespacing=1.6);save(pdf,fig,'結論と有限サイズの限界')

    count=int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={output}',f'-sPDFFile={output}','-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())
    assert count==len(pages)
    pd.DataFrame(pages).to_csv(OUT/'page_index.csv',index=False)
    for name in ['notebooks/prepare_direct_rate_plan.py','notebooks/report_direct_lambda_mu.py']:
        target=OUT/'source_snapshot'/name;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes((ROOT/name).read_bytes())
    result=dict(completed_at=datetime.now().astimezone().isoformat(),production_runs=len(raw),validation_runs=260000,
        pdf=str(output),pages=count,pdf_sha256=sha(output),raw_sha256={name:sha(OUT/name) for name in sources},
        graph_sha256={p.name:sha(p) for p in (OUT/'networks').glob('*.bin')},source_sha256={p.relative_to(OUT/'source_snapshot').as_posix():sha(p) for p in (OUT/'source_snapshot').rglob('*') if p.is_file()},
        state_conservation_checked=True,parameter_feasibility_checked=True,matched_P_checked=True,initial_eligibility_checked=True,
        incomplete_first_attempt='archived, never included in summaries',finite_size_limitations=True)
    (OUT/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
    (OUT/'README.md').write_text('# μ1・λ1を直接動かしたSPIRの広がり検証\n\n'
        'SPIR_spread_direct_lambda_mu_ja.pdf: 説明付き9ページ、モデル1/2/3の説明を含む。\n'
        '今回の実験はモデル1のみ。初期1人、SIR I／SPIR P、固定φ/P=(.3,.35),(.5,.55)。\n'
        'N8000で実際のλ1・μ1の格子を測定、N2000/32000で指定条件を確認。各セル600試行。\n'
        '主計算143400、適応的追加21600。独立CTMC検証260000は別枠。\n'
        'summary.csv/summary_by_graph.csv、key_comparison.csv、raw.csv、interior_refinement/raw.csv。\n'
        '大きな感染の主基準は5％、1％と10％も保存。有限サイズの現象を無限サイズの転移点と混同しない。\n'
        '予想、計画、生データ、source snapshot、hash、ネットワーク監査を保存。\n')
    print(json.dumps(dict(pdf=str(output),pages=count,runs=len(raw),N32000_SIR_count5=int(s.count5) if isinstance(s,pd.Series) else int(get(32000,.5).count5),
        N32000_interior_count5=int(a.count5),N32000_interior_meanR=float(a.meanR)),ensure_ascii=False))


if __name__=='__main__':main()
