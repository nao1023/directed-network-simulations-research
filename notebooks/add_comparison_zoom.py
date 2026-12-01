"""Zoom P<=0.5 where every curve is below 20%, retaining full-range plots. No simulations."""
from pathlib import Path
import hashlib,json,shutil,subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import fontManager,FontProperties

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'out/comprehensive_sir_spir_20261029'


def pages(path):
    return int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={path}',f'-sPDFFile={path}',
        '-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())


def main():
    d=pd.read_csv(OUT/'results.csv');assert len(d)==5880
    index=pd.read_csv(OUT/'page_index.csv');index=index[index.kind.ne('zoom')]
    font='/System/Library/Fonts/Supplemental/Arial Unicode.ttf';fontManager.addfont(font)
    plt.rcParams.update({'font.family':FontProperties(fname=font).get_name(),'font.size':9})
    target=OUT/'SIR_SPIR_ER_SF_comprehensive_ja.pdf';backup=OUT/'SIR_SPIR_ER_SF_before_zoom.pdf'
    if not backup.exists():shutil.copy2(target,backup)
    original=pages(backup);selected=[]
    names={'QUARANTINE':'モデル1：全隣人隔離','HALF_QUARANTINE':'モデル2：50%隣人隔離','ADVICE':'モデル3：忠告の累積半減'}
    # Common low-P window, with all seven curves retained (no selection by curve ordering).
    for key,q in d[d.phi.gt(0)&d.P.le(.5)].groupby(['graph','phi','policy'],sort=True):
        if q.ci95Upper.max()<=.20:selected.append((key,q))
    if not selected:print('No zoom plots meet the 20% rule.');return
    appendix=OUT/'low_infection_zoom_ja.pdf';rows=[]
    with PdfPages(appendix) as pdf:
        for offset,((graph,phi,policy),q) in enumerate(selected,1):
            upper=float(q.ci95Upper.max())*1.12
            fig,axes=plt.subplots(2,3,figsize=(11.7,8.3),sharex=True,sharey=True)
            title=f'拡大：{graph} ／ Φ={phi:g} ／ {names[policy]}'
            fig.text(.065,.95,title,fontsize=15,va='top')
            fig.text(.065,.89,f'この図はP=0〜0.5の低感染力側を、縦軸0〜{upper:.4f}へ拡大した補助図です。P=0.99までの全体図も前に掲載しています。\n黒破線SIR・実線SPIR、各条件100回、初期100人。薄い帯は平均の95%区間。数値の臨界点を推定する図ではありません。\n選択基準：同じgraph・Φ・介入の全7曲線について、P≤0.5の95%区間上端が0.20以下。曲線の順序による選別はしません。',fontsize=9,va='top',linespacing=1.5)
            fig.subplots_adjust(left=.08,right=.98,bottom=.10,top=.73,hspace=.35,wspace=.16)
            for i,lr in enumerate([1,2]):
                for j,mr in enumerate([1,2,3]):
                    ax=axes[i,j]
                    for model,color,style in [('SIR','black','--'),('SPIR',['#2068c8','#d7651a','#17835b'][j],'-')]:
                        s=q[q.model.eq(model)]
                        if model=='SPIR':s=s[s.lambdaRatio.eq(lr)&s.muRatio.eq(mr)]
                        s=s.sort_values('P');assert len(s)==11
                        ax.plot(s.P,s.meanRinf,color=color,ls=style,lw=1.4,marker='o',markersize=2,label=model)
                        ax.fill_between(s.P,s.ci95Lower,s.ci95Upper,color=color,alpha=.12)
                    ax.set(title=f'λ₁:λ₂={lr}:1 ／ μ₁:μ₂={mr}:1',xlim=(0,.5),ylim=(0,upper))
                    ax.grid(ls=':',alpha=.35);ax.legend(frameon=False,fontsize=8)
                    if i==1:ax.set_xlabel('介入前の1辺感染確率 P')
                    if j==0:ax.set_ylabel('平均R∞（拡大）')
            page=original+offset;fig.text(.97,.015,str(page),ha='right',fontsize=8)
            pdf.savefig(fig);fig.savefig(OUT/f'figures/page_{page:03d}_zoom.png',dpi=110);plt.close(fig)
            rows.append(dict(page=page,title=title,kind='zoom'))
    merged=OUT/'comprehensive_zoom.tmp.pdf'
    subprocess.run(['/usr/local/bin/gs','-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite','-dAutoRotatePages=/None',
        f'-sOutputFile={merged}',str(backup),str(appendix)],check=True)
    count=original+len(rows);assert pages(merged)==count;merged.replace(target)
    pd.concat([index,pd.DataFrame(rows)],ignore_index=True).to_csv(OUT/'page_index.csv',index=False)
    for name in ['verification.json','RUN_STATUS.json']:
        path=OUT/name;record=json.loads(path.read_text());record['pdf_pages']=count
        if name=='verification.json':record.update(pdf_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),zoom_pages=len(rows),zoom_rule='all upper 95% bounds <=0.20, all 7 curves over the common window P<=0.5; full-range pages retained')
        path.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
    print(f'Added {len(rows)} zoom pages; final PDF {count} pages.');print(target)


if __name__=='__main__':main()
