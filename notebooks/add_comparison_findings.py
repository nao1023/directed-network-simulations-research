"""Append measured findings and the independent self-onset race check to the completed report."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager,FontProperties

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'out/comprehensive_sir_spir_20261029'


def pages(path):
    return int(subprocess.check_output(['/usr/local/bin/gs','-q','-dNODISPLAY',f'--permit-file-read={path}',f'-sPDFFile={path}',
            '-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],text=True).strip())


def main():
    d=pd.read_csv(OUT/'results.csv');assert len(d)==5880
    check=json.loads((OUT/'self_onset_race_check.json').read_text())
    baseline=pd.read_csv(OUT/'baseline_hypothesis_checks.csv');hyp=pd.read_csv(OUT/'prediction_checks.csv')
    font='/System/Library/Fonts/Supplemental/Arial Unicode.ttf';fontManager.addfont(font)
    plt.rcParams['font.family']=FontProperties(fname=font).get_name()
    fig=plt.figure(figsize=(11.7,8.3));fig.text(.06,.94,'計算後の照合：実測の代表値と自己発症の意味',fontsize=17)
    fig.text(.06,.86,'下表はP=0.5、λ₁:λ₂=μ₁:μ₂=1:1の平均R∞（%）。介入ありはΦ=0.3、各条件100回です。\n全ての比率・Φ・Pは前の主図に掲載しています。代表値だけで全条件の順位を断定しません。',fontsize=10,linespacing=1.7)
    cells=[]
    for graph in ['ER4','SF4','ER8','SF8']:
        row=[graph]
        for policy in ['NONE','QUARANTINE','HALF_QUARANTINE','ADVICE']:
            phi=0 if policy=='NONE' else .3
            q=d[d.graph.eq(graph)&d.policy.eq(policy)&d.phi.eq(phi)&d.P.eq(.5)&d.lambdaRatio.eq(1)&d.muRatio.eq(1)]
            for model in ['SIR','SPIR']:row.append(f'{100*q[q.model.eq(model)].iloc[0].meanRinf:.2f}')
        cells.append(row)
    ax=fig.add_axes([.05,.56,.90,.19]);ax.axis('off')
    t=ax.table(cellText=cells,colLabels=['graph','なし\nSIR','なし\nSPIR','モデル1\nSIR','モデル1\nSPIR','モデル2\nSIR','モデル2\nSPIR','モデル3\nSIR','モデル3\nSPIR'],cellLoc='center',loc='center')
    t.auto_set_font_size(False);t.set_fontsize(9);t.scale(1,2)
    for (r,c),cell in t.get_celld().items():
        cell.set_edgecolor('#a5b3c8')
        if r==0:cell.set_facecolor('#e4eaf4')
    maxgap=baseline.maxAbsoluteGap.max()
    fig.text(.06,.49,f'observerなし：6通りとSIRの平均R∞の最大差は、全4graph・全Pで{100*maxgap:.3f} percentage pointsでした。\n初期100人では早期終息が減り、同じPの最終規模は近づきます。差が厳密に0という不変条件ではありません。',fontsize=10,va='top',linespacing=1.7)
    fig.text(.06,.37,'自己発症は「まれな例外」とは限りません。P→Iの待ち時間が指数分布なら、\nPから感染した直後のobserverと感染源の残りP時間は、同じ率の独立な指数分布です。\n他の隣人がいない2ノードでは、observerが先にIになる確率は1/2です。',fontsize=10,va='top',linespacing=1.7)
    frac=check['selfFirstFraction']*100
    fig.text(.06,.24,f'独立な2ノード検証50,000試行では、感染したobserverのうち自己発症が先だった割合は{frac:.2f}%でした。\nこれは小規模の検証であり、100,000ノードのネットワーク全体での割合とは区別します。\n自身の発症で再び介入し、それまで除外されていた感染源も対象となるため、SPIRが常にSIR以上とは限りません。',fontsize=10,va='top',linespacing=1.7)
    count=int(hyp.predictedDirection.sum());total=len(hyp)
    fig.text(.06,.10,f'事前予想「モデル1はモデル2より抑制」：代表P=0.5,0.95の点推定では{count}/{total}比較で同じ方向。\nこれらは点推定の方向の照合です。差の統計的有意性や全試行での単調な順序は主張しません。',fontsize=9,va='top',linespacing=1.7)
    target=OUT/'SIR_SPIR_ER_SF_comprehensive_ja.pdf';backup=OUT/'SIR_SPIR_ER_SF_before_findings.pdf'
    if not backup.exists():shutil.copy2(target,backup)
    original=pages(backup);fig.text(.97,.015,str(original+1),ha='right',fontsize=8)
    appendix=OUT/'measured_findings_ja.pdf';fig.savefig(appendix)
    fig.savefig(OUT/f'figures/page_{original+1:03d}_findings.png',dpi=110);plt.close(fig)
    merged=OUT/'comprehensive_with_findings.tmp.pdf'
    subprocess.run(['/usr/local/bin/gs','-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite','-dAutoRotatePages=/None',
                    f'-sOutputFile={merged}',str(backup),str(appendix)],check=True)
    assert pages(merged)==original+1;merged.replace(target)
    index=pd.read_csv(OUT/'page_index.csv');index=index[index.kind.ne('findings')]
    index=pd.concat([index,pd.DataFrame([dict(page=original+1,title='実測値と自己発症の照合',kind='findings')])],ignore_index=True)
    index.to_csv(OUT/'page_index.csv',index=False)
    sha=hashlib.sha256(target.read_bytes()).hexdigest()
    for name in ['verification.json','RUN_STATUS.json']:
        path=OUT/name;record=json.loads(path.read_text());record['pdf_pages']=original+1
        if name=='verification.json':record.update(pdf_sha256=sha,self_onset_race_check=check,measured_findings_added=True)
        path.write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
    print(target);print(f'Final PDF: {original+1} pages')


if __name__=='__main__':main()
