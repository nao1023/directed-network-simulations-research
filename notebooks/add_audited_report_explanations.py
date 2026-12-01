"""Append Japanese figure explanations without rerunning statistics or changing original pages."""
import argparse
from datetime import datetime
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser()
parser.add_argument('--out',type=Path,default=ROOT/'out/audited_observer_er_ba_n100000')
args=parser.parse_args();out=args.out.resolve()
target=out/'audited_observer_report_ja.pdf'
backup=out/'audited_observer_report_ja_before_explanations.pdf'
if not backup.exists():shutil.copy2(target,backup)
gs=shutil.which('gs')
if not gs:raise RuntimeError('Ghostscript is required to preserve the original PDF pages.')

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def page_count(path):
    result=subprocess.run([gs,'-q','-dNODISPLAY',f'--permit-file-read={path}',f'-sPDFFile={path}',
                           '-c','PDFFile (r) file runpdfbegin pdfpagecount = quit'],
                          check=True,capture_output=True,text=True)
    return int(result.stdout.strip())

assert page_count(backup)==23
numerical_files=sorted(out.glob('*.csv'))
before={p.name:digest(p) for p in numerical_files}
d=pd.read_csv(out/'results.csv');onset=pd.read_csv(out/'onset_values.csv');audit=pd.read_csv(out/'network_audit.csv')
assert len(d)==1557 and d.N.eq(100000).all() and d.runs.eq(1000).all()
example=d[d.networkType.eq('ER')&d.phi.eq(.3)&d.axis.eq('P')&d.value.eq(.7)&d.model.eq('SPIR')&d.mu1.eq(.5)].iloc[0]
example_onset=onset[onset.networkType.eq('ER')&onset.phi.eq(.5)&onset.axis.eq('P')]
font_path='/System/Library/Fonts/Supplemental/Arial Unicode.ttf'
font=FontProperties(fname=font_path,size=11)
appendix=out/'figure_explanations_ja.pdf'
previews=out/'explanation_pages';previews.mkdir(exist_ok=True)

class Page:
    def __init__(self,title,reference):
        self.fig=plt.figure(figsize=(8.3,11.7),dpi=120,facecolor='white')
        self.fig.text(.09,.945,title,fontproperties=FontProperties(fname=font_path,size=17),va='top')
        self.fig.text(.09,.90,reference,fontproperties=FontProperties(fname=font_path,size=9),color='#475569',va='top')
        self.y=.85
        self.fig.canvas.draw();self.renderer=self.fig.canvas.get_renderer()
    def wrap(self,text,size):
        prop=FontProperties(fname=font_path,size=size)
        width=.82*self.fig.get_figwidth()*self.fig.dpi
        result=[]
        for paragraph in text.split('\n'):
            line=''
            for char in paragraph:
                candidate=line+char
                if line and self.renderer.get_text_width_height_descent(candidate,prop,False)[0]>width:
                    result.append(line);line=char
                else:line=candidate
            result.append(line)
        return result
    def paragraph(self,text,size=11,color='#111827'):
        prop=FontProperties(fname=font_path,size=size)
        for line in self.wrap(text,size):
            if self.y<.09:raise RuntimeError('Explanation page overflow')
            self.fig.text(.09,self.y,line,fontproperties=prop,color=color,va='top')
            self.y-=size*1.65/(11.7*72)
        self.y-=.018
    def label(self,text):self.paragraph(text,size=12,color='#1d4ed8')
    def table(self,headers,rows,widths=None):
        height=.035*(len(rows)+1)
        if self.y-height<.09:raise RuntimeError('Explanation table overflow')
        ax=self.fig.add_axes([.09,self.y-height,.82,height]);ax.axis('off')
        table=ax.table(cellText=rows,colLabels=headers,cellLoc='center',bbox=[0,0,1,1],colWidths=widths)
        table.auto_set_font_size(False);table.set_fontsize(10)
        for (r,c),cell in table.get_celld().items():
            cell.set_text_props(fontproperties=FontProperties(fname=font_path,size=10))
            cell.set_edgecolor('#94a3b8')
            if r==0:cell.set_facecolor('#e2e8f0')
        self.y-=height+.03
    def save(self,pdf,index):
        self.fig.text(.09,.045,'図の説明：元の図・表は1〜23ページ。数値・計算条件は変更していません。',
                      fontproperties=FontProperties(fname=font_path,size=8),color='#64748b')
        self.fig.text(.91,.045,str(23+index),ha='right',fontproperties=font,color='#64748b')
        self.fig.savefig(previews/f'page_{23+index:02d}.png',dpi=120)
        pdf.savefig(self.fig);plt.close(self.fig)

with PdfPages(appendix) as pdf:
    p=Page('図の説明 1：共通の配置と凡例','対象：6パネルの折れ線図・積み上げ図全般')
    p.label('パネルの並び')
    p.paragraph('左列はER、右列はBA。上段はΦ=0.1、中段はΦ=0.3、下段はΦ=0.5です。同じ列の上下を比較するとobserver人数を変えた効果を見られます。')
    p.label('折れ線の色と線種')
    p.table(['線','モデル','率'],[['黒破線','SIR','μ=1'],['赤実線','SPIR','μ₁=0.5、μ₂=1.5'],['青実線','SPIR','μ₁=1、μ₂=1']],[.2,.2,.6])
    p.paragraph('μ₁はP→Iの発症率、μ₂はI→Rの回復率です。μ₁=0.5の平均P期間は2、μ₁=1では1です。今回はμ₂も変えているので、平均総感染期間をそろえた比較ではありません。')
    p.label('R∞と薄い帯')
    p.paragraph('R∞は最終的に感染を経験した人数をNで割った値です。感染したobserver、感染後に隔離されたP/Iも含み、未感染のまま隔離されたSは含みません。R∞=0.1なら平均1万人です。')
    p.paragraph('各点は早期終息も含めた1,000回平均。薄い帯は平均値の95%信頼区間で、個々の試行の最小〜最大の範囲ではありません。networkとobserver配置は固定しているため、network間の変動も含みません。')
    p.paragraph('横軸の感染確率Pと、SPIRの発症前感染状態Pは別の意味です。')
    p.save(pdf,1)

    p=Page('図の説明 2：巨大連結成分','対象：2ページの棒グラフ')
    p.paragraph('縦軸は、元networkの最大の連結集団に含まれるノード数を全ノード数Nで割った割合です。感染が実際に広がった人数ではありません。')
    p.table(['network','実測平均次数','巨大成分ノード数','全Nでの割合'],
            [[r.networkType,f'{r.meanDegree:.5f}',f'{r.giantSize:,}',f'{100*r.giantFraction:.3f}%'] for r in audit.itertuples()],
            [.2,.25,.3,.25])
    p.label('この図から分かること')
    p.paragraph('ERの98.020%は98,020人が同じ最大連結成分に属すること、BAの100%は100,000人全員が元graph上でつながっていることを示します。BAが100%でも、全員が感染するという意味ではありません。')
    p.paragraph('これはobserver介入前の構造です。observerを除いた残余networkの巨大成分や、最終感染割合R∞とは区別してください。')
    p.label('Φで棒の値が変わらない理由')
    p.paragraph('同じ保存済みnetwork上でΦを変えているため、元networkの巨大連結成分は共通です。Φの増加による感染抑制は、R∞の図で評価します。')
    p.paragraph('ERは期待平均次数4のG(N,p)なので実測値に変動があります。BAは初期triangleからm=2で生成しており、有限Nでの平均次数は4−6/N=3.99994です。いずれも流行計算前に確認しました。')
    p.save(pdf,2)

    p=Page('図の説明 3：λをそろえた比較','対象：3ページのR∞比較、4ページの立ち上がり拡大')
    p.paragraph('横軸は1辺・単位時間あたりの感染率λです。この図では、SIRのIからの感染率と、SPIRのP/Iからの感染率をすべて共通にしています。')
    p.paragraph('λ=λ₁=λ₂でも、1辺で最終的に一度以上感染させる確率は一致しません。SIRはI期だけ、SPIRはP期とI期の2段階で感染させるためです。')
    p.table(['λ=0.5の場合','1辺あたり感染確率P'],[['SIR','0.3333'],['SPIR μ₁=0.5、μ₂=1.5','0.6250'],['SPIR μ₁=1、μ₂=1','0.5556']],[.65,.35])
    p.label('線が左・上へ動く意味')
    p.paragraph('線が左で立ち上がるほど、より小さいλで平均感染規模が増えます。同じλで線が上にあるほど、平均R∞が大きいことを示します。')
    p.paragraph('この比較の差には感染期間・1辺感染力の差も含まれます。赤と黒の差をobserverの検知遅延だけの効果と解釈することはできません。')
    p.label('4ページの拡大図')
    p.paragraph('横点線は平均R∞=0.01です。この線と曲線の交差を立ち上がりの主指標にしています。各パネルで横軸の範囲が違うため、見た目の傾きだけでERとBAを比較しないでください。')
    p.save(pdf,3)

    p=Page('図の説明 4：Pをそろえた比較','対象：10ページのR∞比較、11ページの立ち上がり拡大')
    p.paragraph('横軸Pは、observer介入がない場合の1辺感染確率です。各モデルでλを逆算して同じPにそろえています。各SPIR内ではλ₁=λ₂ですが、同じPでのSIRとSPIRのλは異なります。')
    p.paragraph('SIR：P=λ/(λ+μ)\nSPIR：P=1−[μ₁/(λ₁+μ₁)]×[μ₂/(λ₂+μ₂)]')
    p.paragraph('赤や青が黒より上なら、同じPでもSPIRで平均感染規模が大きかったことを意味します。Pが等しくても、発症・検知・隔離の時刻や感染期間分布までは一致しません。')
    p.label('具体例：ER、Φ=0.5')
    rows=[]
    for model,mu in [('SIR',1.),('SPIR',.5),('SPIR',1.)]:
        r=example_onset[example_onset.model.eq(model)&example_onset.mu1.eq(mu)].iloc[0]
        rows.append([model if model=='SIR' else f'SPIR μ₁={mu:g}',f'{r.onset_1pct:.4f}',f'[{r.ci95Lower:.4f}, {r.ci95Upper:.4f}]'])
    p.table(['モデル','平均R∞=1%のP','95% bootstrap区間'],rows,[.4,.25,.35])
    p.paragraph('この条件ではSPIRが低いPで1%に達しています。差は全体図では小さく見えるので、11ページの拡大図と数値表で確認してください。差の強さはΦ・network・率配分で異なります。')
    p.paragraph('CIが重なる小さな差を、直ちに有意差やコードの誤りとは判断しません。事前予想との対照は19ページに収録しています。')
    p.save(pdf,4)

    p=Page('図の説明 5：observerの感染率','対象：5ページ（λ軸）、12ページ（P軸）')
    p.paragraph('縦軸の分母は配置した全observerです。縦軸0.2はobserverの20%が感染したという意味で、全人口の20%が感染したという意味ではありません。')
    p.paragraph('感染observer割合＝感染したobserver数／配置したobserver数。各点は1,000回の人数を合計して算出しています。')
    p.label('SIRとSPIRの違い')
    p.paragraph('SIRの黒破線は0です。隣人がIになった瞬間にobserverが自身を防御できるため、非observerを初期感染者にしたこの条件ではobserverは感染しません。')
    p.paragraph('SPIRではPを検知できず、Pからobserverへ感染が起こります。observerも感染を広げ得るため、赤・青は0より上になります。赤が青より上なら、その条件でobserver自身の感染リスクが高かったことを示します。')
    p.label('具体例：ER、Φ=0.3、P=0.7、μ₁=0.5')
    risk=float(example.infectedObserverFraction)
    p.paragraph(f'observerは30,000人で、そのうち感染した割合は約{100*risk:.2f}%です。平均人数では約{round(30000*risk):,}人に相当します。')
    p.paragraph(f'同じ条件の平均R∞は約{100*example.meanRinf:.2f}%です。こちらの分母は全人口100,000人なので、observer感染率とは別の指標です。')
    p.save(pdf,5)

    p=Page('図の説明 6：3分類と積み上げ図','対象：6〜9ページ（λ軸）、13〜16ページ（P軸）')
    p.table(['色','感染したobserver Oの分類'],[
        ['緑①','Oから誰にも感染しなかった'],
        ['黄②','Oの直接の子は感染したが、子から再伝播なし'],
        ['赤③','Oの直接の子から少なくとも一度再伝播あり']],[.18,.82])
    p.paragraph('ここで子は、実際の感染元がOであった直接の感染先です。色の帯の厚さがその分類の割合です。赤の上端の高さは③ではなく、3色の合計です。')
    p.label('Conditional on infected observers')
    p.paragraph('6・8・13・15ページは感染したobserverを分母にします。3色の合計は100%です。感染したobserverが0人の条件は未定義なので、SIRにはこの条件付き割合を適用できません。')
    p.label('Fractions of all observers')
    p.paragraph('7・9・14・16ページは全observerを分母にします。3色の合計は感染observer割合で、黒破線に一致します。上の白い部分は未感染observerに相当します。')
    p.paragraph('各軸の最初の2枚がμ₁=0.5、次の2枚がμ₁=1の図です。同じ色でも分母が違うため、図のタイトルを確認して比較してください。')
    p.paragraph('③は一度でも次世代へ感染させたことを表し、大流行が持続したこととは別です。三角形の中だけの再伝播も③に含むので、以前の「閉近傍外へのescape」とも異なる分類です。')
    p.save(pdf,6)

    p=Page('図の説明 7：分母の換算と検知前後','対象：3分類図、17・18ページの立ち上がり付近の分類表')
    p.paragraph(f'ER、Φ=0.3、P=0.7、μ₁=0.5では、全observer中の感染率は約{100*example.infectedObserverFraction:.2f}%です。同じ3分類でも次のように数値が変わります。')
    rows=[]
    for i,label in [(1,'① Oからの伝播なし'),(2,'② 子からの再伝播なし'),(3,'③ 子からの再伝播あり')]:
        rows.append([label,f'{100*example[f"category{i}GivenInfected"]:.2f}%',f'{100*example[f"category{i}AllObservers"]:.2f}%'])
    rows.append(['合計','100%',f'{100*example.infectedObserverFraction:.2f}%'])
    p.table(['分類','感染observer分母','全observer分母'],rows,[.48,.26,.26])
    p.paragraph('全observer分母の割合は、条件付き割合に感染observer割合を掛けたものです。実際の人数では合計が一致し、表示の百分率には丸め誤差があります。')
    p.label('③の「検知前あり」と「検知後のみ」')
    p.paragraph('17ページはλ、18ページはPについて、各曲線の1%立ち上がりに最も近い実測点を掲載しています。表の横軸値は、補間した立ち上がり値そのものとは少し異なります。')
    p.paragraph('検知のきっかけになったIを隔離しない規則のため、そのIが検知後にも感染させる場合があります。これも③へ含めています。')
    p.paragraph('検知前に一度でも子が再伝播したOと、検知後だけ再伝播したOを分け、この2列の和を③とします。検知前と後の両方で再伝播したOを二重に数えることはありません。')
    p.save(pdf,7)

    p=Page('図の説明 8：立ち上がりの数値と読む順序','対象：4・11ページの拡大、19ページの予想照合、20〜23ページの数値表')
    p.label('今回の立ち上がりの定義')
    p.paragraph('主指標は、平均R∞が0.01に達する横軸値です。N=100,000では平均最終感染者数1,000人に相当します。「各試行が1,000人に達する確率」ではありません。')
    p.paragraph('1%付近を0.005刻みで実測し、隣接する実測平均の間を線形補間しました。数値表の1% bracket widthはその実測間隔で、全36曲線について0.005です。補間値を厳密な臨界点とは呼びません。')
    p.label('95%区間と感度指標')
    p.paragraph('95% bootstrapは、1,000試行を再標本化する計算を500回行った不確実性です。固定したgraphと配置での流行間変動を評価し、network間の変動や有限Nの系統差を消すものではありません。')
    p.paragraph('0.1%・5% crossingは、立ち上がりの基準を変えた感度指標です。その周囲をすべて0.005刻みにしたわけではありません。表の—は、走査範囲でその基準に達しなかったことを示します。')
    p.paragraph('20ページはERのλ、21ページはBAのλ、22ページはERのP、23ページはBAのPです。無限Nでの真の臨界点とは区別して読んでください。')
    p.label('読む順序')
    p.paragraph('10ページのP統一比較 → 11ページの拡大 → 12ページのobserver感染率 → 13〜16ページの3分類 → 18ページの分類数値 → 22〜23ページの立ち上がり表、という順で全体像と機構をつなげられます。')
    p.paragraph('予想に合わない点も19ページとCSVに残しています。曲線が一致したかどうかだけで、コードの正誤や有意差を判断しないことが重要です。')
    p.save(pdf,8)

assert page_count(appendix)==8
temporary=out/'audited_observer_report_ja_with_explanations.tmp.pdf'
subprocess.run([gs,'-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE=pdfwrite','-dCompatibilityLevel=1.7',
                '-dAutoRotatePages=/None',f'-sOutputFile={temporary}',str(backup),str(appendix)],check=True)
assert page_count(temporary)==31
assert before=={p.name:digest(p) for p in numerical_files},'Numerical CSV changed unexpectedly'
temporary.replace(target)
verification=json.loads((out/'verification.json').read_text())
verification.update(pdf_pages=31,pdf_sha256=digest(target),original_report_pages=23,
                    explanation_pages=8,numerical_csv_unchanged=True)
(out/'verification.json').write_text(json.dumps(verification,indent=2)+'\n')
status=json.loads((out/'RUN_STATUS.json').read_text());status.update(pdf_pages=31,figure_explanations_added=True)
(out/'RUN_STATUS.json').write_text(json.dumps(status,indent=2)+'\n')
record={'updated_at':datetime.now().astimezone().isoformat(),'target':str(target),'backup':str(backup),
        'original_sha256':digest(backup),'updated_sha256':digest(target),'original_pages':23,'added_pages':8,
        'total_pages':31,'all_original_pages_preserved':True,'numerical_csv_unchanged':True,
        'numerical_csv_sha256':before,'script_sha256':digest(Path(__file__))}
(out/'explanation_update.json').write_text(json.dumps(record,ensure_ascii=False,indent=2)+'\n')
print(json.dumps({k:v for k,v in record.items() if k!='numerical_csv_sha256'},ensure_ascii=False,indent=2))
