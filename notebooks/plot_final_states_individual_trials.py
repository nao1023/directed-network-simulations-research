"""Plot 30 individual, already completed trials; never average or resimulate."""
from datetime import datetime
import hashlib
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'out/overnight_sir_spir_20261030/initial100'
OUT = ROOT / 'out/final_states_ER4_phi03_model1_initial100_30trials'
N = 100000


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    hashes = json.loads((SOURCE / 'raw_sha256.json').read_text())
    config = json.loads((SOURCE / 'experiment.json').read_text())
    assert config['N'] == N and config['initial'] == 100
    engine = SOURCE / 'source_snapshot/app/src/main/java/observermodel/comparison/ComparisonSimulator.java'
    assert sha(engine) == config['engine_sha256']
    code = engine.read_text()
    # Only infer final P=I=0 from runs whose archived engine drains both lists.
    assert 'while(pSize+iSize>0)' in code
    assert 'recovered!=initialCount+transmissions' in code
    graph = SOURCE / 'networks/ER4.bin'
    assert sha(graph) == config['graph_sha256']['ER4']
    audit = pd.read_csv(SOURCE / 'network_audit.csv').set_index('graph').loc['ER4']
    assert audit.N == N and abs(audit.meanDegree - 4) < .05
    rows, provenance = [], {}
    for model in ['SIR', 'SPIR']:
        for step in range(100):
            ident = f'ER4_f0p3_QUARANTINE_{model}_l1_m1_P{step / 100:.4f}'.replace('.', 'p')
            path = SOURCE / 'points_r100' / (ident + '.csv.gz')
            assert sha(path) == hashes[path.name], path
            provenance[path.name] = hashes[path.name]
            raw = pd.read_csv(path, dtype={'initialNodes': str, 'randomSeed': str})
            assert len(raw) == 100 and raw.run.tolist() == list(range(100))
            for record in raw.iloc[:30].to_dict('records'):
                recovered = int(record['recovered'])
                assert recovered == 100 + int(record['transmissions'])
                assert 100 <= recovered <= N
                assert len(set(record['initialNodes'].split(';'))) == 100
                rows.append(dict(trial=int(record['run']) + 1, sourceRun=int(record['run']),
                                 model=model, P=step / 100, S_infinity=N-recovered,
                                 P_infinity=0, I_infinity=0, R_infinity=recovered,
                                 total=N, randomSeed=record['randomSeed'],
                                 initialNodes=record['initialNodes'], sourceRaw=path.name))
    data = pd.DataFrame(rows)
    assert len(data) == 6000
    assert (data[['S_infinity', 'P_infinity', 'I_infinity', 'R_infinity']].sum(axis=1) == N).all()
    assert (data.loc[data.P == 0, 'R_infinity'] == 100).all()
    data.to_csv(OUT / 'final_states_individual_trials.csv', index=False)

    font = FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family': font.get_name(), 'font.size': 10,
                         'axes.unicode_minus': False, 'pdf.fonttype': 42})
    pdf_path = OUT / 'ER4_phi03_model1_final_states_30trials_ja.pdf'
    page_index = []
    with PdfPages(pdf_path) as pdf:
        for trial in range(1, 31):
            fig = plt.figure(figsize=(11.69, 8.27))
            fig.text(.07, .958, f'ER4・Φ＝0.3・モデル1：最終状態の人数（試行 {trial:02d} / 30）', fontsize=16)
            fig.text(.07, .908,
                     '初期感染100人。横軸は1辺感染確率P、縦軸は各状態の人数（整数）。平均は取っていません。\n'
                     'SPIRは λ₁：λ₂＝1：1、μ₁＝μ₂＝1。SIRはμ＝1。同じPに対応するλはモデルごとに異なります。',
                     fontsize=10, linespacing=1.4)
            fig.text(.07, .855,
                     '隔離と健康状態は別管理。隔離されたP・Iも回復まで追跡するため、終了時はP∞＝I∞＝0です。\n'
                     '隔離中のSはS∞、隔離後に回復した人はR∞に含みます。すべての点で合計100,000人を確認しました。',
                     fontsize=10, linespacing=1.4)
            axes = fig.subplots(2, 2, gridspec_kw=dict(left=.085, right=.96, bottom=.325,
                                                       top=.785, hspace=.57, wspace=.25))
            subset = data[data.trial == trial]
            for ax, state in zip(axes.flat, ['S', 'R', 'P', 'I']):
                for model, color, linestyle, marker, zorder in [
                        ('SPIR', '#d55e00', '-', 'o', 2), ('SIR', 'black', '--', 's', 3)]:
                    d = subset[subset.model == model].sort_values('P')
                    ax.plot(d.P, d[f'{state}_infinity'], label=model, color=color,
                            linestyle=linestyle, marker=marker, markevery=10,
                            markersize=3, markerfacecolor='none', linewidth=1.1, zorder=zorder)
                ax.set_title(f'{state}∞：最終人数', fontsize=11)
                ax.set_xlabel('1辺感染確率 P')
                ax.set_ylabel('人数（人）')
                ax.set_xlim(0, .99)
                ax.set_xticks(np.arange(0, 1, .1))
                ax.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:,.0f}'))
                if state in ['P', 'I']:
                    ax.set_ylim(-.5, .5)
                    ax.set_yticks([0])
                    ax.text(.5, .72, 'SIR・SPIRとも全点0人（線は重なっています）',
                            transform=ax.transAxes, ha='center', fontsize=9)
                else:
                    ax.set_ylim(0, N)
                    ax.yaxis.set_major_locator(MaxNLocator(nbins=5, integer=True))
                ax.grid(alpha=.2)
                ax.legend(loc='upper left' if state == 'R' else 'upper right', fontsize=8)
            table_rows = []
            for p in [0, .25, .5, .75, .99]:
                a = subset[(subset.P == p) & (subset.model == 'SIR')].iloc[0]
                b = subset[(subset.P == p) & (subset.model == 'SPIR')].iloc[0]
                table_rows.append([f'{p:.2f}', f'{a.S_infinity:,}', f'{a.R_infinity:,}',
                                   f'{b.S_infinity:,}', f'{b.R_infinity:,}', '各100,000'])
            table_ax = fig.add_axes([.085, .075, .875, .15])
            table_ax.axis('off')
            table = table_ax.table(cellText=table_rows, colLabels=[
                'P', 'SIR：S∞', 'SIR：R∞', 'SPIR：S∞', 'SPIR：R∞', '各モデルの合計'],
                cellLoc='center', loc='center', bbox=[0, 0, 1, 1])
            table.auto_set_font_size(False)
            table.set_fontsize(9)
            fig.text(.085, .242, '代表点の正確な人数（P∞・I∞は全点0人）。全100点の整数値は付属CSVに保存。', fontsize=9)
            fig.text(.07, .025,
                     '既存100試行の先頭30試行を使用。各Pは別の計算であり、横方向は時間変化ではありません。P＝1は含めません。', fontsize=8)
            pdf.savefig(fig)
            if trial == 1:
                fig.savefig(OUT / 'preview_trial01.png', dpi=110)
            plt.close(fig)
            page_index.append(dict(page=trial, trial=trial, sourceRun=trial-1))
    count = int(subprocess.check_output([
        '/usr/local/bin/gs', '-q', '-dNODISPLAY', f'--permit-file-read={pdf_path}',
        f'-sPDFFile={pdf_path}', '-c', 'PDFFile (r) file runpdfbegin pdfpagecount = quit'
    ], text=True).strip())
    assert count == 30
    pd.DataFrame(page_index).to_csv(OUT / 'page_index.csv', index=False)
    verification = dict(created_at=datetime.now().astimezone().isoformat(),
                        mode='existing individual production trials; no new simulations or averaging',
                        N=N, initial=100, graph='ER4', phi=.3, policy='QUARANTINE',
                        lambdaRatio=1, muRatio=1, mu1=1, mu2=1, Pstep=.01, Pmax=.99,
                        trials=30, points_per_model_per_trial=100, total_records=len(data),
                        final_P_I='zero inferred from verified archived engine termination condition',
                        final_S='N minus raw recovered', final_R='raw recovered; includes initial cases',
                        exact_integer_conservation_verified=True, zero_P_verified=True,
                        archived_engine_sha256=sha(engine), graph_sha256=sha(graph),
                        source_raw_sha256=provenance, pdf_pages=count, pdf_sha256=sha(pdf_path))
    (OUT / 'verification.json').write_text(json.dumps(verification, ensure_ascii=False, indent=2)+'\n')
    (OUT / 'README.md').write_text(
        '# ER4・Φ=0.3・モデル1：30試行の最終人数\n\n'
        '初期100人、SPIR λ1:λ2=1:1、μ1:μ2=1:1（μ1=μ2=1）。P=0〜0.99、0.01刻み。\n'
        '既存の検証済み100試行のうち、実行番号0〜29を事前固定で抽出。結果を選別していない。\n'
        '再シミュレーション・平均・補間は行わない。30ページ、各ページ4状態のSIR/SPIR比較。\n'
        'CSVに全6000点の整数人数、元の乱数seed、初期ノード、元ファイル名を記録。\n'
        '隔離は別フラグ。隔離中もP→I→Rを追跡。最終P=I=0は保存した計算エンジンの終了条件から導出。\n'
        'S=N−R、Rは生データのrecovered。隔離中SもSに、隔離中RもRに含む。\n'
        '図の横方向は時間変化ではなく、異なるPの計算を結んだもの。縦軸は人数、千・万単位へ換算しない。\n')
    print(json.dumps(dict(pdf=str(pdf_path), pages=count, records=len(data)), ensure_ascii=False))


if __name__ == '__main__':
    main()
