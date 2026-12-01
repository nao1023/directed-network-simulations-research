"""Publish exactly the original first 97 pages after initial100 is verified.

Reuse production data; never start or modify the running simulation.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'out/include_trigger_full_20261103/initial100'
ORIGINAL = ROOT / 'out/overnight_sir_spir_20261030/initial100'
DEST = ROOT / 'out/include_trigger_first97_20261104'


def write_status(state, **extra):
    record = dict(state=state, updated_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'), **extra)
    temp = DEST / 'STATUS.tmp.json'
    temp.write_text(json.dumps(record, ensure_ascii=False, indent=2) + '\n')
    temp.replace(DEST / 'STATUS.json')


def build():
    import pandas as pd
    expected = pd.read_csv(ORIGINAL / 'page_index.csv')
    assert len(expected) == 96
    verification = json.loads((SOURCE / 'verification.json').read_text())
    assert verification['complete'] and verification['conditions'] == 28000
    assert verification['total_runs'] == 2800000 and verification['raw_verified']
    cfg = json.loads((SOURCE / 'experiment.json').read_text())
    old_cfg = json.loads((ORIGINAL / 'experiment.json').read_text())
    for key in ['initial', 'N', 'runs', 'graphs', 'Pstep', 'Pmax', 'conditions',
                'rates', 'seed_policy', 'health', 'advice', 'averaging', 'graph_sha256']:
        assert cfg[key] == old_cfg[key], key
    assert cfg['initial'] == 100 and 'INCLUDED' in cfg['intervention']
    for name in ['network_audit.csv', 'verification.json']:
        shutil.copy2(SOURCE / name, DEST / name)
    for graph in cfg['graphs']:
        shutil.copy2(SOURCE / f'{graph}_degree.npy', DEST / f'{graph}_degree.npy')
    # Keep the old zoom-page selection and ordering, rather than selecting pages
    # based on whether the new outcomes happen to pass the old plotting rule.
    path = ROOT / 'notebooks/full_include_trigger_comparison.py'
    code = path.read_text()
    old = 'if q.ci95Upper.max()>.2:continue'
    new = "if f'拡大：{g} ／ Φ={phi:g} ／ {NAMES[policy]}' not in ORIGINAL_TITLES:continue"
    assert code.count(old) == 1
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader('first97_report', loader=None))
    module.__file__ = str(path)
    module.ORIGINAL_TITLES = set(expected.title)
    code = code.replace(old, new).replace(
        '全曲線の95%区間上端が0.2以下の条件を選択。',
        '元PDFと同じ拡大図を採用（旧結果で95%区間上端が0.2以下）。')
    exec(compile(code, str(path), 'exec'), module.__dict__)
    module.status = lambda **kw: print(kw, flush=True)
    data = pd.read_csv(SOURCE / 'results.csv')
    assert len(data) == 28000
    module.report(DEST, cfg, data)
    actual = pd.read_csv(DEST / 'page_index.csv')
    assert actual.equals(expected), 'Original page titles/order changed'
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(11.7, 8.3))
    fig.text(.07, .90, 'SIR/SPIR：元PDFの1〜97ページに対応する再計算', fontsize=20)
    fig.text(.07, .74, '変更点：隣のIを検知した際、そのIも介入対象に含める。\n'
             'モデル1は全隣人を隔離、モデル2は各隣人を50％で隔離、\n'
             'モデル3は各隣人への忠告で受け手の感染率を半減。自身の隔離は共通。',
             fontsize=13, linespacing=1.8)
    fig.text(.07, .48, '元の表紙1枚＋初期100人の96枚に対応。初期1人・追加clusterの章は含まない。\n'
             '同じgraph・observer配置・初期node・seed・率比・P刻み・100回平均。\n'
             '拡大図も元の採用条件と順序を維持。全28,000条件・2,800,000試行を検証済み。',
             fontsize=12, linespacing=1.8)
    fig.savefig(DEST / 'front.pdf')
    plt.close(fig)
    marks = []
    for row in expected.itertuples():
        title = '<FEFF' + row.title.encode('utf-16-be').hex().upper() + '>'
        marks.append(f'[ /Title {title} /Page {row.page+1} /OUT pdfmark')
    (DEST / 'bookmarks.ps').write_text('\n'.join(marks) + '\n')
    target = DEST / 'SIR_SPIR_include_trigger_first97_ja.pdf'
    temp = DEST / 'publish.tmp.pdf'
    subprocess.run([module.GS, '-q', '-dSAFER', '-dBATCH', '-dNOPAUSE',
                    '-sDEVICE=pdfwrite', '-dAutoRotatePages=/None', f'-sOutputFile={temp}',
                    str(DEST / 'front.pdf'), str(DEST / 'report_ja.pdf'),
                    str(DEST / 'bookmarks.ps')], check=True)
    assert module.pdf_pages(temp) == 97
    temp.replace(target)
    expected.assign(original_viewer_page=expected.page+1,
                    new_viewer_page=expected.page+1).to_csv(DEST / 'page_correspondence.csv', index=False)
    write_status('complete', pdf=str(target), pages=97,
                 sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
                 original_settings_matched=True, original_page_order_matched=True,
                 production_conditions=28000, production_runs=2800000)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--wait', action='store_true')
    args = parser.parse_args()
    DEST.mkdir(exist_ok=True)
    while not (SOURCE / 'COMPLETED.json').exists():
        write_status('waiting_for_verified_initial100', source=str(SOURCE),
                     requested_pages=97, simulation_started_by_this_script=False)
        if not args.wait:
            return
        time.sleep(30)
    write_status('rendering')
    build()


if __name__ == '__main__':
    try:
        main()
    except Exception as error:
        write_status('failed', error=str(error))
        raise
