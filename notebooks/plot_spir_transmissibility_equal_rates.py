"""Analytic equal-rate SPIR edge-transmissibility map; no epidemic simulations."""
from pathlib import Path
from datetime import datetime
import hashlib
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'out/spir_equal_rates_P_colormap'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    lam = np.linspace(0, 100, 1001)
    mu = np.linspace(0, 100, 1001)
    ll, mm = np.meshgrid(lam, mu)
    ratio = np.full_like(ll, np.nan)
    np.divide(mm, ll + mm, out=ratio, where=(ll + mm > 0))
    probability = 1 - ratio**2
    # Analytic edge cases, monotonicity and the equal-rate diagonal.
    assert np.isnan(probability[0, 0])
    assert np.all(probability[1:, 0] == 0)
    assert np.all(probability[0, 1:] == 1)
    assert np.allclose(np.diag(probability)[1:], .75)
    assert np.all(np.diff(probability[1:], axis=1) >= -1e-14)
    assert np.all(np.diff(probability[:, 1:], axis=0) <= 1e-14)
    assert np.nanmin(probability) == 0 and np.nanmax(probability) == 1
    np.savez_compressed(OUT / 'P_grid.npz', lambda1=lam, mu1=mu, P=probability)

    font = FontProperties(fname='/System/Library/Fonts/Supplemental/Arial Unicode.ttf')
    plt.rcParams.update({'font.family': font.get_name(), 'font.size': 12,
                         'axes.unicode_minus': False, 'pdf.fonttype': 42})
    fig = plt.figure(figsize=(9.3, 9.2))
    fig.text(.11, .965, 'SPIRの1辺感染確率P：λ₁＝λ₂、μ₁＝μ₂', fontsize=18)
    fig.text(.11, .915, r'$P=1-\left(\frac{\mu_1}{\lambda_1+\mu_1}\right)^2$', fontsize=20)
    ax = fig.add_axes([.11, .17, .72, .69])
    ax.set_aspect('equal', adjustable='box')
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad('#cccccc')
    im = ax.pcolormesh(lam, mu, np.ma.masked_invalid(probability), cmap=cmap,
                       vmin=0, vmax=1, shading='nearest', rasterized=True)
    contours = ax.contour(ll, mm, probability, levels=[.1, .25, .5, .9, .99],
                          colors='white', linewidths=.65, alpha=.7)
    positions = [(75 * (1 / np.sqrt(1-p) - 1), 75) for p in [.1, .25, .5]]
    positions += [(70, 70*np.sqrt(1-p)/(1-np.sqrt(1-p))) for p in [.9, .99]]
    ax.clabel(contours, fmt=lambda p: f'P={p:g}', fontsize=9, manual=positions)
    ax.plot([0, 100], [0, 100], color='black', linestyle='--', linewidth=1)
    ax.text(65, 69, 'λ₁＝μ₁：P＝0.75', rotation=45, ha='center',
            fontsize=10, bbox=dict(facecolor='white', edgecolor='none', alpha=.8, pad=2))
    ax.scatter([0], [0], marker='x', color='#888888', s=38, zorder=5, clip_on=False)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_xticks(np.arange(0, 101, 10))
    ax.set_yticks(np.arange(0, 101, 10))
    ax.set_xlabel('λ₁（＝λ₂）', fontsize=15)
    ax.set_ylabel('μ₁（＝μ₂）', fontsize=15)
    bar_ax = fig.add_axes([.86, .17, .035, .69])
    colorbar = fig.colorbar(im, cax=bar_ax, ticks=np.arange(0, 1.01, .1))
    colorbar.set_label('1辺感染確率 P', fontsize=13)
    fig.text(.11, .085, '隔離がない場合の理論式を計算した図です（流行シミュレーションではありません）。', fontsize=10)
    fig.text(.11, .055, 'λ₁＝0・μ₁＞0ではP＝0。μ₁＝0・λ₁＞0ではP＝1。原点は式が未定義です。', fontsize=10)
    fig.text(.11, .025, '白線は同じPになる組み合わせ。黒破線はλ₁＝μ₁（P＝0.75）。', fontsize=10)
    png = OUT / 'SPIR_P_lambda1_mu1.png'
    pdf = OUT / 'SPIR_P_lambda1_mu1.pdf'
    fig.savefig(png, dpi=200)
    fig.savefig(pdf)
    plt.close(fig)
    metadata = dict(created_at=datetime.now().astimezone().isoformat(),
                    calculation='analytic formula, no simulations or averaging',
                    constraints='lambda1=lambda2; mu1=mu2',
                    formula='P=1-(mu1/(lambda1+mu1))^2',
                    lambda1_range=[0, 100], mu1_range=[0, 100], grid_step=.1,
                    color_limits=[0, 1], origin='undefined; NaN, not assigned a probability',
                    edge_cases_and_monotonicity_verified=True,
                    source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest())
    (OUT / 'verification.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps(dict(png=str(png), pdf=str(pdf)), ensure_ascii=False))


if __name__ == '__main__':
    main()
