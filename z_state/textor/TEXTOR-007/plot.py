"""Plot conditional ceilings, not fitted transport coefficients."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from dmax import HERE, SOURCES, D0

fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.9))
fig.subplots_adjust(left=.083, bottom=.22, right=.976, top=.77, wspace=.22)
fig.text(.06, .91, 'TEXTOR · Как меняется верхняя граница D', fontsize=17, weight='bold', color='#142e43')
fig.text(.06, .84, 'Модель нагрева ECRH   /   W ≤ 125 мм   /   окно 2 мс   /   фиксированная область наблюдения',
         fontsize=10, color='#486073')
summary = np.genfromtxt(HERE / 'summary.csv', delimiter=',', names=True, dtype=None, encoding='utf8')
cases = np.genfromtxt(HERE / 'sensitivity.csv', delimiter=',', names=True, dtype=None, encoding='utf8')
fmt = FuncFormatter(lambda x, pos: f'{x:g}'.replace('.', ','))
for ax in axes:
    ax.spines[['left', 'right', 'top']].set_visible(False)
    ax.spines['bottom'].set_color('#a7bac3')
    ax.grid(axis='y', color='#e0e7eb')
    ax.tick_params(length=0, pad=7, labelcolor='#304656')
    ax.yaxis.set_major_formatter(fmt)
    ax.axhline(D0, ls='--', color='#ac4654', lw=1.6)
    ax.text(.025, D0+.026, 'Gardenia  1,576', color='#9a3642', fontsize=9,
            transform=ax.get_yaxis_transform(), va='bottom')
    ax.set_axisbelow(True)
for src, name, offset, color, marker in zip(SOURCES, ['EPS 2006', 'Диссертация'], [-.075, .075],
                                             ['#13649c', '#bb6013'], ['o', 's']):
    a = summary[(summary['source'] == src) & (summary['mode'] == 'both')]
    x = a['shift_ms'] + offset
    axes[0].vlines(x, a['tab_min'], a['tab_max'], color=color, lw=2.7)
    axes[0].scatter(x, a['tab_median'], s=38, marker=marker, color=color, zorder=4, label=name)
    b = cases[(cases['source'] == src) & (cases['channel_pct'] <= .3)]
    axes[1].plot(b['channel_pct'], b['worst_combined'], marker=marker, color=color,
                 lw=1.8, mfc='white', mew=1.7, ms=6)
axes[0].set(xticks=[-1,0,1,2], xticklabels=['−1','0','+1','+2'], ylim=(.59,1.76), xlim=(-1.46,2.46),
            ylabel='Верхняя граница D, м²/с', xlabel='Сдвиг чтения графика, мс')
axes[1].set(xticks=[0,.1,.2,.3], ylim=(.95,2.22), xlabel='Допуск на температуру канала, %')
axes[1].xaxis.set_major_formatter(fmt)
axes[0].legend(frameon=False, ncol=2, loc='upper left', bbox_to_anchor=(-.01,.837),
               fontsize=9, handletextpad=.3, columnspacing=1.)
fig.text(.084,.053,'Диапазон и медиана по 200 фазам. Допуск 0%.', fontsize=9, color='#486073')
fig.text(.574,.053,'Максимум по 800 сеткам каждого графика.', fontsize=9, color='#486073')
fig.savefig(HERE / 'dmax.png', dpi=160, facecolor='white')
