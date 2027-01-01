"""Shared figure style and export."""
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lib import FIGURES

BLUE, ORANGE, AQUA, YELLOW, PINK = '#257de0', '#f47230', '#00b894', '#f2a600', '#e84393'
TXT, TXT2, GREY, GRID = '#191919', '#666666', '#bdbdbd', '#ececec'


def style(**extra):
    matplotlib.rcdefaults()
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7, 'svg.fonttype': 'none', 'axes.linewidth': 0.6,
                         'xtick.major.width': 0.6, 'ytick.major.width': 0.6, **extra})


LIGHT_AXES = {'axes.edgecolor': '#cfcfcf', 'xtick.color': TXT2, 'ytick.color': TXT2, 'xtick.labelsize': 6.3, 'ytick.labelsize': 6.3,
              'axes.labelsize': 7, 'axes.labelcolor': TXT, 'xtick.major.size': 2.4, 'ytick.major.size': 2.4}


def finish(fig, name, crop):
    """Remove the unused strip below figure fraction `crop` without stretching, then save PDF and PNG."""
    w, h = fig.get_size_inches(); k = 1 - crop
    pos = [(a, a.get_position()) for a in fig.axes]
    fig.set_size_inches(w, h * k)
    for a, p in pos: a.set_position([p.x0, (p.y0 - crop) / k, p.width, p.height / k])
    for t in fig.texts:
        x, y = t.get_position(); t.set_position((x, (y - crop) / k))
    os.makedirs(FIGURES, exist_ok=True)
    fig.savefig(os.path.join(FIGURES, name + '.pdf'), facecolor='white')
    fig.savefig(os.path.join(FIGURES, name + '.png'), dpi=400, facecolor='white')
    plt.close(fig); print('saved', name)
