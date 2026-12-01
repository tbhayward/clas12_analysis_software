"""Plot the saved fixed-UU fit variations without refitting events."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("fits", type=Path, help="Saved fixed-UU fit JSON")
parser.add_argument("provenance", type=Path, help="Release provenance JSON")
parser.add_argument("output", type=Path, help="Directory for the two PNGs")
args = parser.parse_args()
out = args.output
data = json.loads(args.fits.read_text())
provenance = json.loads(args.provenance.read_text())
assert data['identity'] == provenance['identity']
if 'rows' in data:
    rows = data['rows']
else:
    variations = {}
    for record in data['fits']:
        key = (record['scope'], record['axis'], record['bin'], record['model'])
        fit = record['fit']
        if key in variations or fit['status'] != 'valid':
            raise ValueError(f'Duplicate or invalid fixed-UU fit for {key}')
        variations[key] = dict(zip(fit['names'], fit['values']))

    rows = []
    with args.provenance.with_name('measurements.csv').open(newline='') as stream:
        for nominal in csv.DictReader(stream):
            number = int(nominal['bin'])
            key = (nominal['scope'], nominal['axis'], number)
            values = {'zero': float(nominal['value'])}
            for model in ('step1_2', 'step1_2_3'):
                values[model] = variations[(*key, model)][nominal['observable']]
            rows.append(dict(nominal, bin=number, stat=float(nominal['stat']),
                             values=values, spread=max(values.values())-min(values.values())))
labels = {
    'LU_sin_phi': r'$F_{LU}^{\sin\phi}/F_{UU}$',
    'UL_lab_sin_phi': r'$F_{UL,\mathrm{lab}}^{\sin\phi}/F_{UU}$',
    'UL_lab_sin_2phi': r'$F_{UL,\mathrm{lab}}^{\sin(2\phi)}/F_{UU}$',
    'LL_lab': r'$F_{LL,\mathrm{lab}}/F_{UU}$',
    'LL_lab_cos_phi': r'$F_{LL,\mathrm{lab}}^{\cos\phi}/F_{UU}$',
}
styles = (
    ('zero','o','black','Zero (nominal)'),
    ('step1_2','s','#D55E00','BM steps 1–2'),
    ('step1_2_3','^','#0072B2','BM steps 1–3'),
)
plt.rcParams.update({'font.size':11, 'axes.titlesize':12})
handles = [Line2D([],[],ls='none',marker=marker,color=color,label=label,ms=5)
           for _,marker,color,label in styles]
handles.append(Line2D([],[],color='.82',lw=5,label='Full spread'))

def draw(ax, selected, edges):
    limit = 1.0 if selected[0]["observable"].startswith("LL_") else 0.4
    ax.set_ylim(-limit, limit)
    ax.axhline(0,color='.65',lw=.8)
    ax.grid(axis='y',alpha=.17)
    midpoints = (edges[1:]+edges[:-1])/2
    low = [min(row['values'].values()) for row in selected]
    high = [max(row['values'].values()) for row in selected]
    np.testing.assert_allclose(np.subtract(high,low),[r['spread'] for r in selected])
    ax.vlines(midpoints,low,high,color='.82',lw=5)
    for i, (model,marker,color,_) in enumerate(styles):
        points = midpoints+(i-1)*.075*np.diff(edges)
        values = [row['values'][model] for row in selected]
        if model=='zero':
            ax.errorbar(points,values,yerr=[r['stat'] for r in selected],ms=5,
                        fmt=marker,color=color,capsize=2.7,zorder=4)
        else:
            ax.plot(points,values,ls='none',marker=marker,color=color,ms=5,zorder=4)
    ax.set_xlim(edges[0],edges[-1])

def ordered(scope, axis, name):
    return sorted((r for r in rows if (r['scope'],r['axis'],r['observable'])==(scope,axis,name)),
                  key=lambda r:r['bin'])

out.mkdir(parents=True, exist_ok=True)
rgb = ordered('RGB','2D','LU_sin_phi')
assert [r['bin'] for r in rgb] == list(range(1,25))
fig,axes = plt.subplots(2,2,figsize=(9.4,6.3),sharex=True,sharey=True,layout='constrained')
xb = provenance['xB_edges']
edges = np.array(provenance['fine_tprime_edges'])
for i,ax in enumerate(axes.flat):
    draw(ax,rgb[i*6:(i+1)*6],edges)
    ax.set_title('$'+rf'{xb[i]:.2f}\leq x_B<{xb[i+1]:.2f}$')
fig.legend(handles=handles,loc='outside upper center',ncol=4,frameon=False)
fig.supylabel(labels['LU_sin_phi'])
fig.supxlabel(r"$-t'$ (GeV$^2$)")
fig.savefig(out/'fixed_uu_spread_rgb.png',dpi=250)
plt.close(fig)

fig,axes = plt.subplots(5,2,figsize=(9.4,11.6),sharex='col',sharey='row',layout='constrained')
for col,axis in enumerate(('xB','minus_tprime')):
    edges = np.array(provenance['projections'][axis][1])
    for i,(name,label) in enumerate(labels.items()):
        selected = ordered('RGC',axis,name)
        assert [r['bin'] for r in selected] == list(range(1,5))
        draw(axes[i,col],selected,edges)
        if col==0:
            axes[i,col].set_ylabel(label)
    axes[-1,col].set_xlabel(r'$x_B$' if col==0 else r"$-t'$ (GeV$^2$)")
fig.legend(handles=handles,loc='outside upper center',ncol=4,frameon=False)
fig.savefig(out/'fixed_uu_spread_rgc.png',dpi=250)
plt.close(fig)
