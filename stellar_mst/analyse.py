"""Compare projected star-system distributions. Run with --help for options."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist

from mst import kruskal, mean_edge_length


def measure(points):
    """Return the tree and two dimensionless spatial statistics."""
    p = np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < 3 or not np.isfinite(p).all():
        raise ValueError("Expected at least three finite (y, z) pairs")
    if len(np.unique(p, axis=0)) != len(p):
        raise ValueError("Coincident positions are unsupported")
    if np.linalg.matrix_rank(p - p.mean(axis=0)) < 2:
        raise ValueError("Collinear positions have zero hull area")
    edges = kruskal(p)
    area = ConvexHull(p).volume  # SciPy returns area in two dimensions
    length = mean_edge_length(edges) * len(edges)
    return edges, dict(n=len(p), area_pc2=area, tree_pc=length,
                       m_bar=length/np.sqrt(len(p)*area),
                       s_bar=pdist(p).mean()/np.sqrt(area/np.pi))


def examples():
    """Two constructed point sets, with identical counts and outer anchors."""
    rng = np.random.default_rng(855)
    angle = np.arange(6)*np.pi/3
    arms = np.column_stack([np.cos(angle), np.sin(angle)])
    anchor = arms*0.7
    r = rng.random((6, 12, 1))**2 * 0.57
    spokes = (r*arms[:, None, :]).reshape(-1, 2) + rng.normal(0, .018, (72, 2))
    theta = rng.uniform(0, 2*np.pi, 72)
    disk = (0.6*np.sqrt(rng.random(72)))[:, None]*np.column_stack([np.cos(theta), np.sin(theta)])
    return [('Central hub with spokes', np.vstack([anchor, spokes])),
            ('Dispersed population', np.vstack([anchor, disk]))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalogues', nargs='*', type=Path,
                        help='One or two whitespace-separated files, columns y and z in pc')
    parser.add_argument('--out', type=Path, default=Path('outputs'))
    args = parser.parse_args()
    if len(args.catalogues) > 2:
        parser.error('Specify at most two catalogues')
    sets = [(f.stem, np.loadtxt(f, ndmin=2)) for f in args.catalogues] or examples()
    bounds = max(np.max(np.abs(p)) for _, p in sets)*1.1
    fig, axes = plt.subplots(1, len(sets), figsize=(5*len(sets), 5.45), squeeze=False)
    fig.subplots_adjust(left=.11, right=.96, top=.78, bottom=.12, wspace=.28)
    fig.text(.07,.924,'Stellar clustering in projection',fontsize=17,weight='bold',color='#172d47')
    fig.text(.07,.867,'Input catalogues' if args.catalogues else
             'Synthetic control   /   78 points per panel, identical convex hulls',color='#486176')
    rows = []
    for ax, (name, p), color in zip(axes[0], sets, ['#00776c','#4459a6']):
        edges, stats = measure(p)
        rows.append(dict(sample=name, **stats))
        ax.set_facecolor('#f2f6f9')
        for u,v in edges:
            ax.plot(*np.stack([u,v]).T, color=color, lw=1.5)
        ax.scatter(*p.T,s=18,c=color,edgecolors='white',linewidths=.45,zorder=3)
        ax.set(title=name, xlabel='y (pc)',ylabel='z (pc)',aspect='equal',
               xlim=(-bounds,bounds),ylim=(-bounds,bounds))
        ax.text(.04,.94,rf"$\bar m$ = {stats['m_bar']:.3f}    $\bar s$ = {stats['s_bar']:.3f}",
                transform=ax.transAxes,color='#172d47',fontsize=11)
        for spine in ax.spines.values():
            spine.set_color('#bdceda')
    args.out.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out/'trees.png',dpi=175,bbox_inches='tight',pad_inches=.2)
    with (args.out/'statistics.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
