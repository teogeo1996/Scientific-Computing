"""Infer projected bipolar axes from paired sky maps, or use the built-in benchmark."""
import argparse
import csv
from pathlib import Path
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from methods import find_axis, plane_angle, wrap


def demo():
    """Generate an evolving asymmetric flow with known axes and local contamination."""
    rng = np.random.default_rng(5000)
    x, y = grid((160, 160))
    for i, angle in enumerate([-24, -19, -13, -7, -2, 5, 12, 17, 22]):
        a = np.deg2rad(angle)
        u = x*np.cos(a) + y*np.sin(a)
        w = y*np.cos(a) - x*np.sin(a)
        length = 0.7 + 0.085*i
        flux = np.exp(-((np.abs(u)-length)**2/0.52 + (w/0.54)**2))
        flux *= 1 + 0.3*np.tanh(2*u) + 0.12*np.cos(6*w + u)
        velocity = 5*np.tanh(u/0.72) + 0.8*rng.normal(size=x.shape)
        velocity += (3 if i in (2, 6) else 0)*np.sin(2*w + i/3)*np.exp(-u**2)
        velocity -= 12*np.exp(-((u-1.1)**2+(w-0.55)**2)/0.08)
        yield i+1, velocity, flux, angle


def grid(shape):
    return np.meshgrid(*[-4 + (np.arange(n)+0.5)*8/n for n in shape[::-1]])


def pairs(folder, projection):
    """Join files on snapshot ID. Raw files store x as the first index."""
    def index(field):
        files = {}
        for path in folder.glob(f'{field}_{projection}_*.txt'):
            token = path.stem.split('_')[-1]
            if not token.isdigit():
                continue
            key = int(token)
            if key in files:
                raise ValueError(f'Duplicate {field} for snapshot {key}')
            files[key] = path
        return files

    vel, flux = index('LOSVEL'), index('FreeFree')
    unmatched = sorted(vel.keys() ^ flux.keys())
    if unmatched:
        warnings.warn(f'Skipping unpaired snapshots {unmatched}')
    keys = sorted(vel.keys() & flux.keys())
    if not keys:
        raise ValueError(f'No paired maps for projection {projection} in {folder}')
    for i in keys:
        yield i, np.loadtxt(vel[i]).T, np.loadtxt(flux[i]).T, None


def measure(i, velocity, flux, truth):
    result = find_axis(velocity, flux)
    x, y = grid(velocity.shape)
    mask = np.isfinite(velocity) & np.isfinite(flux)
    mask &= flux > 0.001 * flux[np.isfinite(flux)].max()
    design = np.column_stack((np.ones(mask.sum()), x[mask], y[mask]))
    if np.linalg.matrix_rank(design) < 3:
        raise ValueError(f'Snapshot {i} lacks two-dimensional coverage')
    residual = velocity - result['systemic']
    row = dict(snapshot=i, pixels=result['n'], mean_velocity=result['systemic'],
               axis_deg=result['axis'], separator_deg=wrap(result['axis']+90),
               peak_agreement=result['fmax'], ties=len(result['tied_axes']),
               plane_deg=plane_angle(x, y, residual, mask),
               huber_deg=plane_angle(x, y, residual, mask, robust=True),
               injected_deg=truth)
    return row, result, np.where(mask, residual, np.nan)


def plot(rows, example, path, label):
    fig = plt.figure(figsize=(12, 7.4), facecolor='white')
    ink, teal, gold = '#142c46', '#00786e', '#ab5514'
    plt.rcParams.update({'font.size': 10, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': ink, 'ytick.color': ink, 'axes.edgecolor': '#bccad3'})
    fig.text(.072, .933, 'Recovering a bipolar flow axis', size=20, weight='bold')
    fig.text(.073, .89, label + '   /   8 pc field   /   0.1% emission cut', size=11)
    gs = fig.add_gridspec(2, 2, left=.075, right=.972, top=.79, bottom=.117,
                          width_ratios=[1, 1.16], hspace=.67, wspace=.30)
    sky = fig.add_subplot(gs[:, 0])
    score = fig.add_subplot(gs[0, 1])
    track = fig.add_subplot(gs[1, 1])
    row, data, image = example
    cap = np.nanpercentile(abs(image), 99)
    sky.set_facecolor('#eef3f6')
    im = sky.imshow(image, origin='lower', extent=(-4,4,-4,4), cmap='RdBu_r',
                    vmin=-cap, vmax=cap, interpolation='nearest')
    a = np.deg2rad(row['axis_deg'])
    t = np.array([-6, 6])
    sky.plot(-t*np.sin(a), t*np.cos(a), '--', color=ink, lw=1.6)
    sky.set(xlim=(-4,4), ylim=(-4,4), xlabel='x (pc)', ylabel='y (pc)')
    sky.set_title(f"A    Snapshot {row['snapshot']}   /   dashed separator", loc='left', pad=12, weight='bold')
    fig.colorbar(im, ax=sky, orientation='horizontal', pad=.135, fraction=.06,
                 aspect=36, extend='both', label='Relative line-of-sight velocity (km/s)')
    score.plot(data['axes'], data['score'], color=teal, lw=2)
    score.scatter(row['axis_deg'], row['peak_agreement'], color=gold, zorder=5)
    score.set(xlim=(-90,90), xticks=[-90,-45,0,45,90], xlabel='Trial flow axis (degrees)',
              ylabel='Sign agreement')
    score.set_title(f"B    Best angle {row['axis_deg']:+.1f}°   /   {row['peak_agreement']:.1%} agreement",
                    loc='left', pad=12, weight='bold')
    ids = [r['snapshot'] for r in rows]
    for key, name, color, style in [('axis_deg','Sign scan',teal,'o-'),
                                    ('huber_deg','Robust plane',gold,'s--'),
                                    ('injected_deg','Known axis',ink,':')]:
        if rows[0][key] is not None:
            track.plot(ids,[r[key] for r in rows], style, color=color, ms=4, lw=1.9, label=name)
    track.set(xlabel='Snapshot ID', ylabel='Flow axis (degrees)')
    if len(ids) <= 10:
        track.set_xticks(ids)
    track.set_title('C    Axis estimates across snapshots', loc='left', pad=12, weight='bold')
    track.legend(loc='best', fontsize=8, frameon=False)
    for ax in (score,track):
        ax.grid(axis='y', alpha=.24)
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(path, dpi=170)
    plt.close(fig)


def run(folder, projection, out):
    source = demo() if folder is None else pairs(folder, projection)
    rows, curves, example = [], [], None
    for item in source:
        row, data, image = measure(*item)
        rows.append(row)
        curves.append(data['score'])
        if example is None or row['peak_agreement'] > example[0]['peak_agreement']:
            example = row, data, image
    out.mkdir(parents=True, exist_ok=True)
    with (out/'summary.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    labels = ['angle_deg'] + [str(r['snapshot']) for r in rows]
    np.savetxt(out/'scores.csv', np.column_stack([data['axes'], *curves]),
               delimiter=',', header=','.join(labels), comments='')
    label = 'Controlled synthetic benchmark' if folder is None else f'Simulation maps at {projection}°'
    plot(rows, example, out/'figure.png', label)
    print(f'{len(rows)} snapshots written to {out}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--maps', type=Path, help='Directory of raw text pairs. Omit for demo.')
    parser.add_argument('--projection', type=int, default=60)
    parser.add_argument('--out', type=Path, default=Path('outputs'))
    args = parser.parse_args()
    run(args.maps, args.projection, args.out)
