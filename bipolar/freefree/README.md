# Multi-angle free–free projections

[Python source](project.py) · [Tests](test_project.py) · [Velocity analysis](../README.md)

This adaptation of my FLASH post-processing script uses yt to project ionised gas along several lines of sight. The demo creates a pair of smooth lobes on a 48³ grid. Looking down their common axis superposes the lobes and nearly doubles the peak surface brightness.

## Run locally

From this directory in a Python virtual environment, run

```sh
python -m pip install -r requirements.txt
python project.py --demo
python -m unittest -v
```

The seven files in `demo_maps/` contain 300 × 300 numeric arrays. Snapshot 0 denotes the toy grid. The tests check the sightlines, projected shape, peak enhancement and approximate conservation of the summed map at fixed pixel scale.

## Process FLASH data

```sh
python project.py --input /path/to/plots --start 164 --end 204 --threads 4
```

The default prefix is `clouds5e3_hdf5_plt_cnt_` followed by a four-digit snapshot number. Both endpoints are included. Change the prefix with `--prefix`. Each snapshot is loaded once per process. For example, `freefree_maps/FreeFree_60_169.txt` holds the 60° projection of snapshot 169. Repeated runs overwrite matching files. Use a fresh `--out` directory for each simulation.

With MPI and mpi4py installed, distribute angles between ranks. This example requests four projection threads per rank. Match those settings to the CPU allocation and yt build.

```sh
mpiexec -n 2 python project.py --demo --mpi --threads 4 --out parallel_demo
```

Replace `--demo` with `--input /path/to/plots` for simulations. The original research settings requested 40 threads per projection. This version defaults to one.

## Which angle?

![Four views of the same H II region with corresponding gas velocities](figure6.png)

*Figure 6 from Georgatos, Whitworth, Wünsch & Zavagno (2026), [Bipolar H II regions produced by Cloud–Cloud Collisions](https://arxiv.org/pdf/2607.28174v2#page=9), cropped from page 9. From left to right the paper angles are 90°, 75°, 60° and 30°.*

| Option | Sightline (x, y, z) | 0° | 90° |
| --- | --- | --- | --- |
| `--convention original` (default) | (sin θ, 0, cos θ) | +z | +x |
| `--convention paper` (Eq. 3) | (−cos θ, 0, sin θ) | −x | +z |

Both keep north along +y. Paper-mode files go into a separate `paper/` subdirectory. The same numerical angle can select different gas projections. Pair each map only with a velocity map made using the same sightline, orientation, extent, resolution and snapshot.

```sh
python project.py --demo --convention paper --angles 90 75 60 30
```

## Physical assumptions

The model assumes pure hydrogen, equal electron and ion densities, a unit frequency-averaged Gaunt factor and optically thin emission. It uses FLASH fields `dens`, `temp`, `ihp ` (including the trailing space) and `euve`. Cells with non-positive euve contribute zero. The code integrates 1.426 × 10⁻²⁷ nₑ² √T in cgs units across the box and writes power per projected area in erg s⁻¹ cm⁻². There is no distance or instrument calibration.

Figure 6 illustrates the viewing geometry. Its upper panels show emission measure, which omits the temperature factor. The lower panels require velocity data. This script alone cannot reproduce either row. The public demo uses generated data. The research snapshots are private.
