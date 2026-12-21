"""Project bolometric thermal bremsstrahlung from FLASH snapshots or a toy grid."""
import argparse
from pathlib import Path

import numpy as np
import yt


def freefree_bolometric(field, data):
    """Hydrogen-only model with a unit, frequency-averaged Gaunt factor."""
    rho = data["dens"].to("g/cm**3")
    ne = data["ihp "] * rho / data.ds.quan(1.67e-24, "g")
    temperature = data["temp"].to("K") / data.ds.quan(1, "K")
    coefficient = data.ds.quan(1.426e-27, "erg*cm**3/s")
    eps = coefficient * ne**2 * np.sqrt(temperature)
    eps[data["euve"] <= 0] = 0
    return eps


def view(theta, convention="original"):
    """Return the original script or paper sightline, with north at +y."""
    angle = np.deg2rad(theta)
    if convention == "paper":
        return [-np.cos(angle), 0., np.sin(angle)], [0., 1., 0.]
    return [np.sin(angle), 0., np.cos(angle)], [0., 1., 0.]


def toy_grid():
    """Two smooth lobes along x for testing without private FLASH data."""
    n = 48
    a = (np.arange(n) + .5) / n - .5
    x, y, z = np.meshgrid(a, a, a, indexing="ij")
    lobes = np.exp(-((np.abs(x)-.21)**2 + y*y + z*z)/.016)
    one = np.ones_like(x)
    return yt.load_uniform_grid({
        "dens": (1.67e-21 * (.01 + lobes), "g/cm**3"),
        "ihp ": (one, ""),
        "euve": ((lobes > .001).astype(float), ""),
        "temp": (1.e4 * one, "K"),
    }, x.shape, length_unit="pc", periodicity=(False,)*3)


def project(ds, angles, pixels, threads, output, index, mpi, convention="original"):
    field = ("gas", "freefree_bol")
    ds.add_field(field, function=freefree_bolometric, units="erg/s/cm**3",
                 sampling_type="cell", force_override=True)
    jobs = yt.parallel_objects(angles, njobs=-1) if mpi else angles
    for theta in jobs:
        normal, north = view(theta, convention)
        result = yt.off_axis_projection(
            ds, ds.domain_center, normal, ds.domain_width[0],
            (pixels, pixels), field, north_vector=north,
            method="integrate", num_threads=threads,
        )
        values = result.to_value("erg/s/cm**2")
        if not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError(f"Invalid projection for {index}, {theta} degrees")
        path = output / f"FreeFree_{theta}_{index}.txt"
        np.savetxt(path, values)
        print(path, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--demo", action="store_true")
    source.add_argument("--input", type=Path, help="Directory with FLASH plot files")
    parser.add_argument("--prefix", default="clouds5e3_hdf5_plt_cnt_")
    parser.add_argument("--start", type=int, default=164)
    parser.add_argument("--end", type=int, default=204)
    parser.add_argument("--angles", nargs="+", type=int, default=list(range(0, 91, 15)))
    parser.add_argument("--convention", choices=["original", "paper"], default="original")
    parser.add_argument("--pixels", type=int, default=300)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--mpi", action="store_true", help="Distribute angles across MPI ranks")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.start > args.end or min(args.threads, args.pixels) < 1:
        parser.error("Check snapshot range, pixel count and thread count")
    if len(set(args.angles)) != len(args.angles):
        parser.error("Angles must be unique")
    if args.mpi and not yt.enable_parallelism():
        parser.error("Launch with multiple MPI ranks and mpi4py installed")
    out = args.out or Path("demo_maps" if args.demo else "freefree_maps")
    if args.convention == "paper":
        out = out / "paper"
    out.mkdir(parents=True, exist_ok=True)
    for i in ([0] if args.demo else range(args.start, args.end+1)):
        ds = toy_grid() if args.demo else yt.load(str(args.input / f"{args.prefix}{i:04d}"))
        project(ds, args.angles, args.pixels, args.threads, out, i, args.mpi, args.convention)
        del ds


if __name__ == "__main__":
    main()
