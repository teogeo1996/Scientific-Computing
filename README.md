# Scientific computing · Theotokis Georgatos

Three projects from my astrophysics research at Cardiff and Sheffield explore how to infer a flow direction from projected gas velocities, measure stellar clustering and integrate gravitational orbits.

## 1 · Recovering the axis of a bipolar H II region

### From FLASH snapshots to synthetic observations

How much of a bipolar region’s shape can we see from a single viewing angle? I used the same simulated region to explore this question from several directions. Compare the first and last columns below. The two lobes become harder to distinguish as they overlap in projection. The lower row shows how the gas motion adds information that the outline alone can hide.

![The same region viewed at 90°, 75°, 60° and 30°. Emission measure appears above the corresponding line-of-sight velocity maps.](bipolar/freefree/figure6.png)

*Figure 6 from [Georgatos, Whitworth, Wünsch & Zavagno (2026)](https://arxiv.org/pdf/2607.28174#page=9). Each column shows the same instant, 0.15 Myr after the first OB star forms. The yellow lines mark the fitted dividing axes.*

I wrote a Python pipeline that reads FLASH snapshots with yt, calculates the free–free emissivity of the ionised gas and integrates it along each line of sight. The original configuration covers **41 snapshots × 7 viewing angles = 287 maps**, each 300 × 300 pixels. MPI distributes viewing angles across processes, and each projection can use multiple threads.

[Projection code](bipolar/freefree/project.py) · [Run the seven-angle demo](bipolar/freefree/README.md) · [Validation tests](bipolar/freefree/test_project.py)

The paper shows emission measure and emission-measure-weighted velocities. The linked code produces bolometric free–free maps, which also depend on gas temperature. Use `--convention paper` for the viewing directions above. The velocity maps are a separate input to the analysis below.

### Recovering the flow axis from velocity signs

**Seven of nine snapshots gave a projected flow axis within 15° of horizontal.** The median absolute tilt was 11°. The two exceptions were snapshot 169 (+26°) and snapshot 171 (−21°).

![Simulated H II region at a 60° viewing angle. Snapshot 172 shows a blue and a red lobe, a fitted separator and a peak sign agreement of 88.1% at −14.5°.](bipolar/simulation/figure.png)

*PhD simulation · 60° in the original script convention · nine 300 × 300 map pairs, snapshots 169–177.*

I used the free–free map to select bright pixels. For each of 360 trial orientations, I compared the sign of each pixel’s line-of-sight velocity residual with the side of the dividing line it occupied. The line with the highest agreement estimates the boundary between the two lobes. Its perpendicular gives the projected flow axis.

Panels A and B show snapshot 172, which had the highest agreement in the series. The dashed line separates the lobes. The fitted flow axis runs perpendicular to it, at −14.5° from horizontal. Panel C compares the sign scan with a robust velocity-plane fit across all nine snapshots.

[Python pipeline](bipolar/analyse.py) · [Estimators](bipolar/methods.py) · [Method and input format](bipolar/README.md) · [Related paper](https://arxiv.org/abs/2607.28174)

### Validation with known flow directions

The raw simulation maps remain private. The runnable example below uses generated maps with known directions to test whether a high score implies an accurate angle.

![Known and recovered flow axes in a seeded demonstration](bipolar/example/figure.png)

In the supplied run, the scan recovered the imposed direction to within 2° in the seven baseline maps. Adding a transverse velocity perturbation to snapshots 3 and 7 shifted the fitted axes by 20° and 12° from their respective inputs. Both still scored above 94% sign agreement. These are constructed test cases, separate from the PhD simulation results.

### Run the synthetic benchmark

From the repository root with Python 3.10 or newer, preferably in a virtual environment:

```sh
python -m pip install -r requirements.txt
python bipolar/analyse.py
python -m unittest discover -s bipolar -v
```

Open `outputs/figure.png`. The CSV files contain the snapshot summary and every trial angle's score. The example runs offline after installation, with no research data downloads. Tested using NumPy 2.3.5 and Matplotlib 3.10.8.

[Python tests](bipolar/test_analysis.py) · [Benchmark results](bipolar/example/summary.csv)

## 2 · How do magnetic fields affect stellar clustering?

**Theotokis Georgatos** · Python · Graph algorithms · Spatial statistics

In simulations of colliding molecular clouds, stars can form near a central hub or across a more extended network of filaments. The resulting distribution can be affected by both collision velocities and magnetic fields. How can we quantify the difference from their projected positions alone and how do their initial positions and final positions compare?

To answer this, I implemented Kruskal’s algorithm to construct the minimum spanning tree (MST) to connect every star system with the shortest possible network of edges and capture their local spacing. I then compared the distances of the MST with the mean distance between sinks across all pairs to compare the clustering. 

### Results from the paper

In the middle column of Figure 9, the collision speed is fixed at 3.6 km/s. Compare the extended network in the top two rows with the compact group in the bottom two. The initial magnetic field changes from 0 to 5 µG. Within each pair of rows, the first shows formation sites and the second shows final positions.

![Figure 9. Projected spanning trees at three collision speeds and two magnetic field strengths](stellar_mst/figures/figure9.png)

Figure 10 summarises the trees using two dimensionless statistics. Hub–filament systems occupy the lower-left group and more dispersed spider’s-web systems occupy the upper-right group. Blue, yellow and red represent 0, 2 and 5 µG. Symbol shape encodes collision speed. Small and large symbols show formation and final positions respectively.

![Figure 10. Normalised tree length versus normalised mean separation](stellar_mst/figures/figure10.png)

Figures 9 and 10 © Theotokis Georgatos & Anthony P. Whitworth (2026), [The influence of magnetic fields in Cloud–Cloud Collisions](https://doi.org/10.1093/mnras/stag855), MNRAS 549, stag855, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cropped from pages 11–12 of the [authors’ preprint](https://arxiv.org/pdf/2601.09794) and rendered as PNG. Captions rewritten for this repository.

### Run the synthetic experiment

The original simulation catalogues are absent from this repository. The example below uses synthetic coordinates and does not regenerate Figures 9 or 10.

Each sample has 78 points. Six fixed outer points give both samples the same convex hull. Only the interior distribution changes. With point count and area held constant, the hub has a shorter tree (4.74 versus 7.00 pc) and a smaller mean pairwise separation.

![Controlled comparison of a hub and a dispersed sample](stellar_mst/example/trees.png)

Run these commands from the stellar_mst directory.

```bash
python -m pip install -r requirements.txt
python analyse.py --out outputs
python -m unittest -v
```

The demo uses seed 855 and writes a plot and a CSV. Compare your output with [the reference statistics](stellar_mst/example/statistics.csv).

### Use your own data

```bash
python analyse.py initial.txt final.txt --out comparison
```

Supply one or two whitespace-separated files with two columns per row, y and z in parsecs. Prefix comments with #. Each sample requires at least three distinct, non-collinear points. Repeated coordinates are rejected. Each catalogue is analysed independently.

### Implementation and limits

- [mst.py](stellar_mst/mst.py) preserves the Kruskal and union–find routines from my research script. Union by rank and path compression keep track of connected components. Sorting all candidate edges takes O(N² log N) time and storing them takes O(N²) memory.
- [analyse.py](stellar_mst/analyse.py) calculates the convex hull area A, total tree length L and mean distance d over distinct unordered pairs. For N points the normalised statistics are **m̄ = L / √(NA)** and **s̄ = d / √(A/π)**. Outlying points can strongly influence the hull area and both statistics.
- [test_mst.py](stellar_mst/test_mst.py) checks a known geometry, agreement with SciPy, invariance under transformations and invalid inputs.


## 3 · Direct gravitational N-body integration

**Fortran · OpenMP · Python**  
[Original MSc excerpt](abm2/original-excerpt.md) · [Runnable solver](abm2/src/ABM2.f90) · [Numerical checks](abm2/tests/check.py) · [Method and limitations](abm2/README.md)

The solver uses an Adams–Bashforth predictor, an Adams–Moulton correction and an adaptive history for the cluster run. Python recomputes energy and momentum from exported trajectories. A fixed-step binary provides an independent reference solution.

With GNU Fortran, OpenMP, GNU Make and Python 3 installed:

```sh
make -C abm2 test
make -C abm2 demo
```

## Project history

The physical questions, original N-body solver and simulation analysis come from my research. The Python implementation of the axis methods was developed with AI assistance. The portfolio refactoring, controlled benchmark, documentation and automated tests were also AI-assisted. The synthetic velocity benchmark starts at the map-analysis stage. It does not run FLASH or reconstruct the full radiative-transfer calculation.
