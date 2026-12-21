# Scientific computing · Theotokis Georgatos

Two projects from my computational astrophysics work at Cardiff and Sheffield. The first tests how much information can be recovered from projected gas velocities. The second integrates gravitating particles and checks the result against an analytic orbit.

## 1 · Recovering the axis of a bipolar H II region

**Seven of nine snapshots gave a projected flow axis within 15° of horizontal.** The median absolute tilt was 11°. The two exceptions were snapshot 169 (+26°) and snapshot 171 (−21°).

![Simulated H II region at a 60° viewing angle. Snapshot 172 shows a blue and a red lobe, a fitted separator and a peak sign agreement of 88.1% at −14.5°.](bipolar/simulation/figure.png)

*PhD simulation · 60° viewing angle · nine 300 × 300 map pairs, snapshots 169–177.*

I used the line of sight velocity maps a to select pixels and compared the sign of each line-of-sight velocity residual with the pixel’s side of a trial dividing line. The pipeline scans 360 orientations and provides the best fitting line perpendicular to which the outflows expand. This can retrieve the collision axis. Based on this image, I proposed a method to retrieve the underlying morphology of an HII region, even if it is severely distorted by projection effects.

Panels A and B show snapshot 172, which had the highest agreement in the series. The dashed line separates the lobes. The fitted flow axis runs perpendicular to it, at −14.5° from horizontal. Panel C compares the sign scan with a robust velocity-plane fit across all nine snapshots.

[Python pipeline](bipolar/analyse.py) · [Estimators](bipolar/methods.py) · [Method and input format](bipolar/README.md) · [Related paper](https://arxiv.org/abs/2607.28174)

### Validation with known flow directions

The raw simulation maps remain private. The runnable example below uses generated maps with known directions to test whether a high score implies an accurate angle.

![Known and recovered flow axes in a seeded demonstration](bipolar/example/figure.png)

In the supplied run, the scan recovered the imposed direction to within 2° in the seven baseline maps. Adding a transverse velocity perturbation to snapshots 3 and 7 shifted the fitted axes by 20° and 12° from their respective inputs. Both still scored above 94% sign agreement. A large score alone cannot establish angular accuracy. These are constructed test cases, separate from the PhD simulation results.

### Run the synthetic benchmark

From the repository root with Python 3.10 or newer, preferably in a virtual environment:

```sh
python -m pip install -r requirements.txt
python bipolar/analyse.py
python -m unittest discover -s bipolar -v
```

Open `outputs/figure.png`. The CSV files contain the snapshot summary and every trial angle's score. The example runs offline after installation, with no research data downloads. Tested using NumPy 2.3.5 and Matplotlib 3.10.8.

[Python tests](bipolar/test_analysis.py) · [Benchmark results](bipolar/example/summary.csv)

## 2 · Direct gravitational N-body integration

**Fortran · OpenMP · Python**  
[Original MSc excerpt](abm2/original-excerpt.md) · [Runnable solver](abm2/src/ABM2.f90) · [Numerical checks](abm2/tests/check.py) · [Method and limitations](abm2/README.md)

The solver uses an Adams–Bashforth predictor, an Adams–Moulton correction and an adaptive history for the cluster run. Python recomputes energy and momentum from exported trajectories. A fixed-step binary provides an independent reference solution.

With GNU Fortran, OpenMP, GNU Make and Python 3 installed:

```sh
make -C abm2 test
make -C abm2 demo
```

## Project history

The physical questions, original N-body solver and simulation analysis come from my research. The Python implementation of the axis methods was developed with AI assistance. The portfolio refactoring, controlled benchmark, documentation and automated tests were also AI-assisted. The synthetic demo starts at the map-analysis stage. It does not run FLASH or reconstruct the full radiative-transfer calculation.
