# From projected velocities to a flow direction

The demo constructs paired maps on an 8 pc square grid with a fixed random seed. It includes a bipolar velocity field, asymmetric brightness, noise and a local velocity anomaly. Snapshots 3 and 7 also have a transverse perturbation. Each frame is an independent diagnostic example. Snapshot IDs are labels, not a calibrated physical time axis.

## External data

Run from the repository root with a folder containing plain numeric text arrays:

```sh
python bipolar/analyse.py --maps /path/to/maps --projection 60 --out results
```

The convention is `FreeFree_60_169.txt` and `LOSVEL_60_169.txt`, with the final integer identifying the snapshot. Each raw array has x along the first index. Both are transposed on load. The origin is the map centre. Velocity is in km/s and already line-of-sight averaged. Free–free intensity is used only for selection. The code reports unpaired files, rejects duplicate IDs and checks for non-finite or degenerate input.

## Estimators

1. Subtract the mean of all finite velocity pixels, including any finite background pixels. This follows the recovered fixed-mask analysis. A zero-padded background can affect that reference.
2. Select finite pairs with emission strictly above 0.001 times the finite peak. Hold this pixel set fixed for the entire scan.
3. Evaluate 360 axial angles from −90° to +89.5° in 0.5° steps. For each angle, project coordinates onto the trial flow direction, x′ = x cos θ + y sin θ. Count positive and negative products of x′ with the velocity residual. Divide the larger count by the number of selected pixels. Zero products remain in the denominator. No image resampling is required.
4. Choose the maximiser nearest horizontal, breaking any remaining tie toward the smaller signed angle. The perpendicular Y′ separator is the dashed line in panel A. The angle displayed in panel B refers to X′. Angles are equivalent modulo 180°.
5. Compare with ordinary least squares and a robust Huber-weighted fit to a velocity plane, both including an intercept. Panel C shows the robust fit. The summary also contains the ordinary fit. Panels A and B use the highest-scoring snapshot, with colours clipped at its 99th absolute velocity percentile.

The score is an in-sample diagnostic. It is neither a detection probability nor a binomial p-value. The procedure optimises over angles and neighbouring map pixels can be correlated. The half-degree spacing is a numerical grid choice, not a confidence interval. The scan is pixel-based. It does not implement a separate column-averaged significance test.

## Outputs

- `summary.csv` records ID, selected count, velocity reference, axial and perpendicular directions, maximum score, number of tied angles, plane estimates and the known axis when supplied.
- `scores.csv` contains a row for each trial angle and one score column per snapshot.
- `figure.png` shows the velocity map, score curve and comparison across snapshots.

The pipeline processes one pair at a time. It keeps only the summary, score vectors and best example for plotting. Each run replaces its three output files.
