# How do magnetic fields affect stellar clustering?

**Theotokis Georgatos** · Python · Graph algorithms · Spatial statistics

In simulations of colliding molecular clouds, stars can form near a central hub or across a more extended network of filaments. How can we quantify the difference from their projected positions alone?

I implemented Kruskal’s algorithm to connect every star system with the shortest possible network of edges without cycles. This minimum spanning tree (MST) captures local spacing. The mean distance across all pairs captures how spread out the population is overall.

## Results from the paper

In the middle column of Figure 9, the collision speed is fixed at 3.6 km/s. Compare the extended network in the top two rows with the compact group in the bottom two. The initial magnetic field changes from 0 to 5 µG. Within each pair of rows, the first shows formation sites and the second shows final positions.

![Figure 9. Projected spanning trees at three collision speeds and two magnetic field strengths](figures/figure9.png)

Figure 10 summarises the trees using two dimensionless statistics. Hub–filament systems occupy the lower-left group and more dispersed spider’s-web systems occupy the upper-right group. Blue, yellow and red represent 0, 2 and 5 µG. Symbol shape encodes collision speed. Small and large symbols show formation and final positions respectively.

![Figure 10. Normalised tree length versus normalised mean separation](figures/figure10.png)

Figures 9 and 10 © Theotokis Georgatos & Anthony P. Whitworth (2026), [The influence of magnetic fields in Cloud–Cloud Collisions](https://doi.org/10.1093/mnras/stag855), MNRAS 549, stag855, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cropped from pages 11–12 of the [authors’ preprint](https://arxiv.org/pdf/2601.09794) and rendered as PNG. Captions rewritten for this repository.

## Run the synthetic experiment

The original simulation catalogues are absent from this repository. The example below uses synthetic coordinates and does not regenerate Figures 9 or 10.

Each sample has 78 points. Six fixed outer points give both samples the same convex hull. Only the interior distribution changes. With point count and area held constant, the hub has a shorter tree (4.74 versus 7.00 pc) and a smaller mean pairwise separation.

![Controlled comparison of a hub and a dispersed sample](example/trees.png)

Run these commands from the stellar_mst directory.

```bash
python -m pip install -r requirements.txt
python analyse.py --out outputs
python -m unittest -v
```

The demo uses seed 855 and writes a plot and a CSV. Compare your output with [the reference statistics](example/statistics.csv).

### Use your own data

```bash
python analyse.py initial.txt final.txt --out comparison
```

Supply one or two whitespace-separated files with two columns per row, y and z in parsecs. Prefix comments with #. Each sample requires at least three distinct, non-collinear points. Repeated coordinates are rejected. Each catalogue is analysed independently.

### Implementation and limits

- [mst.py](mst.py) preserves the Kruskal and union–find routines from my research script. Union by rank and path compression keep track of connected components. Sorting all candidate edges takes O(N² log N) time and storing them takes O(N²) memory.
- [analyse.py](analyse.py) calculates the convex hull area A, total tree length L and mean distance d over distinct unordered pairs. For N points the normalised statistics are **m̄ = L / √(NA)** and **s̄ = d / √(A/π)**. Outlying points can strongly influence the hull area and both statistics.
- [test_mst.py](test_mst.py) checks a known geometry, agreement with SciPy, invariance under transformations and invalid inputs.

The command-line wrapper, synthetic example, tests and documentation were prepared with AI assistance for this portfolio.
