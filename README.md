# filament-processing

C++ routines, exposed to Python through [pybind11](https://github.com/pybind/pybind11), for finding and linking rod-like filament segments in 3D point data. Each filament is an ordered polyline of 3D points. The library scores pairs of filaments for proximity and alignment, fits circles to candidate joins, and selects end-to-end connections that form longer chains. The example workflow applies this to X-ray data of steel rods.

## Repository contents

| Path | Description |
| --- | --- |
| `filamentProcessing.h`, `filamentProcessing.cpp` | Core `FilamentProcessing` class: SVD cylinder approximation, pairwise distance and alignment scores, circle fitting, endpoint scoring. |
| `prune_edges.h` | `Edge` struct and the declaration of the degree-constrained edge selection. |
| `wrapper.cpp` | pybind11 bindings that define the `filamentprocessing` Python module. |
| `CMakeLists.txt` | Build script for the Python extension module. |
| `compile.sh` | Helper script that runs the CMake build from `build/`. |
| `example_mergeSegments.py` | End-to-end example: loads pickled segments, joins them over several rounds, and plots length histograms. |
| `test_filamentprocessing.py` | Interactive exploration script, not an automated test suite. |
| `deps/flat_hash_map/` | Git submodule: [skarupke/flat_hash_map](https://github.com/skarupke/flat_hash_map), a header-only hash map. |
| `boost/` | Small standalone Boost experiment (`main.cpp`) that prototypes the edge-pruning logic. Not part of the Python module. |

## Requirements

- A C++17 compiler
- CMake 3.12 or newer
- [Eigen](https://eigen.tuxfamily.org/) 3.4 or newer (the code uses `Eigen::Vector<T, N>`)
- [Intel oneTBB](https://github.com/oneapi-src/oneTBB), used for parallel loops
- [Boost](https://www.boost.org/) headers (`boost/functional/hash.hpp`)
- [pybind11](https://github.com/pybind/pybind11)
- Python with NumPy. The example also uses SciPy, NetworkX, and Matplotlib.

The code was developed on macOS with Homebrew-installed libraries and Python 3.8. Other platforms and Python versions are untested.

## Building

Clone with the submodule:

```bash
git clone --recurse-submodules https://github.com/yeonsu-jung/filament-processing.git
cd filament-processing
```

If you cloned without `--recurse-submodules`, run `git submodule update --init` before building.

Build the extension:

```bash
mkdir -p build && cd build
cmake ..
make -j4
```

The build writes `filamentprocessing.<python-tag>.so` to the repository root. The `.so` file is ignored by git. Run Python from that directory, or add it to `PYTHONPATH`.

> **Note:** `CMakeLists.txt` currently sets `pybind11_DIR` and `Eigen3_DIR` to paths on the author's machine. Edit those two `set(...)` lines to match your system before building. A `-D` flag will not override them because the values are set as normal variables.

## Quick start

Each filament is a NumPy array of shape `(N, 3)` with `float64` dtype, with points ordered along the filament.

```python
import numpy as np
import filamentprocessing as fpm

# filaments: list of (N_i, 3) float64 arrays, each ordered along its rod
filaments = [np.asarray(seg, dtype=np.float64) for seg in segments]

fp = fpm.FilamentProcessing(filaments, 30.0, 0.1, 1.0)
#                           filaments, distance_threshold, align_limit, shrinkage

# 1. Coarse candidate pairs from SVD cylinders
fp.calculate_svd_scores(30.0, 0.1)
svd_pairs = fp.get_svd_ij()

# 2. Pairwise distance / alignment / fitting scores for candidate pairs
fp.calculate_filament_distance_matrix(30.0, 0.1)
pairs = fp.get_ij()          # list of (i, j)
scores = fp.get_scores()     # list of (distance, alignment, fitting error)

fp.calculate_filament_fitting_matrix()
fitting = fp.get_fitting_scores()

# 3. End-to-end linking
fp.calculate_end_to_end_properties(10, 1.0)  # endpoints averaged over 10 points
fp.calculate_end_to_end_scores(30.0, 0.5)    # distance and same-side tests
end_pairs = fp.get_end_ab()                  # endpoint index pairs
end_scores = fp.get_end_scores()             # (distance, alignment) per pair

edges = fp.prune_edges(30.0, 0.15)           # list of Edge(u, v, weight)
```

Endpoint indices are numbered per filament: filament `k` has endpoints `2k` (start) and `2k + 1` (end).

The constructor's `shrinkage` argument scales the SVD cylinder endpoints. The two threshold arguments are stored but not used by the methods above, which take their own thresholds.

## Method overview

1. **SVD cylinders (`calculate_svd_scores`).** Each filament is approximated by a cylinder along its principal axis, with a radius set by its maximum perpendicular deviation. Cylinder pairs that are close and aligned become candidate pairs.
2. **Pairwise scores (`calculate_filament_distance_matrix`).** For each candidate pair, the minimum distance between segments is computed with a Lumelsky-style closest-point search. The score records distance, alignment, and the circle-fit error of the joined pair.
3. **Circle fitting (`circlefit_rod`, `calculate_filament_fitting_matrix`).** `circlefit_rod` projects a filament onto its two leading principal axes, fits a circle to that projection with Taubin's method, and returns points on the fitted circle along the rod's axis. The fitting score is the mean distance between each joined point and its fitted counterpart.
4. **Endpoint analysis (`calculate_end_to_end_properties`, `calculate_end_to_end_scores`).** Endpoints are projected onto the local principal line to get corrected endpoints and tangents. Each endpoint pair from different filaments is scored on distance and alignment. Pairs are rejected when the endpoints are not on the same side of their filaments, using the inward direction.
5. **Edge selection (`prune_edges`).** Edges below the distance and alignment thresholds are sorted by distance. The endpoints of each filament are linked first. Then edges are added greedily, keeping every node at degree 2 or less and never closing a cycle. The result is a set of chains.

## Python API

| Method | Input | Returns |
| --- | --- | --- |
| `FilamentProcessing(filaments, dist, align, shrinkage)` | list of `(N, 3)` arrays | object |
| `calculate_svd_scores(contact_limit, align_limit)` | thresholds | — |
| `get_svd_cylinders()` | — | 7-vectors: start `(x, y, z)`, end `(x, y, z)`, radius |
| `get_svd_ij()` / `get_svd_scores()` | — | candidate pairs / scores |
| `calculate_filament_distance_matrix(dist, align)` | thresholds | — |
| `get_ij()` / `get_scores()` | — | pairs / `(distance, alignment, fitting)` |
| `get_closest_points()` | — | closest points for each pair |
| `calculate_filament_fitting_matrix()` / `get_fitting_scores()` | — | fitting error per candidate pair |
| `circlefit_rod(points, linearity_threshold, radius_threshold)` | `(N, 3)` array | fitted `(N, 3)` curve |
| `calculate_end_to_end_properties(n, shrinkage)` | averaging window | — |
| `get_end_points()`, `get_end_tangents()`, `get_corrected_end_points()` | — | per-endpoint vectors |
| `calculate_end_to_end_scores(dist, same_side)` | thresholds | — |
| `get_end_ab()` / `get_end_scores()` | — | endpoint pairs / `(distance, alignment)` |
| `prune_edges(dist, align)` | thresholds | list of `Edge` (`u`, `v`, `weight`) |

Methods that compute scores should be called in the order shown in the quick start. Each one uses results from the step before it.

## Example workflow

`example_mergeSegments.py` runs a multi-round linking procedure. It starts from pruned segments in `pruned_segments.pkl`, links endpoints with `prune_edges`, merges each cluster back into a single curve, and repeats for up to 20 rounds. It saves a length histogram per round to `histograms/`.

The input pickle is not included in the repository. The script expects a list of `(N, 3)` NumPy arrays.

```bash
python example_mergeSegments.py
```

## Known limitations

- Several files contain hard-coded absolute paths from the author's machine, including the CMake paths above, `compile.sh`, and the data path in `test_filamentprocessing.py`. Update them before use.
- `test_filamentprocessing.py` calls the constructor with three arguments. The current signature takes four.
- The `Segments.prune_segments` method in the example is not used by the main workflow and refers to an undefined name.
- Filament data must be ordered along the rod. Points that are out of order will give wrong endpoint and tangent estimates.

## License

No license has been chosen yet. Without one, others have no permission to use, copy, or modify the code.
