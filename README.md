# CubeCover

Compute a piecewise affine UVW map on a tetrahedral mesh using
[Geolio](https://github.com/Canjia-Huang/geolio)'s implementation of
[CubeCover – Parameterization of 3D Volumes](https://doi.org/10.1111/j.1467-8659.2011.02014.x).
Supply a frame field in tetrahedron order. Frame generation and hexahedral mesh
extraction are separate steps.

| Input mesh | Frame field | Parametrization |
| :---: | :---: | :---: |
| ![Input mesh](.assets/input_mesh.png) | ![Frame field](.assets/frame_field.png) | ![Parametrization](.assets/parametrization.png) |

## Build and test

Use CMake 3.30+, C++20, Eigen, a built Geogram checkout and a recursive Geolio
checkout containing the CubeCover module. Geolio defaults to `../geolio`.
Override it with `-DGEOLIO_DIR=/path/to/geolio`.

```sh
export GEOGRAM_DIR=/path/to/geogram
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
./build/bin/CubeCover --help
```

For multi-configuration generators add `--config Release` when building and
`-C Release` when testing. The executable is then in `build/bin/Release`.

The default build uses Eigen direct rounding. To enable CoMISo, configure
with `-DGEOLIO_ENABLE_COMISO=ON` and supply Geolio's optional dependencies
(including libigl, defaulting to `../libigl`). This enables `--solver comiso`
(the default in that build) and `--solver eigen`.

## Examples

```sh
./build/bin/CubeCover -i data/cube.mesh -f data/cube.fra -s 2 -o build/
./build/bin/CubeCover -i data/bipyramid.mesh -f data/bipyramid.fra --mode seamless -o build/bipyramid.hexex
```

The unit cube has six tetrahedra with identity frames. At scale 2 the ideal
Jacobian determinant is 8. To use an external field, pass the FRA file from
[SH-cross-frame](https://github.com/Canjia-Huang/SH-cross-frame) with the same
tetrahedral mesh used to compute it. For a surface input to SH-cross-frame,
use its exported `_tet.mesh` file here.

## Options

| Option | Meaning |
| --- | --- |
| `-i, --in-mesh` | Required 3D tetrahedral mesh readable by Geogram. |
| `-f, --in-frame, --in-fra` | Required FRA file. Each row gives three finite, right-handed XYZ axes in U, V, W order. |
| `-o, --out` | Output file or existing directory. Defaults to `<stem>.hexex` in the working directory. |
| `-s, --scale` | Positive gradient multiplier, default 1. Unit frames give a target spacing of 1/scale in mesh units. |
| `--mode seamless` | Allow real translations between charts. |
| `--mode grid` | Require integer translations. |
| `--mode igm` | Default. Also snap boundaries and singular edges to the integer grid. |
| `--align-boundary` | Align boundary coordinates in seamless or grid mode. They can remain fractional. |
| `--align-singular-edges` | Snap singular edges to integer grid lines in seamless or grid mode. |

## Output and validity

Both commands write only HEXEX. For input `data/cube.mesh`, passing an existing
directory or a path ending in a directory separator such as `--out results/`
writes `results/cube.hexex`. Missing parent directories are created. A filename
keeps its existing suffix and gains `.hexex` unless it already ends in `.hexex`.
For example, `-o map.v1` writes `map.v1.hexex`. Use distinct names to keep
both solvers' results.

A vertex can have different coordinates in adjacent charts.
HEXEX text output contains the vertex count, XYZ rows, tetrahedron count,
then one row per tetrahedron with four zero-based vertex indices followed
by the four UVW triples in the same order. It omits other attributes.

The CLI reports RMS gradient error, minimum signed Jacobian determinant and
the number of inverted or flat tetrahedra. A successful solve still writes
the map and exits successfully if this count is positive. Inspect the warning
before extraction. Positive determinants alone do not guarantee global injectivity.

## AlgoHexCubeCover

The same build produces a second executable using Geolio's fixed-mesh
AlgoHex solver. It accepts the same tetrahedral mesh and external cell frames.
Both commands default to `igm`. Select `--mode seamless` or `--mode grid`
to relax the constraints.

```sh
./build/bin/AlgoHexCubeCover -i data/cube.mesh -f data/cube.fra --target-hex-cells 8 -o build/target.hexex
./build/bin/AlgoHexCubeCover -i data/cube.mesh -f data/cube.fra -s 2 --mode igm --max-stiffening-iters 3 --repair-iterations 30 -o build/map.hexex
```

| Additional option | Meaning |
| --- | --- |
| `--target-hex-cells N` | Use a positive target count for sizing. Mutually exclusive with explicit `--scale`. |
| `--max-stiffening-iters N` | Maximum number of quadratic solves, including the first. Default 1. |
| `--stiffening-weight W` | Multiply weights of invalid cells by W on each retry. Minimum 1, default 4. |
| `--repair-iterations N` | Nonlinear steps per repair pass. Default 30. Zero disables repair. |

Target count controls map resolution. The reported RMS in this case compares
against the original unscaled frames, so even an exact uniformly scaled map
can have nonzero RMS. The CLI infers facet matchings and boundary axes and
checks angle sums on regular interior edges only. It does not supply singular
edge valences, run QGP3D, modify mesh topology or extract hexes. Repair may
leave invalid tetrahedra. Check the reported count before using the result.
