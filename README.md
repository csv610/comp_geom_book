# Modern Computational Geometry using C++23

A comprehensive book and companion C++23 library covering discrete and
computational geometry, following the *Handbook of Discrete and
Computational Geometry* (3rd edition) by Goodman, O'Rourke, and Tóth.

## Project Structure

```
CompGeom/
├── book/
│   ├── main.tex              # LaTeX master that \includes every chapter
│   ├── chNN-<topic>.tex      # Compiled LaTeX chapters (authored, richest source)
│   ├── chapters/             # Abridged markdown summaries of each chapter
│   │   ├── part1-combinatorial-discrete-geometry/   # ch01–14
│   │   ├── part2-polytopes-polyhedra/               # ch15–20
│   │   ├── part3-topology/                          # ch21–25
│   │   ├── part4-algorithms/                       # ch26–37
│   │   ├── part5-data-structures/                  # ch38–43
│   │   ├── part6-computational-techniques/         # ch44–48
│   │   └── part7-applications/                      # ch49–68
│   ├── book-build.sh          # Reproducible pandoc + LaTeX book build
│   └── lstlisting-filter.lua     # Pandoc filter for C++ code listings
├── include/geom/           # Header-only C++23 library
│   ├── core/               # Primitives: Point, Vector, Line, Segment, Plane, BBox, Polygon, Matrix
│   ├── convex_hull/        #  Andrew, Graham, Quickhull (2D & 3D)
│   ├── voronoi/            #  Fortune's algorithm
│   ├── delaunay/           #  Bowyer-Watson Delaunay triangulation
│   ├── range_searching/    #  KD-Tree, Range Tree, Interval Tree
│   ├── point_location/     #  Trapezoidal map
│   ├── proximity/          #  Closest pair, Nearest neighbor
│   ├── arrangements/       #  DCEL-based planar arrangements
│   ├── shortest_paths/     #  Visibility graph, A* pathfinding
│   ├── robust/             #  Exact predicates, interval arithmetic
│   ├── mesh/               #  Triangulation, refinement
│   ├── topology/           #  Simplicial complex, persistent homology
│   └── ...                 #  ~50 further topic areas (see include/geom)
├── tests/                  # Google Test unit tests (11 suites)
├── examples/               # Runnable example programs (6)
├── CMakeLists.txt
└── CMakePresets.json
```

## Building the C++ library

```bash
cmake --preset default
cmake --build --preset default
ctest --preset default
```

## Building the book

```sh
cd book && ./book-build.sh        # compile book/main.pdf via latexmk
```

The `.tex` chapters in `book/` are the authoritative, edited source of the
book; `main.tex` is the document that includes them all. The output is
`book/main.pdf`.

## Requirements

- C++23 compatible compiler (Clang 17+, GCC 14+, MSVC 2022 17.8+)
- CMake 3.28+
- Book: latexmk with a LaTeX distribution (pdflatex, amsthm, tikz, listings)

## Features

- **Modern C++23**: concepts, `std::ranges`, `std::span`, `std::optional`, `<=>`, `constexpr`, `std::print`
- **Header-only**: only `convex_hull`, `packing`, `proximity`, `range_searching`, `robust` have implementations; other `include/geom/` directories are placeholders for future development
- **Comprehensive** — 68 chapters covering the full HDCG curriculum (book only)
- **Correct** — all tests pass; exact predicates for robust computation
