# How SkySolve works

SkySolve does "blind" plate solving: it finds where a picture points with no hint about position, scale, rotation or lens.

```mermaid
flowchart LR
    A[Photo] --> B[Find stars]
    B --> C[Make four-star codes]
    C --> D[Look up codes in the index]
    D --> E[Pre-screen candidates]
    E --> F[Fit position and lens]
    F --> G{Far beyond chance?}
    G -- yes --> H[Draw labels]
    G -- no --> C
```

## 1. Finding stars (`skysolve/images.py`)

- The picture is shrunk to at most 2,600 pixels on its long side and converted to brightness.
- The sky background is measured in small tiles and subtracted, so gradients and nebulae matter less.
- Bright points must stand clear of their surroundings on every side. This rejects branches, buildings and edges.
- The search repeats at coarser scales to catch bloated, saturated stars.

## 2. Four-star codes (`skysolve/index.py`)

Take four stars. The two farthest apart, A and B, define a frame in which A is at 0 and B is at 1. The positions of the other two stars, C and D, in that frame give four numbers. Those numbers stay the same however the picture is shifted, rotated or scaled.

The index holds 5.7 million such groups from all over the sky, in eight size levels from 0.2 to 51 degrees. Each group is filed by its four numbers in a 40 x 40 x 40 x 40 grid, so looking one up is immediate.

## 3. Proposing positions (`skysolve/solver.py`)

- Codes are made from the brightest detected stars, first from a few and then from more. Some use stars spread over the whole frame, others use each star with its near neighbours.
- For narrow pictures the lens barely matters. For wide ones the solver tries a series of lens widths, including fisheyes, because a wide lens bends the pattern.
- Mirrored pictures are tried as well.
- Every match gives a candidate position, scale and rotation. There can be tens of thousands.

## 4. Testing candidates

- **Pre-screen:** for all candidates at once, the brightest detections are mapped onto the sky, and the ones that land on catalogue stars are counted.
- **Quick test:** the best candidates are checked in the other direction, from the catalogue to the picture.
- **Refinement:** starting near the matched group, the match grows outward while the model is re-fitted. The model covers position, scale, lens distortion, off-centre crops, uneven stretch and a smooth leftover distortion.
- **Judgement:** the final score compares the number of matched stars with what chance would give. It uses the local star density, so clusters cannot inflate it. An accepted match needs a score of at least 15 and at least 6 stars. In tests, wrong candidates on random patterns peaked at 0.3.

## 5. Labels (`skysolve/overlay.py`)

The fitted model converts between sky and pixels in both directions. Constellation figures, borders, stars and deep-sky objects are projected through it, with galaxies and nebulae drawn at their real size and angle. The number of labels adapts to the visible field as you zoom.

Constellation borders were defined along the coordinate lines of 1875, so they are interpolated in that coordinate system and then converted.

## Files

| Path | Purpose |
| --- | --- |
| `SkySolve.py` | Entry point |
| `skysolve/app.py` | Window, worker thread and command line |
| `skysolve/images.py` | Reading files and finding stars |
| `skysolve/index.py` | Star catalogue, codes and lookup |
| `skysolve/solver.py` | Lens model, matching, fitting and scoring |
| `skysolve/overlay.py` | Labels, drawing and WCS export |
| `skysolve/data/` | Star catalogue, index levels and names |
| `tools/` | Downloads, data build, icon and packaging |
| `tests/` | Automated tests |
