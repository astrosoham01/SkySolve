# How SkySolve was built

SkySolve was built on 30 December 2026 with Claude Code. This page records the choices made and the problems found, including the mistakes.

## The goal

A Windows `.exe` in the spirit of Astrometry.net that detects and maps constellations and deep-sky objects.

## Main choices

| Choice | Reason |
| --- | --- |
| New solver instead of wrapping Astrometry.net | Its documentation describes running it on Windows through WSL or Cygwin, not as a native program |
| Python with NumPy and SciPy | Fast array maths with a short build time |
| Qt (PySide6) for the window | Smooth zooming and drawing on large pictures |
| Gaia stars to magnitude 12 | About 3 million stars; enough for fields down to roughly 0.5 to 1 degree while staying small |
| Index shipped inside the app | No download or setup on first run |
| One `.exe` made with PyInstaller | Nothing to install |

## Order of work

1. Checked the PC's tools and the size of every download.
2. Collected the star, deep-sky and constellation catalogues.
3. Wrote star detection, the four-star index and the solver.
4. Tested on eight real photos, then on simulated star fields.
5. Built the window and the label drawing.
6. Packaged the `.exe` and tested that file itself, without Python on the path.

## Problems found and fixed

| Problem | Cause | Fix |
| --- | --- | --- |
| Star download looked complete but was not | The Gaia server silently stops at 50,000 rows, so crowded Milky Way zones were cut short | Split any zone that reaches the cap, then compare the total with the server's own count |
| Wide and crowded photos did not solve | The brightest stars were too far apart to form groups that exist in the index | Added groups made from near neighbours, and a larger index level |
| Fits drifted by 30 pixels toward the corners | Two photos were stretched unevenly and distorted | Added stretch terms and a smooth distortion map, and made the match grow outward from the seed |
| Score could be inflated by star clusters | Chance matches were judged by the average star density | Used the local density around each star |
| Every simulated 65-degree field failed | That width fell between two of the lens guesses | Solved for focal length per candidate and spaced the guesses more closely |
| NGC 253 did not solve | The right candidate was found but cut from the list before being tested | Replaced the cut with a fast test of every candidate |
| About 1% of constellation lookups were wrong | Borders were joined with great circles | Interpolated them along the 1875 coordinate lines |
| Ursa photo reported "Ursa Minor" instead of Draco | The lens axis was used instead of the middle of the picture | Used the middle of the picture |
| First `.exe` crashed on start | A standard module that SciPy needs had been left out to save space | Put it back, and tested the source with every excluded module blocked before rebuilding |
| NGC 253 was listed at magnitude 11.1 instead of about 8 | OpenNGC's visual magnitude is wrong for some galaxies | Used the blue magnitude where a galaxy's visual one is over 1 magnitude fainter |
| Objects chosen in the list were not highlighted | Qt returns a copy of the object, and the code compared identity | Compared by value |

## Final checks on version 1.0

- The packaged `.exe` solved all 8 real photos and one synthetic raw file correctly.
- Simulated fields: 53 of 56 solved, none wrong. The three failures were fields 0.5 to 0.7 degrees wide.
- Random and scrambled star patterns were all rejected.
- Nine file variants (PNG, WebP, rotated and mirrored JPEG, and several TIFF and FITS kinds) all solved.
- An automated test drives the window: switching photos during a solve, jumping to objects, stopping, saving data and opening a bad file.

## Ideas for later

- A deeper star catalogue (magnitude 13 or more) for narrow telescope fields
- Tests with raw files from real cameras
- Faster start-up and code signing
