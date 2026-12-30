# SkySolve

A Windows app that recognises the stars in a night-sky photo, works out exactly where it points, and labels the constellations and deep-sky objects in it. It works offline and needs no installation.

![Orion with constellation lines, star names and nebula labels drawn by SkySolve](docs/orion_over_alma_labelled.jpg)

*Photo: ESO/A. Russell, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Lines and labels added by SkySolve.*

## Download

Get `SkySolve.exe` (about 156 MB) from the [latest release](../../releases/latest) and run it. It takes about 10 seconds to open.

The file is not code-signed, so Windows SmartScreen may warn about an unknown publisher. To check that your copy is the published one, compare its SHA-256 with the one on the release page:

```powershell
Get-FileHash .\SkySolve.exe
```

## Use

1. Choose **Open photo**, or drop a picture on the window. Solving starts by itself and usually takes 4 to 15 seconds, or up to 40 for difficult pictures.
2. Scroll to zoom and drag to pan. Click an object in the list to jump to it, or click it in the picture to see its details.
3. **Save picture** writes a full-size labelled copy. **Save data** writes the object list (`.csv`), the full result (`.json`) or basic coordinates for astronomy software (`.wcs`).

Opens JPEG, PNG, TIFF, WebP, BMP, uncompressed FITS, and camera raw files (CR2, CR3, NEF, ARW, DNG and others).

![The SkySolve window showing the galaxy NGC 253, with the object list beside the picture](docs/window.png)

*A picture 0.7 degrees wide. Photo: ESO/INAF-VST, acknowledgement A. Grado/L. Limatola/INAF-Capodimonte Observatory, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Labels added by SkySolve.*

## What it can solve

| Picture width | Result |
| --- | --- |
| 1 to 105 degrees | Solves reliably with clear, point-like stars |
| 0.5 to 1 degree | Usually solves; can fail in star-poor areas |
| Under 0.5 degrees | Too narrow for the built-in star catalogue (magnitude 12) |

Known limits:

- Star trails, heavy cloud and pictures with fewer than about 6 catalogue stars will not solve. Pictures already covered in labels may not either.
- In strongly distorted wide-angle pictures, labels can drift slightly near the corners.
- Camera raw support has been tested only with a synthetic DNG file, not with files from each camera maker.
- The `.wcs` file holds the basic position, scale and rotation, without lens distortion.

## Test results

Measured on a laptop with an Intel i5-8350U and 8 GB of memory:

| Test | Result |
| --- | --- |
| Real photos from ESO and ESA/Hubble | 8 of 8 solved |
| Simulated photos, 0.5 to 105 degrees wide | 53 of 56 solved, none solved wrongly |
| Random dot patterns | None falsely matched |
| Object positions against a separate calculation | 0 wrong of 1,879 |

The three failures were fields 0.5 to 0.7 degrees wide with 29 stars or fewer.

## Command line

```powershell
.\SkySolve.exe photo.jpg --out labelled.png --data result.json --log log.txt
```

`--field 1 4` limits the diagonal field of view (degrees) and speeds up solving. Exit code 0 means solved, 1 means no match.

## How it works

SkySolve follows the approach published by [Astrometry.net](https://astrometry.net/), in its own code. Groups of four stars are turned into codes that do not change with rotation or scale, then looked up in an index of about 5.7 million such groups. Each candidate position is tested against a catalogue of about 3 million stars, and only a match far beyond chance is accepted. The lens is then fitted, including distortion, so labels stay on target toward the corners.

- [How it works](docs/HOW_IT_WORKS.md): the solver, step by step
- [How it was built](docs/HOW_IT_WAS_BUILT.md): the decisions, problems and fixes along the way
- [Building](docs/BUILDING.md): rebuild the star index and the `.exe`, and run the tests

SkySolve is not affiliated with Astrometry.net.

## Run from source

Needs 64-bit Python 3.14 on Windows. The star index is included, so no other download is needed.

```powershell
pip install -r requirements.txt
python SkySolve.py
```

## Licence and credits

The code is under the [MIT licence](LICENSE). The data files in `skysolve/data` have their own terms, including CC BY-SA 4.0 for parts of them: see [DATA_LICENSES.md](DATA_LICENSES.md).

- Star positions: [ESA Gaia DR3](https://www.cosmos.esa.int/gaia). This work has made use of data from the European Space Agency (ESA) mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC).
- Bright stars and names: [HYG Database](https://github.com/astronexus/HYG-Database)
- Deep-sky objects: [OpenNGC](https://github.com/mattiaverga/OpenNGC)
- Constellation figures and borders: [d3-celestial](https://github.com/ofrohn/d3-celestial)

Built with the help of [Claude Code](https://claude.com/claude-code).
