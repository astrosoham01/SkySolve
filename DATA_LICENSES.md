# Data licences and credits

The MIT licence in `LICENSE` covers the program code only. The files in `skysolve/data` are adapted from the sources below and keep their terms. They are also inside `SkySolve.exe`.

| File | Made from | Terms |
| --- | --- | --- |
| `stars.npz`, `level0.npz` to `level7.npz` | Gaia DR3 (stars to magnitude 12) and the HYG Database (stars brighter than magnitude 7) | HYG: CC BY-SA 4.0. Gaia: credit required, see below |
| `overlay.json` | OpenNGC, HYG Database, d3-celestial | OpenNGC and HYG: CC BY-SA 4.0. d3-celestial: BSD 3-Clause |
| `icon.png`, `icon.ico`, `tick.png` | Drawn for this project | MIT |

As adaptations of CC BY-SA 4.0 material, `stars.npz`, the `level` files and `overlay.json` are shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## Changes made

- Gaia and HYG stars were combined. Bright stars were moved to the 2016 epoch, duplicates were removed, and stars closer than 8 arcseconds were merged. Positions and magnitudes were rounded for storage.
- The `level` files list groups of four stars computed from that catalogue.
- OpenNGC was reduced to objects with a position and a deep-sky type. Some common names were replaced with better-known ones, and the blue magnitude is used for galaxies whose visual magnitude is clearly wrong.

## Credits

**Gaia.** This work has made use of data from the European Space Agency (ESA) mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium ([DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium)). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.

**HYG Database** by David Nash / Astronomy Nexus, <https://github.com/astronexus/HYG-Database>, CC BY-SA 4.0.

**OpenNGC** by Mattia Verga, <https://github.com/mattiaverga/OpenNGC>, CC BY-SA 4.0.

**d3-celestial**, <https://github.com/ofrohn/d3-celestial>, BSD 3-Clause. Its licence text is in `licenses/d3-celestial.txt`.

## Pictures in `docs`

- `orion_over_alma_labelled.jpg`: ESO/A. Russell, <https://www.eso.org/public/images/potw1233a/>, CC BY 4.0, labels added.
- `window.png`: shows a photo by ESO/INAF-VST, acknowledgement A. Grado/L. Limatola/INAF-Capodimonte Observatory, <https://www.eso.org/public/images/eso1152a/>, CC BY 4.0.

The other test photos are not included. `tools/fetch_testphotos.py` downloads them from ESO and ESA/Hubble for local testing.

## Software in the .exe

`SkySolve.exe` contains Python, NumPy, SciPy, Pillow, tifffile, rawpy with LibRaw, and Qt for Python (PySide6). Qt for Python is used under the LGPL 3. To use a different version of it, install that version and rebuild from this source, see `docs/BUILDING.md`.
