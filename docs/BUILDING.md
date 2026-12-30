# Building from source

Built and tested on Windows 11 with Python 3.14 (64-bit).

## Set up

Clone to a short path such as `C:\dev\SkySolve`. Installing packages under a very long path can exceed Windows' 260-character limit, and pip may then report success while files are missing.

```powershell
python -m venv .venv
```

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

```powershell
.\.venv\Scripts\python.exe SkySolve.py
```

`requirements.txt` pins the versions used for release 1.0.

## Build the .exe

```powershell
.\tools\build.ps1 -Python .\.venv\Scripts\python.exe
```

This takes two to four minutes and writes `SkySolve.exe` to the project folder. If Windows blocks the script, start it with `powershell -ExecutionPolicy Bypass -File tools\build.ps1 -Python .\.venv\Scripts\python.exe`.

## Rebuild the catalogue (optional)

The finished data files are already in `skysolve/data`. To make them again:

```powershell
.\.venv\Scripts\python.exe tools\fetch_catalogs.py
```

```powershell
.\.venv\Scripts\python.exe tools\fetch_gaia.py
```

The second script downloads about 3 million stars from the Gaia archive in 48 zones. It can take half an hour or more. If the server is busy, run it again and it continues with the zones that are left. It finishes by comparing the total with the archive's own count.

Then build the data. `stars` must finish before the levels:

```powershell
.\.venv\Scripts\python.exe tools\build_data.py stars
```

```powershell
.\.venv\Scripts\python.exe tools\build_data.py overlay
```

```powershell
0..7 | ForEach-Object { .\.venv\Scripts\python.exe tools\build_data.py level $_ }
```

```powershell
.\.venv\Scripts\python.exe tools\make_icon.py
```

## Tests

The photo tests need eight pictures that are not stored in this repository. Fetch them once:

```powershell
.\.venv\Scripts\python.exe tools\fetch_testphotos.py
```

| Test | What it checks |
| --- | --- |
| `tests\test_sky.py` | Constellation lookup and sky-to-pixel conversion. Needs no photos |
| `tests\test_sim.py` | Simulated fields and rejection of random patterns. Needs no photos |
| `tests\test_photos.py` | Known subjects in eight real photos |
| `tests\test_formats.py` | Every file type, plus blank and broken files |
| `tests\test_window.py` | The window, driven automatically |
| `tests\test_exe.ps1` | The finished `.exe`, without Python on the path |
