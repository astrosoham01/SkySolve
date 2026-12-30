"""Downloads the name, deep-sky and constellation catalogues that build_data.py reads (about 18 MB)."""
import http.client
import os
import urllib.request

RAW = "https://raw.githubusercontent.com/"
CELESTIAL = RAW + "ofrohn/d3-celestial/master/data/"
FILES = {
    "hyg.csv.gz": RAW + "astronexus/HYG-Database/main/hyg/CURRENT/hygdata_v40.csv.gz",
    "NGC.csv": RAW + "mattiaverga/OpenNGC/master/database_files/NGC.csv",
    "addendum.csv": RAW + "mattiaverga/OpenNGC/master/database_files/addendum.csv",
    "lines.json": CELESTIAL + "constellations.lines.json",
    "constellations.json": CELESTIAL + "constellations.json",
    "bounds.json": CELESTIAL + "constellations.bounds.json",
}


def fetch(files, folder):
    os.makedirs(folder, exist_ok=True)
    for name, url in files.items():
        path = os.path.join(folder, name)
        if os.path.exists(path):
            print(f"{name}: already here")
            continue
        # ESA/Hubble refuses Python's default client name, so give the project's own.
        request = urllib.request.Request(url, headers={"User-Agent": "SkySolve/1.0"})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(request, timeout=120) as r:
                    data = r.read()
                break
            except http.client.IncompleteRead:  # the photo servers sometimes drop the connection part-way
                if attempt == 3:
                    raise
                print(f"{name}: cut off, trying again")
        with open(path, "wb") as f:
            f.write(data)
        print(f"{name}: {len(data) / 1e6:.1f} MB")


if __name__ == "__main__":
    fetch(FILES, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "catalogs", "misc"))
