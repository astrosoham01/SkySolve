"""Downloads Gaia DR3 stars brighter than magnitude 12, splitting any zone that hits the server's row cap."""
import os
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

CAP, ZONES, FULL = 50000, 48, 6917529027641081856
URL = "https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY="
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "catalogs", "gaia")


def query(sql):
    for attempt in range(20):
        try:
            with urllib.request.urlopen(URL + urllib.parse.quote(sql), timeout=120) as r:
                text = r.read().decode("ascii")
            if text.startswith("ra,dec") or text.startswith("n\n"):
                return text.split("\n", 1)[1]
        except OSError as e:
            print("retry", attempt, e, file=sys.stderr, flush=True)
        time.sleep(min(30, 3 + 3 * attempt))
    raise RuntimeError("query failed: " + sql)


def fetch(lo, hi):
    body = query("SELECT ra,dec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
                 f"source_id>={lo} AND source_id<{hi} AND phot_g_mean_mag<12")
    if body.count("\n") < CAP:
        return body
    step = (hi - lo) // 4
    return "".join(fetch(lo + i * step, hi if i == 3 else lo + (i + 1) * step) for i in range(4))


def zone(i):
    path = os.path.join(OUT, f"z{i:02d}.csv")
    done = path + ".ok"
    if os.path.exists(done):
        return
    body = fetch(FULL * i // ZONES, FULL * (i + 1) // ZONES)
    with open(path, "w", newline="\n") as f:
        f.write("ra,dec,phot_g_mean_mag\n" + body)
    open(done, "w").close()
    print(f"z{i:02d} {body.count(chr(10))}", flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(zone, range(ZONES)))
    total = sum(open(os.path.join(OUT, f"z{i:02d}.csv")).read().count("\n") - 1 for i in range(ZONES))
    expect = int(query("SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE phot_g_mean_mag<12"))
    print("total", total, "expected", expect)
    sys.exit(total != expect)
