"""
fetch_ea_rainfall.py -- download 15-minute rain-gauge totals from the
Environment Agency Hydrology API (open data, Open Government Licence v3).

    python fetch_ea_rainfall.py                      # default: Cosford, 2005-2024
    python fetch_ea_rainfall.py <measure-id> <first-year> <last-year> <out.csv.gz>

The API is queried one year at a time and only dateTime, value, quality and
completeness are kept.  API documentation: https://environment.data.gov.uk/hydrology/doc/reference
"""
import gzip
import io
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://environment.data.gov.uk/hydrology/id/measures/"
DEFAULT = ("d52d0eab-1e64-4d76-a1f2-e81c7948d2c0_435510-rainfall-t-900-mm-qualified",  # Cosford
           2005, 2024, Path(__file__).resolve().parent / "data" / "cosford_435510_15min.csv.gz")


def fetch_year(measure, year, tries=4):
    url = (f"{BASE}{measure}/readings.csv?mineq-date={year}-01-01&max-date={year + 1}-01-01"
           f"&_limit=200000")
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "rainfall-research-client"})
            with urllib.request.urlopen(req, timeout=120) as r:
                df = pd.read_csv(io.BytesIO(r.read()), usecols=["dateTime", "value", "quality",
                                                               "completeness"])
            return df
        except Exception as e:  # network hiccup: retry with back-off
            print(f"  {year}: attempt {k + 1} failed ({e}); retrying")
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"could not download {year}")


def main(measure, y0, y1, out):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    frames = []
    for y in range(y0, y1 + 1):
        df = fetch_year(measure, y)
        print(f"  {y}: {len(df):6d} readings, {df['value'].sum():7.1f} mm")
        frames.append(df)
    allr = pd.concat(frames, ignore_index=True).drop_duplicates("dateTime")
    with gzip.open(out, "wt", encoding="utf-8", newline="") as f:
        f.write(f"# source: {BASE}{measure} (Environment Agency, OGL v3)\n")
        allr.to_csv(f, index=False)
    print(f"wrote {out} ({len(allr)} rows)")


if __name__ == "__main__":
    if len(sys.argv) == 5:
        main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        main(*DEFAULT)
