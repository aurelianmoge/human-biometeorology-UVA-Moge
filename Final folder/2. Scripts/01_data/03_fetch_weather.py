"""03_fetch_weather.py - download the public weather data used to fill gaps and check the station series.

(1) NOAA GHCN-Daily TMIN/TMAX, 2005-2020: for each of the 12 regions, the GHCN candidate listed in
    1. Data/reference/metadata/stations.csv, plus up to 3 other GHCN stations within ~0.35 deg that
    report TMIN over the period (donors).  Output: 1. Data/raw/ghcn/<STATION>.csv, ghcn_stations.csv.
(2) PRISM daily TMIN/TMAX/TDMEAN, 2005-2020 (PRISM Climate Group, Oregon State University, Data Explorer,
    https://prism.oregonstate.edu/explorer/): 4-km grid, value of the cell containing each station (no
    interpolation), "public" stability, SI units; one request per station and year.
    PRISM days run 12:00-12:00 UTC; the alignment with each station is estimated in 05.
    Output: 1. Data/raw/prism/prism_daily.csv (Region, Date = PRISM's day label, tmin, tmax, tdmean).
Davis et al. (2023) filled gaps from GHCN-Daily and PRISM; we use both.
Only public station IDs, coordinates and dates are sent.  Standard library only.
Each source is skipped when its files already exist.
Run from the "Final folder" root:  python3 -I "2. Scripts/01_data/03_fetch_weather.py"
"""
import csv, datetime as dt, json, time, urllib.request, urllib.parse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
META = ROOT / "1. Data/reference/metadata/stations.csv"
GHCN = ROOT / "1. Data/raw/ghcn"
PRISM = ROOT / "1. Data/raw/prism"
API = "https://www.ncei.noaa.gov/access/services"
PRISM_URL = "https://prism.oregonstate.edu/explorer/dataexplorer/rpc.php"
PRISM_VARS = ["tmin", "tmax", "tdmean"]


def get(url, data=None, tries=4):
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "Mozilla/5.0 (academic research script)"})
    for k in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return r.read().decode("utf-8")
        except Exception as e:
            time.sleep(5 * (k + 1)); err = e
    raise err


def fetch_ghcn(stations):
    if (GHCN / "ghcn_stations.csv").exists():
        print("GHCN files already present; nothing to download."); return
    GHCN.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in stations:
        lat, lon, cand = float(s["Latitude"]), float(s["Longitude"]), s["GHCN_candidate"]
        q = urllib.parse.urlencode({"dataset": "daily-summaries", "bbox": f"{lat+.35},{lon-.35},{lat-.35},{lon+.35}",
                                    "startDate": "2005-01-01", "endDate": "2020-12-31", "dataTypes": "TMIN", "limit": 50})
        res = json.loads(get(f"{API}/search/v1/data?{q}")).get("results", [])
        near = []
        for r in res:
            sid = r["stations"][0]["id"]
            if sid == cand or not sid.startswith("US"): continue
            c = r.get("location", {}).get("coordinates", [None, None])
            near.append((sid, r["stations"][0]["name"], c[1], c[0], r.get("startDate", ""), r.get("endDate", "")))
        near = [n for n in near if n[4][:4] <= "2008" and n[5][:4] >= "2018"][:3]      # long records only
        ids = [(cand, "candidate", s["GHCN_name"], lat, lon)] + [(n[0], "donor", n[1], n[2], n[3]) for n in near]
        for sid, role, name, la, lo in ids:
            f = GHCN / f"{sid}.csv"
            if not f.exists():
                q = urllib.parse.urlencode({"dataset": "daily-summaries", "stations": sid, "startDate": "2005-01-01",
                                            "endDate": "2020-12-31", "dataTypes": "TMIN,TMAX", "format": "csv", "units": "metric"})
                f.write_text(get(f"{API}/data/v1?{q}"), encoding="utf-8")
            rows.append({"Region": s["Region"], "Station": sid, "Role": role, "Name": name, "Latitude": la, "Longitude": lo})
        print(s["Region"], [i[0] for i in ids], flush=True)
    with open(GHCN / "ghcn_stations.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def fetch_prism(stations):
    out = PRISM / "prism_daily.csv"
    if out.exists():
        print("PRISM file already present; nothing to download."); return
    PRISM.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in stations:
        for year in range(2005, 2021):
            params = dict(spares="4km", interp="0", stats=" ".join(PRISM_VARS), units="si", range="daily",
                          start=f"{year}0101", end=f"{year}1231", stability="public", lon=s["Longitude"],
                          lat=s["Latitude"], elev=s["Elevation_m"], call="pp/daily_timeseries", proc="gridserv")
            res = json.loads(get(PRISM_URL, urllib.parse.urlencode(params).encode()))
            if res.get("errors") or not res.get("result"):
                raise RuntimeError(f"PRISM error for {s['Region']} {year}: {res.get('errors')}")
            d = res["result"]["data"]
            days = [dt.date(year, 1, 1) + dt.timedelta(i) for i in range(len(d["tmin"]))]
            assert days[-1] == dt.date(year, 12, 31), (s["Region"], year)
            rows += [dict(Region=s["Region"], Date=str(day), **{v: d[v][i] for v in PRISM_VARS}) for i, day in enumerate(days)]
            time.sleep(1.5)
        print(s["Region"], "PRISM done", flush=True)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Region", "Date"] + PRISM_VARS); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    stations = list(csv.DictReader(open(META, encoding="utf-8")))
    fetch_ghcn(stations)
    fetch_prism(stations)
