# s28 download: NHANES 1999-2018 (excluding 2003-2006 discovery cycles) for external validation
import urllib.request, pathlib, time

ROOT = pathlib.Path(r"D:/投稿/预测模型/预测模型/eGDR_PTH")
EXT = ROOT / "data_ext"
EXT.mkdir(parents=True, exist_ok=True)

# cycle -> (year, suffix as stored locally; 1999-2000 source files have NO suffix -> store as _A)
cycles = {
    "A": (1999, ""), "B": (2001, "_B"), "E": (2007, "_E"), "F": (2009, "_F"),
    "G": (2011, "_G"), "H": (2013, "_H"), "I": (2015, "_I"), "J": (2017, "_J"),
}
years_full = {"A": "1999_2000", "B": "2001_2002", "E": "2007_2008", "F": "2009_2010",
              "G": "2011_2012", "H": "2013_2014", "I": "2015_2016", "J": "2017_2018"}
stems = ["DEMO", "BMX", "BPX", "BPQ", "DIQ", "GHB", "BIOPRO", "SMQ", "ALQ", "MCQ"]

def fetch(url, dest):
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as f:
            f.write(r.read())
        return dest.stat().st_size > 1000
    except Exception:
        return False

ok, fail = 0, []
for cyc, (yr, src_suf) in cycles.items():
    for stem in stems:
        dest = EXT / f"{stem}_{cyc}.xpt"
        if dest.exists() and dest.stat().st_size > 1000:
            ok += 1; continue
        urls = [f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{yr}/DataFiles/{stem}{src_suf}.xpt",
                f"https://wwwn.cdc.gov/Nchs/Nhanes/{yr}-{yr+1}/{stem}{src_suf}.XPT"]
        got = any(fetch(u, dest) for u in urls)
        if got: ok += 1
        else:
            fail.append(f"{stem}_{cyc}")
            if dest.exists(): dest.unlink()
        time.sleep(0.3)
    # mortality fixed-width file
    mdest = EXT / f"MORT_{cyc}.dat"
    if not (mdest.exists() and mdest.stat().st_size > 1000):
        murl = f"https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_{years_full[cyc]}_MORT_2019_PUBLIC.dat"
        if fetch(murl, mdest): ok += 1
        else: fail.append(f"MORT_{cyc}")
        time.sleep(0.3)

print(f"downloaded ok: {ok}, failed: {len(fail)}")
if fail: print("FAILED:", fail)
