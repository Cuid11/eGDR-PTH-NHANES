# eGDR x PTH project: assemble data_raw for NHANES 2003-2006 (cycles C + D)
import shutil, urllib.request, pathlib

ROOT = pathlib.Path(r"D:/投稿/预测模型/预测模型/eGDR_PTH")
RAW = ROOT / "data_raw"
RAW.mkdir(parents=True, exist_ok=True)
BONE = pathlib.Path(r"D:/投稿/预测模型/预测模型/eGDR_bone/data_raw")

# 1) copy D-cycle (2005-2006) files from bone project
need_d = ["DEMO","BMX","BPX","BPQ","DIQ","SMQ","ALQ","MCQ","PAQ","RXQ_RX",
          "GHB","GLU","TCHOL","HDL","TRIGLY","BIOPRO","VID","PTH"]
copied = 0
for stem in need_d:
    src = BONE / f"{stem}_D.xpt"
    if src.exists():
        shutil.copy2(src, RAW / src.name); copied += 1
    else:
        print("MISSING in bone:", src.name)
m = BONE / "MORT_D.dat"
if m.exists(): shutil.copy2(m, RAW / m.name); copied += 1
print(f"copied {copied} D-cycle files")

# 2) C-cycle (2003-2004) candidates: (local_name, [candidate urls])
NEW = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2003/DataFiles"
OLD = "https://wwwn.cdc.gov/Nchs/Nhanes/2003-2004"
def both(stem):  # try new .xpt then old .XPT
    return [f"{NEW}/{stem}_C.xpt", f"{OLD}/{stem}_C.XPT"]

cands = {
 "DEMO_C.xpt":   both("DEMO"),
 "BMX_C.xpt":    both("BMX"),
 "BPX_C.xpt":    both("BPX"),
 "BPQ_C.xpt":    both("BPQ"),
 "DIQ_C.xpt":    both("DIQ"),
 "SMQ_C.xpt":    both("SMQ"),
 "ALQ_C.xpt":    both("ALQ"),
 "MCQ_C.xpt":    both("MCQ"),
 "PAQ_C.xpt":    both("PAQ"),
 "RXQ_RX_C.xpt": both("RXQ_RX"),
 "GHB_C.xpt":    both("GHB") + both("L10"),          # HbA1c
 "GLU_C.xpt":    both("GLU") + both("L10GLU") + both("LAB10GLU"),
 "BIOPRO_C.xpt": both("BIOPRO") + both("L40") + both("LAB40"),
 "TCHOL_C.xpt":  both("TCHOL") + both("L13") + both("LAB13"),
 "HDL_C.xpt":    both("HDL"),
 "TRIGLY_C.xpt": both("TRIGLY") + both("L13AM") + both("LAB13AM"),
 "VID_C.xpt":    both("VID") + both("L06VID"),
 "PTH_C.xpt":    both("PTH") + both("SSPTH"),
 "MORT_C.dat":   ["https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_2003_2004_MORT_2019_PUBLIC.dat"],
}

ok, fail = [], []
for name, urls in cands.items():
    dest = RAW / name
    if dest.exists() and dest.stat().st_size > 500:
        print("skip", name); ok.append(name); continue
    got = False
    for url in urls:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=120) as r, open(dest, "wb") as w:
                shutil.copyfileobj(r, w)
            print(f"ok   {name} <- {url.split('/')[-1]} ({dest.stat().st_size} b)")
            ok.append(name); got = True; break
        except Exception:
            if dest.exists(): dest.unlink()
    if not got:
        print("FAIL", name, urls)
        fail.append(name)
print("\nOK:", len(ok), " FAIL:", fail)
