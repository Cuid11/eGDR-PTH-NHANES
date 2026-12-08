# s37: build China hospital cohort (Northern Theater General Hospital) for external validation
# Output: 本院数据/hospital_cohort.csv — units harmonized to NHANES analytic.rds conventions
import pandas as pd, numpy as np, re

BASE = "D:/投稿/预测模型/预测模型/eGDR_PTH/本院数据"

def load(f, src):
    df = pd.read_excel(f"{BASE}/{f}", sheet_name='Sheet1')
    newc = {}
    for c in df.columns:
        s = str(c)
        m = re.match(r'【(.+?)】', s.strip())
        newc[c] = m.group(1) if m else s.split(chr(10))[0].strip()
    df = df.rename(columns=newc)
    df["source"] = src
    return df

dm = load("糖尿病数据库.xlsx", "dm")
gl = load("腺体病数据库.xlsx", "gland")

def num(s):
    return pd.to_numeric(s, errors="coerce")

def clean_range(s, lo, hi):
    v = num(s)
    return v.where((v >= lo) & (v <= hi))

def bin01(s, text_yes=()):
    """Map messy binary columns to 0/1; listed text -> 1; others -> NaN."""
    out = pd.Series(np.nan, index=s.index, dtype="float64")
    t = s.astype(str).str.strip()
    out[t.isin(["0", "0.0"])] = 0.0
    out[t.isin(["1", "1.0"])] = 1.0
    for pat in text_yes:
        out[t.str.contains(pat, na=False)] = 1.0
    return out

rows = []
for df in (dm, gl):
    n = pd.Series(np.nan, index=df.index)
    sex_raw = df["性别"].astype(str).str.strip()
    female = pd.Series(np.nan, index=df.index)
    female[sex_raw.isin(["1", "男"])] = 0.0
    female[sex_raw.isin(["2", "女"])] = 1.0

    # diabetes: dm DB 0/1; gland DB 0=no,1=T1,2=T2,3=GDM,4=special
    dia_raw = df["糖尿病"].astype(str).str.strip()
    diabetes = pd.Series(np.nan, index=df.index)
    diabetes[dia_raw.isin(["0", "0.0"])] = 0.0
    diabetes[dia_raw.isin(["1", "1.0", "2", "2.0", "3", "3.0", "4", "4.0"])] = 1.0

    height = clean_range(df.get("身高", n), 130, 220)
    weight = clean_range(df.get("体重", n), 30, 250)
    bmi_col = clean_range(df.get("BMI", n), 12, 70)
    bmi = (weight / (height / 100) ** 2).where(height.notna() & weight.notna())
    bmi = bmi.where((bmi >= 12) & (bmi <= 70)).fillna(bmi_col)

    cr_umol = clean_range(df.get("Cr", n), 15, 1500)
    scr = cr_umol / 88.4  # mg/dL
    ca_mmol = clean_range(df.get("Ca", n), 1.5, 4.0)
    ca = ca_mmol * 4.008  # mg/dL
    alb_gl = clean_range(df.get("ALB", n), 15, 60)
    alb = alb_gl / 10.0  # g/dL
    ph_mmol = clean_range(df.get("P", n), 0.3, 3.5)
    phos = ph_mmol * 3.097  # mg/dL
    ua_umol = clean_range(df.get("UA", n), 60, 1200)
    ua = ua_umol / 59.485  # mg/dL
    vitd_ngml = clean_range(df.get("25-维生素D", n), 2, 150)
    vitd = vitd_ngml * 2.496  # nmol/L
    pth = clean_range(df.get("PTH", n), 1, 2000)

    sbp = clean_range(df.get("收缩压", n), 60, 280)
    dbp = clean_range(df.get("舒张压", n), 30, 200)
    htn_hx = bin01(df.get("高血压史", n))
    htn_meas = ((sbp >= 140) | (dbp >= 90)).astype(float).where(sbp.notna() | dbp.notna())
    htn = pd.concat([htn_hx, htn_meas], axis=1).max(axis=1, skipna=True)
    htn = htn.where(htn_hx.notna() | htn_meas.notna())

    hba1c = clean_range(df.get("HbA1c", n), 3, 20)
    # NHANES rule: diabetes = hx OR HbA1c>=6.5
    diabetes = diabetes.where(diabetes.notna(), (hba1c >= 6.5).astype(float).where(hba1c.notna()))
    diabetes = ((diabetes == 1) | (hba1c >= 6.5)).astype(float).where(diabetes.notna() | hba1c.notna())

    cvd = pd.concat([bin01(df.get("冠心病", n)), bin01(df.get("心梗", n)),
                     bin01(df.get("卒中史", n)), bin01(df.get("TIA", n))], axis=1).max(axis=1, skipna=True)
    cvd = cvd.where(pd.concat([bin01(df.get("冠心病", n)), bin01(df.get("心梗", n)),
                               bin01(df.get("卒中史", n))], axis=1).notna().any(axis=1))

    edu_raw = df.get("文化程度", pd.Series("", index=df.index)).astype(str).str.strip()
    educ = pd.Series(np.nan, index=df.index)
    educ[edu_raw.isin(["1"])] = 1.0   # <HS
    educ[edu_raw.isin(["2"])] = 2.0   # HS
    educ[edu_raw.isin(["3", "大专"])] = 3.0  # >HS

    def first_col(name):
        idx = [i for i, c in enumerate(df.columns) if c == name]
        return df.iloc[:, idx[0]] if idx else n
    glu0 = clean_range(first_col("OGTT"), 2, 35)  # mmol/L fasting (0-min)
    ins0 = clean_range(first_col("胰岛素"), 0.5, 400)  # uU/mL (0-min)
    tg = clean_range(df.get("TG", n), 0.2, 30)  # mmol/L

    out = pd.DataFrame({
        "hosp_id": df.get("住院号", pd.Series(np.nan, index=df.index)).astype(str).str.strip(),
        "source": df["source"],
        "age": clean_range(df.get("年龄", n), 18, 110),
        "female": female,
        "waist": clean_range(df.get("腰围", n), 40, 200),
        "bmi": bmi,
        "hba1c": hba1c,
        "htn": htn,
        "diabetes": diabetes,
        "smoke": bin01(df.get("吸烟史", n)),
        "alcohol": bin01(df.get("饮酒史", n), text_yes=("饮酒",)),
        "pa": bin01(df.get("体育锻炼", n)) if "体育锻炼" in df.columns else np.nan,
        "cvd": cvd,
        "cancer": bin01(df.get("肿瘤病史", n)),
        "educ": educ,
        "pth": pth,
        "vitd": vitd,
        "ca_corr": ca + 0.8 * (4 - alb),
        "LBXSPH": phos,
        "scr": scr,
        "ua": ua,
        "glu_f": glu0, "ins_f": ins0, "tg": tg,
        "rx_ptha": df.get("抗骨松治疗", pd.Series("", index=df.index)).astype(str).str.contains("3", na=False).astype(float),
        "ckd_hx": bin01(df.get("肾病史", n), text_yes=("肾",)),
    })
    rows.append(out)

d = pd.concat(rows, ignore_index=True)

# eGFR CKD-EPI 2021 (same as s01)
def egfr_fn(scr, age, female):
    k = np.where(female == 1, 0.7, 0.9)
    a = np.where(female == 1, -0.241, -0.302)
    ratio = scr / k
    return (142 * np.minimum(ratio, 1) ** a * np.maximum(ratio, 1) ** -1.200
            * 0.9938 ** age * np.where(female == 1, 1.012, 1.0))

d["egfr"] = egfr_fn(d["scr"].values, d["age"].values, d["female"].values)
d.loc[~np.isfinite(d["egfr"]), "egfr"] = np.nan

# eGDR (Williams/NHANES formula, same as s01)
d["egdr"] = 21.158 - 0.09 * d["waist"] - 3.407 * d["htn"] - 0.551 * d["hba1c"]
d["pth_high65"] = (d["pth"] > 65).astype(float).where(d["pth"].notna())

# ---- QC report ----
print("merged raw n:", len(d))
print("cross-DB duplicate hosp_id:", d[d.hosp_id.notna() & (d.hosp_id != "nan")].hosp_id.duplicated().sum())

# dedupe by hosp_id: keep row with fewest missing core vars
core = ["pth", "vitd", "waist", "hba1c", "ca_corr", "LBXSPH", "scr", "age", "female", "htn"]
d["_miss"] = d[core].isna().sum(axis=1)
d = d.sort_values("_miss").drop_duplicates(subset=["hosp_id"], keep="first")
d = d.drop(columns=["_miss"])
print("after dedupe n:", len(d))

# exclusions
flow = [("merged+dedup", len(d))]
d = d[d.age >= 20];                     flow.append(("age>=20", len(d)))
d = d[d.pth.notna()];                   flow.append(("has PTH", len(d)))
d = d[d.egdr.notna()];                  flow.append(("has eGDR (waist+htn+hba1c)", len(d)))
d = d[d.rx_ptha != 1];                  flow.append(("no teriparatide", len(d)))
d = d[(d.egfr.isna()) | (d.egfr >= 15)]; flow.append(("eGFR>=15", len(d)))
phpt = (d.ca_corr > 10.2) & (d.pth > 65)
d["_phpt"] = phpt.astype(float)
d = d[~phpt.fillna(False)];             flow.append(("no suspected PHPT", len(d)))
for s, nn in flow:
    print(f"  {s}: {nn}")

d = d.drop(columns=["_phpt"])
d.to_csv(f"{BASE}/hospital_cohort.csv", index=False, encoding="utf-8-sig")

print("\n== analytic cohort ==")
print("PTH>65:", int(d.pth_high65.sum()), f"({100*d.pth_high65.mean():.1f}%)")
feats = ["egdr","age","female","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH",
         "diabetes","htn","alcohol","pa","cvd","cancer"]
cc = d.dropna(subset=feats + ["pth_high65"])
print("complete-case on 15 ML features:", len(cc), " events:", int(cc.pth_high65.sum()))
cc_nopa = d.dropna(subset=[f for f in feats if f != "pa"] + ["pth_high65"])
print("complete-case except pa:", len(cc_nopa), " events:", int(cc_nopa.pth_high65.sum()))
print("\nkey descriptives:")
for k in ["age","egdr","bmi","hba1c","egfr","vitd","ca_corr","LBXSPH","pth"]:
    v = d[k]
    print(f"  {k}: median={v.median():.2f} IQR=({v.quantile(.25):.2f},{v.quantile(.75):.2f}) n={v.notna().sum()}")
print("  diabetes=1: %.1f%%  htn=1: %.1f%%  female=1: %.1f%%" % (
    100*d.diabetes.mean(), 100*d.htn.mean(), 100*d.female.mean()))
print("\nsaved:", f"{BASE}/hospital_cohort.csv")
