#!/usr/bin/env python3
"""
Batas kopling Gauss-Bonnet topologis 4D dari sampel posterior merger lubang hitam.

gamma_max = DeltaA / (16 pi)
          = (1/2) [ Mf^2 f(chi_f) - M1^2 f(chi_1) - M2^2 f(chi_2) ],  f(x) = 1 + sqrt(1 - x^2)
(massa kerangka sumber; hasil dalam m^2)

Pemakaian:
  python gamma_bound_pilot.py LABEL=berkas.h5 [LABEL2=berkas2.h5 ...] [--out hasil] [--sqrt-alpha-km 1.2]

Berkas: format PESummary (HDF5) seperti rilis LVK di Zenodo/GWOSC, misalnya
  GW250114=posterior_samples_NRSur7dq4.h5
Bila satu berkas memuat beberapa analisis, semuanya dihitung dan diberi nama LABEL:analisis.
Lihat isi berkas dulu:  python gamma_bound_pilot.py --list GW250114=berkas.hdf5
Semua berkas dalam satu folder (label diambil dari nama peristiwa di nama berkas):
  python gamma_bound_pilot.py --dir posterior --out katalog
"""
import argparse, glob, os, re, sys
import numpy as np
import h5py

GM_SUN = 1.3271244e20; C = 299792458.0   # parameter massa matahari nominal IAU 2015 (m^3/s^2)
RG = GM_SUN / C**2              # meter per massa matahari = 1476.625 m
RG2 = RG**2

def f(x):
    return 1.0 + np.sqrt(np.clip(1.0 - np.asarray(x)**2, 0.0, None))

def gamma_max(m1, m2, mf, chif, c1, c2):
    """gamma_max dalam m^2; massa kerangka sumber dalam Msun."""
    return 0.5 * (mf**2 * f(chif) - m1**2 * f(c1) - m2**2 * f(c2)) * RG2

def area_ratio(m1, m2, mf, chif, c1, c2):
    ai = m1**2 * f(c1) + m2**2 * f(c2)
    return (mf**2 * f(chif) - ai) / ai

BETA = {"EdGB": lambda x: 73/120 - 53*x**2/480,          # arXiv:2405.10127 (A12, A13); cek ke PDF asli
        "geser": lambda x: -49/40 + 11*x**2/160}

def delta_gamma(m1, m2, mf, chif, c1, c2, alpha_m2, beta):
    M1, M2, Mf = m1*RG, m2*RG, mf*RG
    return 16*np.pi*alpha_m2**2 * (beta(chif)/Mf**2 - beta(c1)/M1**2 - beta(c2)/M2**2)

def find_posteriors(h5):
    out = {}
    def visit(name, obj):
        if isinstance(obj, h5py.Dataset) and name.split("/")[-1] == "posterior_samples" and obj.dtype.names:
            out[name.rsplit("/", 1)[0] or "posterior"] = obj
    h5.visititems(visit)
    return out

def col(ds, names):
    for n in names:
        if n in ds.dtype.names:
            return np.asarray(ds[n], dtype=float), n
    return None, None

def extract(ds):
    """Ambil (m1, m2, mf, chif, chi1, chi2) kerangka sumber; None bila tidak lengkap."""
    z, _ = col(ds, ["redshift"])
    def src(base):
        v, n = col(ds, [base + "_source"])
        if v is not None:
            return v, n
        v, n = col(ds, [base])
        if v is not None and z is not None:
            return v / (1.0 + z), n + "/(1+z)"
        return None, None
    m1, n1 = src("mass_1"); m2, n2 = src("mass_2")
    mf, nf = src("final_mass")
    if mf is None:
        mf, nf = src("final_mass_non_evolved")
    chif, ncf = col(ds, ["final_spin", "final_spin_non_evolved"])
    c1, _ = col(ds, ["a_1", "spin_1z"]); c2, _ = col(ds, ["a_2", "spin_2z"])
    miss = [k for k, v in dict(mass_1=m1, mass_2=m2, final_mass=mf, final_spin=chif, a_1=c1, a_2=c2).items() if v is None]
    if miss:
        return None, "kolom tidak ada: " + ", ".join(miss)
    return (m1, m2, mf, chif, np.abs(c1), np.abs(c2)), f"massa: {n1}, {n2}, {nf}; spin akhir: {ncf}"

def summarize(g):
    q = np.percentile(g, [5, 50, 95])
    return dict(median=q[1], q05=q[0], q95=q[2], P_langgar_gamma0=float(np.mean(g < 0)))

def combined_bound(samples, cred=0.95):
    """Akar dari 1 - prod_k [1 - F_k(gamma)] = cred, F_k CDF empiris gamma_max peristiwa k."""
    lo, hi = 0.0, max(np.max(s) for s in samples)
    P = lambda g: 1.0 - np.prod([1.0 - np.mean(s < g) for s in samples])
    for _ in range(200):
        mid = 0.5*(lo + hi)
        if P(mid) >= cred: hi = mid
        else: lo = mid
    return hi

def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="*", help="LABEL=berkas.h5")
    ap.add_argument("--dir", help="folder berisi berkas .h5/.hdf5; label otomatis dari nama peristiwa")
    ap.add_argument("--out", default="gamma_bound")
    ap.add_argument("--sqrt-alpha-km", type=float, default=1.2)
    ap.add_argument("--prefer", default="IMRPhenomXPHM,Mixed,SEOBNRv5PHM,NRSur7dq4",
                    help="urutan prioritas potongan nama analisis untuk batas gabungan, dipisah koma")
    ap.add_argument("--list", action="store_true", help="hanya tampilkan nama analisis dan kolom di tiap berkas")
    a = ap.parse_args(argv)
    alpha = (a.sqrt_alpha_km*1e3)**2
    if a.dir:
        for path in sorted(glob.glob(os.path.join(a.dir, "*.h5")) + glob.glob(os.path.join(a.dir, "*.hdf5"))):
            m = re.search(r"GW\d{6}(_\d{6})?", os.path.basename(path))
            a.files.append(f"{m.group(0) if m else os.path.splitext(os.path.basename(path))[0]}={path}")
    if not a.files:
        sys.exit("Tidak ada berkas. Beri LABEL=berkas.h5 atau --dir FOLDER.")
    prefer = [t.strip() for t in a.prefer.split(",") if t.strip()]
    def rank(name):
        for i, t in enumerate(prefer):
            if t in name:
                return (i, len(name))
        return (len(prefer), len(name))
    rows, per_event = [], {}
    for item in a.files:
        label, path = item.split("=", 1) if "=" in item else (item, item)
        with h5py.File(path, "r") as h5:
            posts = find_posteriors(h5)
            if a.list:
                for name, ds in posts.items():
                    print(f"[{label}] analisis: {name}  ({len(ds)} sampel)")
                    print("    kolom:", ", ".join(ds.dtype.names))
                continue
            if not posts:
                print(f"[{label}] tidak ada dataset posterior_samples", file=sys.stderr); continue
            for name, ds in posts.items():
                tag = label if len(posts) == 1 else f"{label}:{name}"
                x, info = extract(ds)
                if x is None:
                    print(f"[{tag}] dilewati, {info}", file=sys.stderr); continue
                g = gamma_max(*x)
                s = summarize(g)
                row = dict(peristiwa=tag, n_sampel=len(g),
                           gamma_max_median_m2=s["median"], gamma_max_q05_m2=s["q05"],
                           gamma95_m2=s["q95"], sqrt_gamma95_km=np.sqrt(max(s["q95"], 0))/1e3,
                           dA_per_Ai_median=float(np.median(area_ratio(*x))),
                           kappa_median=float(np.median(g/RG2/(x[0]+x[1])**2)),
                           Mtot_median_Msun=float(np.median(x[0]+x[1])),
                           m2_median_Msun=float(np.median(np.minimum(x[0], x[1]))),
                           P_m2_gt3=float(np.mean(np.minimum(x[0], x[1]) > 3.0)),
                           P_langgar_gamma0=s["P_langgar_gamma0"], kolom=info)
                for k, b in BETA.items():
                    row[f"dgamma_rel_{k}"] = float(np.median(delta_gamma(*x, alpha, b)/g))
                rows.append(row)
                if label not in per_event or rank(name) < rank(per_event[label][0]):
                    per_event[label] = (name, g)   # analisis pilihan per peristiwa untuk batas gabungan
                np.save(f"{a.out}_{tag.replace(':','_').replace('/','_')}_gamma_max.npy", g)
    if a.list:
        return
    if not rows:
        sys.exit("Tidak ada peristiwa yang berhasil dihitung.")
    import csv
    with open(a.out + "_ringkasan.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(f"{r['peristiwa']}: median {r['gamma_max_median_m2']:.3e} m^2, "
              f"selang 90% [{r['gamma_max_q05_m2']:.3e}, {r['gamma95_m2']:.3e}], "
              f"gamma_95 = {r['gamma95_m2']:.3e} m^2 (akar {r['sqrt_gamma95_km']:.1f} km), "
              f"kappa {r['kappa_median']:.3f}, Mtot {r['Mtot_median_Msun']:.1f} Msun")
    if len(per_event) > 1:
        for lab, (nm, _) in per_event.items():
            print(f"  dipakai untuk batas gabungan: {lab} -> {nm}")
        gc = combined_bound([g for _, g in per_event.values()])
        print(f"Batas gabungan 95% dari {len(per_event)} peristiwa: gamma <= {gc:.3e} m^2 (akar {np.sqrt(gc)/1e3:.1f} km)")

if __name__ == "__main__":
    main()
