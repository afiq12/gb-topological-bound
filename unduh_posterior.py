#!/usr/bin/env python3
"""
Unduh sampel posterior LVK yang dipakai untuk batas kopling Gauss-Bonnet topologis.

Nama berkas TIDAK ditebak: skrip mengambil daftar berkas resmi tiap rekaman Zenodo
lewat API (https://zenodo.org/api/records/<ID>), memilih berkas per peristiwa,
lalu mengunduh dengan curl.exe (bisa dilanjutkan bila putus) dan mencocokkan MD5.

Pemakaian (di folder kerja, misalnya C:\\gamma_mpla):
  python unduh_posterior.py              # tahap 1: lima peristiwa penentu batas
  python unduh_posterior.py --semua      # semua peristiwa dalam daftar (sekitar 20 GB)
  python unduh_posterior.py --cek        # hanya tampilkan apa yang akan diunduh

Berkas yang sudah ada dengan ukuran dan MD5 yang benar dilewati, jadi skrip aman dijalankan ulang.
"""
import argparse, hashlib, json, os, shutil, subprocess, sys, time, urllib.request

REKAMAN = {  # katalog -> ID rekaman Zenodo (rilis estimasi parameter LVK)
    "GWTC-2.1": ["6513631"],
    "GWTC-3":   ["8177023"],
    "GWTC-4.1": ["20275769"],
    "GWTC-5.0": ["20348005", "20348006"],
}

# Urutan = prioritas. Tahap 1 adalah lima peristiwa teratas.
PERISTIWA = [
    # penentu batas
    ("GW241109_115924", "GWTC-5.0"), ("GW230627_015337", "GWTC-4.1"), ("GW240413_022019", "GWTC-5.0"),
    ("GW190924_021846", "GWTC-2.1"), ("GW240925_005809", "GWTC-5.0"),
    # BBH lain dengan massa total di bawah 25 Msun
    ("GW231224_024321", "GWTC-4.1"), ("GW230630_234532", "GWTC-4.1"), ("GW240910_103535", "GWTC-5.0"),
    ("GW191129_134029", "GWTC-3"), ("GW250118_055802", "GWTC-5.0"), ("GW200202_154313", "GWTC-3"),
    ("GW241130_110422", "GWTC-5.0"), ("GW230904_051013", "GWTC-4.1"), ("GW190725_174728", "GWTC-2.1"),
    ("GW230731_215307", "GWTC-4.1"), ("GW170608", "GWTC-2.1"), ("GW191105_143521", "GWTC-3"),
    ("GW240601_231004", "GWTC-5.0"), ("GW240916_184352", "GWTC-5.0"), ("GW240915_001357", "GWTC-5.0"),
    ("GW240629_145256", "GWTC-5.0"), ("GW231018_233037", "GWTC-4.1"), ("GW231223_075055", "GWTC-4.1"),
    ("GW241102_124058", "GWTC-5.0"), ("GW241114_235258", "GWTC-5.0"), ("GW231113_200417", "GWTC-4.1"),
    ("GW240922_142106", "GWTC-5.0"), ("GW240915_105151", "GWTC-5.0"), ("GW231223_202619", "GWTC-4.1"),
    ("GW240520_213616", "GWTC-5.0"), ("GW241231_054133", "GWTC-5.0"), ("GW191216_213338", "GWTC-3"),
    ("GW231020_142947", "GWTC-4.1"), ("GW240830_211120", "GWTC-5.0"), ("GW191103_012549", "GWTC-3"),
    ("GW240627_131622", "GWTC-5.0"), ("GW190707_093326", "GWTC-2.1"), ("GW191204_171526", "GWTC-3"),
    ("GW230729_082317", "GWTC-4.1"), ("GW231118_090602", "GWTC-4.1"), ("GW241225_042553", "GWTC-5.0"),
    ("GW190728_064510", "GWTC-2.1"), ("GW191126_115259", "GWTC-3"), ("GW240512_024139", "GWTC-5.0"),
    ("GW231104_133418", "GWTC-4.1"), ("GW241009_084816", "GWTC-5.0"), ("GW190930_133541", "GWTC-2.1"),
    ("GW200316_215756", "GWTC-3"), ("GW240825_055146", "GWTC-5.0"), ("GW250119_190238", "GWTC-5.0"),
    ("GW151226", "GWTC-2.1"), ("GW190720_000836", "GWTC-2.1"), ("GW240530_012417", "GWTC-5.0"),
    ("GW240526_093944", "GWTC-5.0"), ("GW241110_124123", "GWTC-5.0"),
    # pembanding bermassa besar
    ("GW190708_232457", "GWTC-2.1"), ("GW231226_101520", "GWTC-4.1"), ("GW190521_030229", "GWTC-2.1"),
    ("GW231028_153006", "GWTC-4.1"), ("GW231123_135430", "GWTC-4.1"),
]
TAHAP1 = 5

def ambil_json(rid, cache_dir):
    path = os.path.join(cache_dir, f"zenodo_{rid}.json")
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    url = f"https://zenodo.org/api/records/{rid}"
    for k in range(30):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                data = r.read()
            with open(path, "wb") as fh:
                fh.write(data)
            return json.loads(data)
        except Exception as e:
            print(f"  daftar berkas {rid} gagal ({e}); coba lagi dalam 60 s [{k+1}/30]")
            time.sleep(60)
    sys.exit(f"Tidak bisa mengambil daftar berkas rekaman {rid}.")

def pilih_berkas(files, event):
    """Satu berkas posterior per peristiwa: utamakan 'combined' (O4) atau 'mixed_cosmo' (O3)."""
    cand = [f for f in files
            if event in f["key"] and f["key"].endswith((".h5", ".hdf5"))
            and "nocosmo" not in f["key"] and "Skymap" not in f["key"] and "PESummaryTable" not in f["key"]]
    for pref in ("combined_PEDataRelease", "mixed_cosmo"):
        hit = [f for f in cand if pref in f["key"]]
        if hit:
            return hit[0]
    return cand[0] if len(cand) == 1 else None

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--semua", action="store_true", help="unduh semua peristiwa, bukan hanya tahap 1")
    ap.add_argument("--cek", action="store_true", help="hanya tampilkan rencana unduhan")
    ap.add_argument("--folder", default="posterior", help="folder tujuan (default: posterior)")
    a = ap.parse_args()
    os.makedirs(a.folder, exist_ok=True)
    curl = shutil.which("curl.exe") or shutil.which("curl")
    if not curl and not a.cek:
        sys.exit("curl tidak ditemukan.")

    daftar = {}
    for kat, ids in REKAMAN.items():
        for rid in ids:
            print(f"Mengambil daftar berkas {kat} (Zenodo {rid}) ...")
            for f in ambil_json(rid, a.folder)["files"]:
                daftar.setdefault(kat, []).append((rid, f))

    target = PERISTIWA if a.semua else PERISTIWA[:TAHAP1]
    rencana, total = [], 0
    for ev, kat in target:
        hit = pilih_berkas([f for _, f in daftar[kat]], ev)
        if hit is None:
            print(f"  [PERHATIAN] {ev}: berkas tidak ditemukan di {kat}; dilewati")
            continue
        rid = next(r for r, f in daftar[kat] if f["key"] == hit["key"])
        rencana.append((ev, rid, hit)); total += hit["size"]
    print(f"\n{len(rencana)} berkas, total {total/1e9:.1f} GB:")
    for ev, rid, f in rencana:
        print(f"  {ev:18s} {f['size']/1e6:8.1f} MB  {f['key']}")
    if a.cek:
        return

    gagal = []
    for i, (ev, rid, f) in enumerate(rencana, 1):
        out = os.path.join(a.folder, f["key"])
        want = f.get("checksum", "").replace("md5:", "")
        if os.path.exists(out) and os.path.getsize(out) == f["size"] and (not want or md5(out) == want):
            print(f"[{i}/{len(rencana)}] {ev}: sudah ada, dilewati"); continue
        url = f"https://zenodo.org/records/{rid}/files/{f['key']}?download=1"
        print(f"[{i}/{len(rencana)}] {ev}: mengunduh {f['size']/1e6:.0f} MB")
        subprocess.run([curl, "-L", "--fail", "--retry", "30", "--retry-delay", "60",
                        "--retry-all-errors", "-C", "-", "-o", out, url])
        if not os.path.exists(out) or os.path.getsize(out) != f["size"]:
            print(f"  {ev}: ukuran belum sesuai; jalankan skrip ini lagi untuk melanjutkan"); gagal.append(ev); continue
        if want and md5(out) != want:
            print(f"  {ev}: MD5 tidak cocok; hapus berkasnya lalu jalankan lagi"); gagal.append(ev); continue
        print(f"  {ev}: selesai, MD5 cocok")
    print("\nSelesai." if not gagal else "\nBelum selesai: " + ", ".join(gagal))

if __name__ == "__main__":
    main()
