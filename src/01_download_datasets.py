from pathlib import Path
import GEOparse

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data" / "raw"

DATA_DIR.mkdir(parents=True, exist_ok=True)

datasets = ["GSE44076", "GSE23878"]

for accession in datasets:

    print(f"\nDownloading {accession}...")

    gse = GEOparse.get_GEO(
        geo=accession,
        destdir=str(DATA_DIR),
        silent=True
    )

    print("Dataset:", accession)
    print("Samples:", len(gse.gsms))
    print("Platforms:", list(gse.gpls.keys()))

    print("Download successful!")

print("\nAll datasets downloaded successfully!")