"""Download the public GTEx v8 files used in this pilot into data/."""
from pathlib import Path
from urllib.request import urlretrieve

BASE = "https://storage.googleapis.com/adult-gtex"
FILES = {
    "gtex_skin_sun_exposed_lower_leg.gct.gz":
        f"{BASE}/bulk-gex/v8/rna-seq/tpms-by-tissue/gene_tpm_2017-06-05_v8_skin_sun_exposed_lower_leg.gct.gz",
    "gtex_skin_not_sun_exposed_suprapubic.gct.gz":
        f"{BASE}/bulk-gex/v8/rna-seq/tpms-by-tissue/gene_tpm_2017-06-05_v8_skin_not_sun_exposed_suprapubic.gct.gz",
    "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt":
        f"{BASE}/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",
}

out = Path("data"); out.mkdir(exist_ok=True)
for name, url in FILES.items():
    if not (out / name).exists():
        print("downloading", name)
        urlretrieve(url, out / name)
print("done")
