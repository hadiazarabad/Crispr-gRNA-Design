from pathlib import Path
import requests

DATA_DIR = Path("data")
DOENCH_URL = (
    "https://raw.githubusercontent.com/MicrosoftResearch/Azimuth/master/"
    "azimuth/data/FC_plus_RES_withPredictions.csv"
)
HPRT1_URL = (
    "https://rest.ensembl.org/sequence/id/ENSG00000165704"
    "?type=genomic&content-type=text/plain"
)


def download(url: str, dest: Path):
    if dest.exists():
        return
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    dest.write_bytes(resp.content)


DATA_DIR.mkdir(exist_ok=True)
download(DOENCH_URL, DATA_DIR / "doench2016_full.csv")
download(HPRT1_URL, DATA_DIR / "hprt1_sequence.fasta")


