"""Fetch public SITA source for the independent call replication. MIT Rose 2026."""
import hashlib,urllib.request
from pathlib import Path
URL='https://www.dropbox.com/scl/fi/63buywfp58jkx1vcvyv00/35200217-Logs-for-SITA-08Mar2014-p.xlsx?rlkey=85w7xwtwu6l2bb60x3hg7lhi9&dl=1'
SHA='61e662fe79687748222473ea3e9ba2ebb4691ea225e9285614c1e47632dce38b'
p=Path(__file__).resolve().parent/'data';p.mkdir(exist_ok=True)
raw=urllib.request.urlopen(URL,timeout=45).read()
assert hashlib.sha256(raw).hexdigest()==SHA,'Public source changed; inspect before proceeding'
(p/'sita.xlsx').write_bytes(raw)
print('Verified SITA public workbook',SHA)
