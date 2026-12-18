from pathlib import Path
import requests
import config as cfg

target = Path(cfg.REACTOME_GMT_ZIP)
target.parent.mkdir(parents=True, exist_ok=True)

url = "https://reactome.org/download/current/ReactomePathways.gmt.zip"
headers = {"User-Agent": "Mozilla/5.0"}

r = requests.get(url, headers=headers, timeout=60)
r.raise_for_status()
target.write_bytes(r.content)
print("Saved to:", target)