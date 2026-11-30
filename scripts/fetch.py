"""Record a bounded public GI-DB request and its response."""
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
URL = "https://ibdc.dbt.gov.in/gidb/api/query.php"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    payload = {"type": "gene", "genes": "DPYD"}
    if args.controls:
        payload = {
            "type": "location",
            "locations": ["chr1:97450058-97450059", "chr1:97579893-97579894"],
        }
    now = datetime.now(timezone.utc)
    snapshot = f"{now:%Y%m%dT%H%M%S%fZ}_{payload['type']}"
    raw = ROOT / "data" / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    (ROOT / 'logs').mkdir(exist_ok=True)
    request = Request(
        URL, data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"}, method="POST",
    )
    log = {"timestamp_utc": now.isoformat(), "request": payload, "url": URL}
    try:
        with urlopen(request, timeout=25) as response:
            status, body = response.status, response.read()
    except HTTPError as error:
        status, body = error.code, error.read()
    except (URLError, TimeoutError) as error:
        status, body = None, str(error).encode()
    log.update(status=status, sha256=hashlib.sha256(body).hexdigest())
    if status == 200:
        (raw / f"{snapshot}.json").write_bytes(body)
    else:
        log["error"] = body.decode(errors="replace")[:1000]
    (ROOT / "logs" / f"{snapshot}.json").write_text(
        json.dumps(log, indent=2) + "\n", encoding="utf-8"
    )
    print(f"{snapshot}: HTTP {status}")
    return 0 if status == 200 else 1


if __name__ == "__main__":
    raise SystemExit(main())
