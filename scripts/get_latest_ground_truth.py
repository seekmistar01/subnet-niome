#!/usr/bin/env python3
import argparse
import json
import time
import urllib.request
import urllib.error

import bittensor as bt


GROUND_TRUTH_API = "https://niome-api.genomes.io/api/tasks/ground_truth"


def build_headers(wallet, netuid: str) -> dict:
    timestamp = str(time.time())
    canonical = json.dumps(
        {
            "payload": "{}",
            "hotkey": wallet.hotkey.ss58_address,
            "netuid": netuid,
            "timestamp": timestamp,
        },
        separators=(",", ":"),
        sort_keys=True,
    )
    signature = wallet.hotkey.sign(canonical).hex()
    return {
        "X-Signature": signature,
        "X-Hotkey": wallet.hotkey.ss58_address,
        "X-Netuid": netuid,
        "X-Timestamp": timestamp,
        "Content-Type": "application/json",
    }


def request_json(url: str, headers: dict, method: str = "GET", body: bytes | None = None) -> dict:
    req = urllib.request.Request(url=url, data=body, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=60) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        err_body = e.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"HTTP {e.code} from {url}: {err_body}") from e


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch latest Niome ground truth URLs.")
    parser.add_argument("--wallet.name", dest="wallet_name", required=True, help="Bittensor wallet name")
    parser.add_argument("--wallet.hotkey", dest="wallet_hotkey", required=True, help="Bittensor wallet hotkey")
    parser.add_argument("--netuid", default="55", help="Subnet netuid (default: 55)")
    args = parser.parse_args()

    wallet = bt.Wallet(name=args.wallet_name, hotkey=args.wallet_hotkey)
    headers = build_headers(wallet, str(args.netuid))

    # Step 1: get a signed ground_truth_url reference.
    first = request_json(
        GROUND_TRUTH_API,
        headers=headers,
        method="POST",
        body=b"{}",
    )
    ground_truth_url = first.get("ground_truth_url")
    if not ground_truth_url:
        raise RuntimeError(f"Missing ground_truth_url in API response: {first}")

    # Step 2: resolve the reference into downloadable signed URLs.
    second = request_json(ground_truth_url, headers={})
    output = {
        "ground_truth_url": ground_truth_url,
        "truth_vcf": second.get("truth_vcf"),
        "ref": second.get("ref"),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
