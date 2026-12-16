"""Print DataCite's title, creators, related papers and description for Zenodo record numbers.

Usage: describe.py N_CHARS RECORD [RECORD ...], where N_CHARS is the length of description to print.
"""

import html
import json
import re
import sys
import urllib.error
import urllib.request

API = "https://api.datacite.org/dois/10.5281/zenodo."
TIMEOUT_S = 60
PAPER_LINKS = ("IsSupplementTo", "IsCitedBy", "IsReferencedBy")


def main() -> None:
    """Print the DataCite record of each Zenodo number given on the command line."""
    n_chars = int(sys.argv[1])
    for number in sys.argv[2:]:
        request = urllib.request.Request(API + number, headers={"User-Agent": "datacite-search/1.0"})
        try:
            with urllib.request.urlopen(request, timeout=TIMEOUT_S) as reply:
                attr = json.load(reply)["data"]["attributes"]
        except urllib.error.URLError as err:
            print(f"=== {number} ERR {err}\n")
            continue
        text = " ".join(d.get("description", "") for d in attr.get("descriptions", []))
        text = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", text)))
        papers = [
            r["relatedIdentifier"]
            for r in attr.get("relatedIdentifiers", [])
            if "arxiv" in r["relatedIdentifier"].lower() or r.get("relationType") in PAPER_LINKS
        ]
        creators = ", ".join(c["name"] for c in attr["creators"][:3])
        print(
            f"=== {number} ({attr.get('publicationYear')}) {attr['titles'][0]['title'][:150]}\n"
            f"   by {creators}; papers {papers[:3]}; version {attr.get('version')}\n   {text[:n_chars]}\n"
        )


if __name__ == "__main__":
    main()
