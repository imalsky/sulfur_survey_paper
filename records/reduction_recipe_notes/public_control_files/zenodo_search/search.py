"""Search DataCite for Zenodo records matching each query given on the command line.

Zenodo refuses this machine, but DataCite indexes every Zenodo title and description.
One line is printed per record: id, year, first creator, flags, title. The flags mark
words in the description: E Eureka!, c control files, T exoTEDRF, J JEDI, F FIREFLy,
t Tiberius.
"""

import json
import sys
import urllib.error
import urllib.parse
import urllib.request

API = "https://api.datacite.org/dois?client-id=cern.zenodo&page[size]=60&query="
TIMEOUT_S = 60
FLAGS = (
    ("E", "ureka"),
    ("c", "control file"),
    ("c", ".ecf"),
    ("T", "exotedrf"),
    ("J", "jedi"),
    ("F", "firefly"),
    ("t", "tiberius"),
)


def main() -> None:
    """Search DataCite for each query given on the command line and print one line per new record."""
    seen = set()
    for query in sys.argv[1:]:
        request = urllib.request.Request(API + urllib.parse.quote(query), headers={"User-Agent": "datacite-search/1.0"})
        try:
            with urllib.request.urlopen(request, timeout=TIMEOUT_S) as reply:
                found = json.load(reply)
        except urllib.error.URLError as err:
            print(f"ERR {query}: {err}")
            continue
        print(f"## {query}: {found['meta']['total']} hits")
        for record in found["data"]:
            attr = record["attributes"]
            if attr["doi"] in seen:
                continue
            seen.add(attr["doi"])
            title = (attr["titles"] or [{}])[0].get("title", "")[:110]
            who = (attr["creators"] or [{}])[0].get("name", "")[:22]
            text = " ".join(d.get("description", "") for d in attr.get("descriptions", [])).lower()
            flags = "".join(flag for flag, word in FLAGS if word in text)
            number = attr["doi"].split("zenodo.")[-1]
            print(f"  {number:>9} {attr.get('publicationYear')} {who:22s} [{flags:4s}] {title}")


if __name__ == "__main__":
    main()
