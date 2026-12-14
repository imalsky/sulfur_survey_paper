#!/bin/bash
# usage: arx.sh "<query>" [n]
OUT=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/obliquity/downloads/arxiv
mkdir -p $OUT
q="$1"; n=${2:-5}
curl -sS -G --max-time 60 "https://export.arxiv.org/api/query" --data-urlencode "search_query=$q" --data-urlencode "max_results=$n" | python3 -I -c '
import sys,re
t=sys.stdin.read()
for e in t.split("<entry>")[1:]:
    g=lambda k:re.sub(r"\s+"," ",re.search("<%s[^>]*>(.*?)</%s>"%(k,k),e,re.S).group(1)).strip()
    au=re.findall(r"<name>(.*?)</name>",e)
    print(g("id").split("/abs/")[-1],"|",g("published")[:10],"|",au[0],"|",g("title"))
'
