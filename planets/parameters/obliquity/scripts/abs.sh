#!/bin/bash
OUT=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/obliquity/downloads/arxiv
mkdir -p $OUT
for id in "$@"; do
 curl -sS -G --max-time 60 "https://export.arxiv.org/api/query" --data-urlencode "id_list=$id" -o $OUT/$id.xml
 python3 -I -c '
import sys,re
t=open(sys.argv[1]).read()
e=t.split("<entry>")[1]
g=lambda k:re.sub(r"\s+"," ",re.search("<%s[^>]*>(.*?)</%s>"%(k,k),e,re.S).group(1)).strip()
au=re.findall(r"<name>(.*?)</name>",e)
print("###",sys.argv[2],g("published")[:10],au[0],"|",g("title")); print(g("summary")); print()
' $OUT/$id.xml $id
 sleep 3
done
