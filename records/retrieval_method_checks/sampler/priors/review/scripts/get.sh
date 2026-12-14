#!/bin/bash
# usage: get.sh <name> <arxiv id>; saves pdf and text in fetched/
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_priors/review/fetched
curl -sL --max-time 120 -A "research-client" -o "$D/$1.pdf" "https://arxiv.org/pdf/$2" || { echo "$1 FETCH FAILED"; exit 1; }
if head -c 5 "$D/$1.pdf" | grep -q '%PDF'; then
  pdftotext -layout "$D/$1.pdf" "$D/$1.txt" && echo "$1 $2 $(wc -l < "$D/$1.txt") lines :: $(head -c 300 "$D/$1.txt" | tr -s ' \n' ' ')"
else
  echo "$1 $2 NOT A PDF: $(head -c 200 "$D/$1.pdf" | tr '\n' ' ')"
fi
