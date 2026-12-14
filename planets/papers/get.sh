#!/bin/bash
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/literature/pdf
curl -sL --max-time 90 -A "research-client" -o $D/$1.pdf https://arxiv.org/pdf/$2 && pdftotext $D/$1.pdf $D/$1.txt && echo "$1 $2 $(wc -l < $D/$1.txt) lines; $(head -c 200 $D/$1.txt | tr '\n' ' ')"
