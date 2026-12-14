#!/bin/bash
# usage: pdf.sh id  -> downloads pdf, converts to txt
D=/home/imalsky/VULCAN_Project/vulcan-retrieval/scratch/survey_decisions/obliquity/downloads/pdf
mkdir -p $D
curl -sS -L --max-time 60 -o $D/$1.pdf "https://arxiv.org/pdf/$1" && pdftotext -layout $D/$1.pdf $D/$1.txt && wc -c $D/$1.txt
