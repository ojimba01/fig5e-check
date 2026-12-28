#!/usr/bin/env bash
# Step 1: fetch the open-access paper from PMC's public bucket and cut out the regions we measure.
# Needs: curl, poppler-utils (pdfimages), ImageMagick (convert).
set -euo pipefail
WORK="${1:?usage: fetch.sh <workdir>}"
mkdir -p "$WORK/paper"
BASE=https://pmc-oa-opendata.s3.amazonaws.com/PMC5447866.1
for f in PMC5447866.1.pdf PMC5447866.1.xml onc2016336x1.docx onc2016336x2.pdf; do
  curl -sS -m 120 "$BASE/$f" -o "$WORK/paper/$f"
done
# Figure 5 is embedded on page 6 of the article PDF at 3340x4558 px.
pdfimages -f 6 -l 6 -png "$WORK/paper/PMC5447866.1.pdf" "$WORK/fig5"
# Supplementary Figure S5 (patient table) is page 5 of the supplement.
pdfimages -f 5 -l 5 -png "$WORK/paper/onc2016336x2.pdf" "$WORK/s5"
F="$WORK/fig5-000.png"
# Fig. 5e: the four scatter plots (x, y offsets in the 3340x4558 image).
convert "$F" -crop 900x640+230+3330  +repage -colorspace Gray -depth 8 "$WORK/ubr5.pgm"
convert "$F" -crop 900x640+1110+3330 +repage -colorspace Gray -depth 8 "$WORK/dyrk2.pgm"
convert "$F" -crop 900x640+230+3960  +repage -colorspace Gray -depth 8 "$WORK/cdh1.pgm"
convert "$F" -crop 900x640+1110+3960 +repage -colorspace Gray -depth 8 "$WORK/moap1.pgm"
# Fig. 5d: the patient blots and the Coomassie loading stain.
convert "$F" -crop 1560x1420+290+1840 +repage -colorspace Gray -depth 8 "$WORK/panel_d.pgm"
echo "fetched and cropped into $WORK"
