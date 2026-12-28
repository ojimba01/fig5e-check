# 20 lanes, 16 points

An independent, reproducible check of the claim that four patient measurements were dropped from
Figure 5e of Matsuura et al., *Oncogene* 36, 1698–1706 (2017), [doi:10.1038/onc.2016.336](https://doi.org/10.1038/onc.2016.336).

**Site:** https://ojimba01.github.io/fig5e-check/

## What we found

| Question | Answer |
|---|---|
| Do the sample counts in the paper disagree? | Yes. Methods and blot: 20 (11 + 9). Supplementary table: 19 (10 + 9). Fig. 5e plots: 16 (9 + 7). No exclusion is explained. |
| Do the published p-values follow from the plotted points? | Yes. UBR5 0.0186 recomputed vs 0.0190 published; Dyrk2 0.0007 and Cdh1 0.0138 match exactly; MOAP-1 0.168 vs 0.173. |
| Would all 20 samples have missed p < 0.05 for UBR5? | Cannot be settled from the published image. Our estimate ranges from 0.029 to 0.088 across 27 measurement settings. |
| Does this show fraud? | No. The same 9 + 7 appears in all four proteins, and intent cannot be read from a figure. It is an unexplained exclusion that the authors or journal should clarify. |

## Rerun it

Needs `curl`, `poppler-utils`, ImageMagick and `python3` with `numpy`.

```bash
bash analysis/run_all.sh
```

| Script | What it does |
|---|---|
| `analysis/fetch.sh` | Downloads the open-access paper from PubMed Central and extracts Figure 5 at full resolution |
| `analysis/digitize.py` | Reads the plotted points off each Fig. 5e scatter plot and reruns the t-test |
| `analysis/ubr5_check.py` | Adds the UBR5 point that sits on the axis and checks the result against digitizing noise |
| `analysis/densito.py` | Estimates all 20 lane values from the published blot image |
| `analysis/joint.py` | Searches for the set of four lanes whose removal best matches the published plots |
| `analysis/export.py` | Repeats the estimate under 27 measurement settings and writes `data/data.json` for the site |
| `analysis/overlap.py` | Tests whether points hidden behind visible markers could account for the missing samples |
| `analysis/explanations.py` | Checks ordinary reasons for leaving samples out: outlier tests and gel quality measures |

## Limits

We have not seen raw data, the original post's analysis, PubPeer, or any response from the authors.
The blot estimates come from a compressed published image with saturated bands and are rough.
See the "Limits & sources" page of the site.

## Licence

Figures in `assets/` are from the paper, © The Authors, reproduced unaltered (resized only) under
[CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Everything else here is released under CC0.
