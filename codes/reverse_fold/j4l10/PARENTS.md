# Reverse-foldable (4,10) parent catalogue

A single distance value is exact, and `d <= x` is an upper bound with no recorded
lower bound. Every parent has check weight 10 and column weight 4. Each link opens the
parent's CPM definition. The P40 fold record is described in the [README](README.md).
The last column is an upper bound on the folded code's distance: the lighter of the
source table's folded witness and the fold of the parent witness. At P29 and P43 to
P49 the folds in [CATALOGUE.md](CATALOGUE.md) are separate spec codes, whose `E`,
`sigma` and `B` (and, except at P44, `rho`) differ from the parent's source entry, so
their bounds need not equal this column; at P49 the catalogue gives 23 against 24 here.

| P | Parent [[n,k]] | Parent distance | Status | Fold d <= |
|---:|---|---|---|---:|
| 12 | [[[120,30]]](parents/reverse_j4l10_p12.cpm) | 6 | exact | 6 |
| 14 | [[[140,34]]](parents/reverse_j4l10_p14.cpm) | 6 | exact | 6 |
| 16 | [[[160,38]]](parents/reverse_j4l10_p16.cpm) | 8 | exact | 8 |
| 18 | [[[180,42]]](parents/reverse_j4l10_p18.cpm) | 12 | exact | 11 |
| 20 | [[[200,46]]](parents/reverse_j4l10_p20.cpm) | 14 | exact | 12 |
| 22 | [[[220,50]]](parents/reverse_j4l10_p22.cpm) | 16 | exact | 13 |
| 24 | [[[240,54]]](parents/reverse_j4l10_p24.cpm) | 16 | exact | 13 |
| 25 | [[[250,56]]](parents/reverse_j4l10_p25.cpm) | 16 | exact | 13 |
| 26 | [[[260,58]]](parents/reverse_j4l10_p26.cpm) | 16 | exact | 14 |
| 27 | [[[270,60]]](parents/reverse_j4l10_p27.cpm) | 16 | exact | 14 |
| 28 | [[[280,62]]](parents/reverse_j4l10_p28.cpm) | 16 | exact | 15 |
| 29 | [[[290,64]]](parents/reverse_j4l10_p29.cpm) | 18 | exact | 15 |
| 30 | [[[300,66]]](parents/reverse_j4l10_p30.cpm) | 18 | exact | 16 |
| 31 | [[[310,68]]](parents/reverse_j4l10_p31.cpm) | 18 | exact | 16 |
| 32 | [[[320,70]]](parents/reverse_j4l10_p32.cpm) | 20 | exact | 17 |
| 33 | [[[330,72]]](parents/reverse_j4l10_p33.cpm) | 20 | exact | 17 |
| 34 | [[[340,74]]](parents/reverse_j4l10_p34.cpm) | 20 | exact | 18 |
| 35 | [[[350,76]]](parents/reverse_j4l10_p35.cpm) | 20 | exact | 18 |
| 36 | [[[360,78]]](parents/reverse_j4l10_p36.cpm) | 18 | exact | 18 |
| 37 | [[[370,80]]](parents/reverse_j4l10_p37.cpm) | d <= 22 | upper bound only | 19 |
| 38 | [[[380,82]]](parents/reverse_j4l10_p38.cpm) | d <= 22 | upper bound only | 19 |
| 39 | [[[390,84]]](parents/reverse_j4l10_p39.cpm) | d <= 24 | upper bound only | 19 |
| 40 | [[[400,86]]](parents/reverse_j4l10_p40.cpm) | 22 | exact; fold [[200,43,20]] exact ([record](folds/reverse_j4l10_p40.json)) | 20 |
| 41 | [[[410,88]]](parents/reverse_j4l10_p41.cpm) | d <= 22 | upper bound only | 20 |
| 43 | [[[430,92]]](parents/reverse_j4l10_p43.cpm) | d <= 24 | upper bound only | 21 |
| 44 | [[[440,94]]](parents/reverse_j4l10_p44.cpm) | d <= 24 | upper bound only | 21 |
| 45 | [[[450,96]]](parents/reverse_j4l10_p45.cpm) | d <= 24 | upper bound only | 21 |
| 46 | [[[460,98]]](parents/reverse_j4l10_p46.cpm) | d <= 26 | upper bound only | 22 |
| 47 | [[[470,100]]](parents/reverse_j4l10_p47.cpm) | d <= 26 | upper bound only | 22 |
| 49 | [[[490,104]]](parents/reverse_j4l10_p49.cpm) | d <= 26 | upper bound only | 24 |
| 61 | [[[610,128]]](parents/reverse_j4l10_p61.cpm) | d <= 28 | upper bound only | 28 |
| 73 | [[[730,152]]](parents/reverse_j4l10_p73.cpm) | d <= 38 | upper bound only | 34 |
| 85 | [[[850,176]]](parents/reverse_j4l10_p85.cpm) | d <= 32 | upper bound only | 32 |
