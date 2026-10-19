# Plain-involution (4,12) folded-code catalogue

This table lists the four codes, one per (n,k). Three parents and one fold have exact
distances; the other three folds have intervals.

| P | Folded [[n,k,d]] | Parent [[n,k,d]] | Folded check weight | Distance summary |
|---:|---|---|---:|---|
| 31 | [[[186,65,15]]](instances/plain412_original_p31.json) | [[[372,130,16]]](parents/plain412_original_p31.cpm) | 12 | [Exact fold](distance/plain412_original_p31.json) |
| 41 | [[[246,85,15–18]]](instances/plain412_six_060b7201d7_t61_p41_06.json) | [[[492,170,20]]](parents/plain412_six_060b7201d7_t61_p41_06.cpm) | 12 | [Bounded fold](distance/plain412_six_060b7201d7_t61_p41_06.json) |
| 61 | [[[366,125,16–24]]](instances/plain_j4l12_p31top_p61_s000.json) | [[[732,250,22–24]]](parents/plain_j4l12_p31top_p61_s000.cpm) | 12 | [Bounded parent and fold](distance/plain_j4l12_p31top_p61_s000.json) |
| 83 | [[[498,169,17–24]]](instances/plain_j4l12_p31top_p83_s000.json) | [[[996,338,24]]](parents/plain_j4l12_p31top_p83_s000.cpm) | 12 | [Exact parent, bounded fold](distance/plain_j4l12_p31top_p83_s000.json) |

The P61 parent has even distance, so its distance is 22 or 24. Every parent row
has weight 12 and every column has degree 4 per CSS sector. Folded Pauli weight
counts Y once. An exact parent distance does not make the folded distance exact.

Lower bounds come from exhaustive searches kept outside Git. The shared
validator checks the codes and witnesses but does not repeat those searches.
See the [README](README.md) for conventions and validation.
