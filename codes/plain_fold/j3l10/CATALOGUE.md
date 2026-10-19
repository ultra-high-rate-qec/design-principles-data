# Plain-involution (3,10) folded-code catalogue

The tables list all 25 realizations with their parent CSS codes. All parent
and folded distances are exact. Parameters are `[[n,k,d]]`: physical qubits,
logical qubits and minimum distance. The parents have `(J,L)=(3,10)` and check
weight 10. Parent and folded distances need not agree.

Each folded parameter links to the mixed-Pauli definition, each parent
parameter links to the CPM matrix, and each Record links to the witnesses and
distance evidence. The check weight column is the maximum weight of a supplied
folded generator, with Y counted as one occupied qubit. The Realization column
gives the source group and, where the definition's `source_case_id` has one,
its `even` or `strict` suffix.

## Selected entries

These 16 entries are marked `selected: true` in the JSON catalogue.

| P | Realization | Exact folded [[n,k,d]] | Exact parent [[n,k,d]] | Max. folded check weight | Evidence |
|---:|---|---|---|---:|---|
| 16 | main / even | [[[80,34,4]]](instances/plain_j3l10_main_p16_k68_even.json) | [[[160,68,6]]](parents/plain_j3l10_main_p16_k68_even.cpm) | 10 | [Record](distance/plain_j3l10_main_p16_k68_even.json) |
| 22 | main / even | [[[110,46,7]]](instances/plain_j3l10_main_p22_k92_even.json) | [[[220,92,8]]](parents/plain_j3l10_main_p22_k92_even.cpm) | 10 | [Record](distance/plain_j3l10_main_p22_k92_even.json) |
| 30 | main / even | [[[150,62,8]]](instances/plain_j3l10_main_p30_k124_even.json) | [[[300,124,8]]](parents/plain_j3l10_main_p30_k124_even.cpm) | 10 | [Record](distance/plain_j3l10_main_p30_k124_even.json) |
| 38 | main / strict | [[[190,78,9]]](instances/plain_j3l10_main_p38_k156_strict.json) | [[[380,156,10]]](parents/plain_j3l10_main_p38_k156_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p38_k156_strict.json) |
| 46 | main / strict | [[[230,94,10]]](instances/plain_j3l10_main_p46_k188_strict.json) | [[[460,188,10]]](parents/plain_j3l10_main_p46_k188_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p46_k188_strict.json) |
| 47 | odd | [[[235,96,7]]](instances/plain_j3l10_odd_p47_k192.json) | [[[470,192,10]]](parents/plain_j3l10_odd_p47_k192.cpm) | 9 | [Record](distance/plain_j3l10_odd_p47_k192.json) |
| 54 | main / strict | [[[270,110,10]]](instances/plain_j3l10_main_p54_k220_strict.json) | [[[540,220,12]]](parents/plain_j3l10_main_p54_k220_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p54_k220_strict.json) |
| 62 | main / strict | [[[310,126,11]]](instances/plain_j3l10_main_p62_k252_strict.json) | [[[620,252,12]]](parents/plain_j3l10_main_p62_k252_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p62_k252_strict.json) |
| 68 | main / strict | [[[340,138,11]]](instances/plain_j3l10_main_p68_k276_strict.json) | [[[680,276,12]]](parents/plain_j3l10_main_p68_k276_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p68_k276_strict.json) |
| 74 | main / strict | [[[370,150,12]]](instances/plain_j3l10_main_p74_k300_strict.json) | [[[740,300,12]]](parents/plain_j3l10_main_p74_k300_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p74_k300_strict.json) |
| 80 | main / strict | [[[400,162,10]]](instances/plain_j3l10_main_p80_k324_strict.json) | [[[800,324,12]]](parents/plain_j3l10_main_p80_k324_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p80_k324_strict.json) |
| 86 | main / strict | [[[430,174,12]]](instances/plain_j3l10_main_p86_k348_strict.json) | [[[860,348,12]]](parents/plain_j3l10_main_p86_k348_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p86_k348_strict.json) |
| 94 | topology / strict | [[[470,190,13]]](instances/plain_j3l10_topology_p94_k380_strict.json) | [[[940,380,14]]](parents/plain_j3l10_topology_p94_k380_strict.cpm) | 10 | [Record](distance/plain_j3l10_topology_p94_k380_strict.json) |
| 97 | odd | [[[485,196,9]]](instances/plain_j3l10_odd_p97_k392.json) | [[[970,392,10]]](parents/plain_j3l10_odd_p97_k392.cpm) | 9 | [Record](distance/plain_j3l10_odd_p97_k392.json) |
| 100 | main / strict | [[[500,202,14]]](instances/plain_j3l10_main_p100_k404_strict.json) | [[[1000,404,14]]](parents/plain_j3l10_main_p100_k404_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p100_k404_strict.json) |
| 100 | topology / strict | [[[500,203,11]]](instances/plain_j3l10_topology_p100_k406_strict.json) | [[[1000,406,12]]](parents/plain_j3l10_topology_p100_k406_strict.cpm) | 10 | [Record](distance/plain_j3l10_topology_p100_k406_strict.json) |

## Additional realizations

These nine alternatives have their own matrices and involutions. Equal
parameters do not imply identical or equivalent codes. The `[[500,202]]`
realizations include two with distance 14 and one with distance 8.

| P | Realization | Exact folded [[n,k,d]] | Exact parent [[n,k,d]] | Max. folded check weight | Evidence |
|---:|---|---|---|---:|---|
| 62 | expanded / even | [[[310,126,11]]](instances/plain_j3l10_expanded_p62_k252_even.json) | [[[620,252,12]]](parents/plain_j3l10_expanded_p62_k252_even.cpm) | 10 | [Record](distance/plain_j3l10_expanded_p62_k252_even.json) |
| 74 | topology / even | [[[370,150,12]]](instances/plain_j3l10_topology_p74_k300_even.json) | [[[740,300,12]]](parents/plain_j3l10_topology_p74_k300_even.cpm) | 10 | [Record](distance/plain_j3l10_topology_p74_k300_even.json) |
| 74 | topology / strict | [[[370,150,11]]](instances/plain_j3l10_topology_p74_k300_strict.json) | [[[740,300,12]]](parents/plain_j3l10_topology_p74_k300_strict.cpm) | 10 | [Record](distance/plain_j3l10_topology_p74_k300_strict.json) |
| 86 | topology / even | [[[430,174,11]]](instances/plain_j3l10_topology_p86_k348_even.json) | [[[860,348,12]]](parents/plain_j3l10_topology_p86_k348_even.cpm) | 10 | [Record](distance/plain_j3l10_topology_p86_k348_even.json) |
| 86 | topology / strict | [[[430,174,12]]](instances/plain_j3l10_topology_p86_k348_strict.json) | [[[860,348,12]]](parents/plain_j3l10_topology_p86_k348_strict.cpm) | 10 | [Record](distance/plain_j3l10_topology_p86_k348_strict.json) |
| 94 | main / strict | [[[470,190,12]]](instances/plain_j3l10_main_p94_k380_strict.json) | [[[940,380,14]]](parents/plain_j3l10_main_p94_k380_strict.cpm) | 10 | [Record](distance/plain_j3l10_main_p94_k380_strict.json) |
| 94 | topology / even | [[[470,190,11]]](instances/plain_j3l10_topology_p94_k380_even.json) | [[[940,380,14]]](parents/plain_j3l10_topology_p94_k380_even.cpm) | 10 | [Record](distance/plain_j3l10_topology_p94_k380_even.json) |
| 100 | topology / even | [[[500,202,8]]](instances/plain_j3l10_topology_p100_k404_even.json) | [[[1000,404,14]]](parents/plain_j3l10_topology_p100_k404_even.cpm) | 10 | [Record](distance/plain_j3l10_topology_p100_k404_even.json) |
| 100 | topology / strict | [[[500,202,14]]](instances/plain_j3l10_topology_p100_k404_strict.json) | [[[1000,404,14]]](parents/plain_j3l10_topology_p100_k404_strict.cpm) | 10 | [Record](distance/plain_j3l10_topology_p100_k404_strict.json) |

The [machine-readable catalogue](catalogue.json) holds the same entries. The
[README](README.md) describes the selection rule, the coordinate conventions
and the distance evidence.
