# ECLIPSE gene curation inspection report

*Generated 2026-12-10 15:07 UTC by inspect_genes.py v1.0 — read-only audit, no data files were modified.*

Goal: decide which genes become **quick-pick chips** in `generate_gene_page.py` (clinically significant, discriminative) and which to leave to the searchable frequency table only (universal housekeeping/intrinsic genes).

---
## AMR — 6,143 unique genes

Approx. genome universe (max genomes per gene): 1,758

### Prevalence distribution

| Prevalence band | Genes |
|---|---|
| ≥ 95%  (universal — chip-bloat risk) | 0 |
| 90–95% | 3 |
| 50–90%  (common) | 5 |
| 10–50%  (discriminative) | 52 |
| 1–10%  (discriminative) | 135 |
| 0.1–1%  (rare but real) | 258 |
| < 0.1%  (singletons/oddballs) | 5,690 |
| 0%  (freq row but no genomes) | 0 |

### Breakdown by gene type

| Gene type | Genes | Max prevalence % | Top gene |
|---|---|---|---|
| AMR | 365 | 94.77 | blaEC |
| VIRULENCE | 186 | 86.15 | fdeC |
| STRESS | 57 | 91.05 | ariR |
| POINT | 5,535 | 0.05 | 16S_A1055A |

### Breakdown by class

| Class | Genes | Max prevalence % | Top gene |
|---|---|---|---|
| NA | 5,526 | 91.05 | ariR |
| EFFLUX | 6 | 93.64 | acrF |
| BETA-LACTAM | 168 | 94.77 | blaEC |
| QUINOLONE | 76 | 42.91 | gyrA_S83L |
| AMINOGLYCOSIDE | 39 | 46.95 | aph(3'')-Ib |
| SULFONAMIDE | 6 | 48.03 | sul2 |
| MACROLIDE | 14 | 34.29 | mrx(A) |
| TETRACYCLINE | 16 | 34.56 | tet(A) |
| TRIMETHOPRIM | 16 | 21.08 | dfrA17 |
| MERCURY | 8 | 13.37 | merR |
| COPPER | 7 | 7.28 | pcoS |
| COPPER/SILVER | 6 | 7.44 | silR |
| QUATERNARY AMMONIUM | 4 | 32.94 | qacEdelta1 |
| PHENICOL | 10 | 15.9 | catB3 |
| FOSFOMYCIN | 17 | 18.98 | uhpT_E350Q |
| TELLURIUM | 6 | 5.98 | terD |
| AMINOGLYCOSIDE/QUINOLONE | 2 | 16.06 | aac(6')-Ib-cr5 |
| SILVER | 2 | 7.22 | silE |
| FOSMIDOMYCIN | 2 | 13.1 | cyaA_S352T |
| NITROFURAN | 69 | 4.8 | nfsA_G126R |
| MULTIDRUG | 46 | 3.94 | acrR_V29YfsTer44 |
| BLEOMYCIN | 1 | 11.91 | ble |
| ARSENIC | 4 | 4.85 | arsD |
| STREPTOTHRICIN | 2 | 7.82 | sat2 |
| LINCOSAMIDE/MACROLIDE/STREPTOGRAMIN | 1 | 5.07 | erm(B) |

### Possible alias / sibling groups (NORMALISATION candidates)

**Same-stem families** (expected allele variation — pick which alleles deserve chips, e.g. `blaCTX-M-15/14/27`):

| Stem | Distinct gene names |
|---|---|
| sct | 23S_C1044T, 23S_C1172T, 23S_C1178T, 23S_C1349T, 23S_C140T, 23S_C1417T, 23S_C1437T, 23S_C1451T, 23S_C1454T, 23S_C1472T, 23S_C1480T, 23S_C1488T, 23S_C1493T, 23S_C1507T, 23S_C1518T, 23S_C1531T, 23S_C1547T, 23S_C1595T, 23S_C163T, 23S_C1725T, 23S_C1728T, 23S_C1741T, 23S_C1752T, 23S_C1870T, 23S_C1985T, 23S_C1986T, 23S_C1999T, 23S_C208T, 23S_C211T, 23S_C2339T, 23S_C237T, 23S_C239T, 23S_C2628T, 23S_C2636T, 23S_C2676T, 23S_C2712T, 23S_C274T, 23S_C2774T, 23S_C2796T, 23S_C281T, 23S_C2827T, 23S_C2840T, 23S_C2853T, 23S_C2875T, 23S_C2901T, 23S_C302T, 23S_C314T, 23S_C316T, 23S_C31T, 23S_C33T, 23S_C353T, 23S_C357T, 23S_C366T, 23S_C455T, 23S_C490T, 23S_C611T, 23S_C645T, 23S_C680T, 23S_C736T, 23S_C846T, 23S_C853T, 23S_C885T, 23S_C8T, 23S_C902T, 23S_C903T, 23S_C935T, 23S_C982T, 23S_C991T |
| sga | 23S_G1017A, 23S_G1034A, 23S_G1107A, 23S_G1163A, 23S_G1171A, 23S_G1185A, 23S_G1218A, 23S_G122A, 23S_G1288A, 23S_G1300A, 23S_G1381A, 23S_G1382A, 23S_G1422A, 23S_G1436A, 23S_G1444A, 23S_G1445A, 23S_G1473A, 23S_G1475A, 23S_G1482A, 23S_G1483A, 23S_G1517A, 23S_G1527A, 23S_G1529A, 23S_G1537A, 23S_G1718A, 23S_G1731A, 23S_G1735A, 23S_G1860A, 23S_G1954A, 23S_G2100A, 23S_G2140A, 23S_G2156A, 23S_G2162A, 23S_G2237A, 23S_G2239A, 23S_G2293A, 23S_G2375A, 23S_G2525A, 23S_G2642A, 23S_G2648A, 23S_G2729A, 23S_G2799A, 23S_G2802A, 23S_G2819A, 23S_G2834A, 23S_G2839A, 23S_G2844A, 23S_G285A, 23S_G2877A, 23S_G2895A, 23S_G312A, 23S_G350A, 23S_G356A, 23S_G389A, 23S_G469A, 23S_G488A, 23S_G537A, 23S_G543A, 23S_G58A, 23S_G620A, 23S_G663A, 23S_G836A, 23S_G875A, 23S_G879A, 23S_G914A, 23S_G924A, 23S_G93A, 23S_G9A |
| stc | 23S_T1119C, 23S_T113C, 23S_T1183C, 23S_T1198C, 23S_T1209C, 23S_T1211C, 23S_T1229C, 23S_T1231C, 23S_T1400C, 23S_T1415C, 23S_T1506C, 23S_T1513C, 23S_T158C, 23S_T1712C, 23S_T1714C, 23S_T1729C, 23S_T1730C, 23S_T1865C, 23S_T1882C, 23S_T1979C, 23S_T2098C, 23S_T2137C, 23S_T2139C, 23S_T2213C, 23S_T2265C, 23S_T2552C, 23S_T2613C, 23S_T2629C, 23S_T2783C, 23S_T2794C, 23S_T2797C, 23S_T2798C, 23S_T2817C, 23S_T2832C, 23S_T365C, 23S_T542C, 23S_T593C, 23S_T646C, 23S_T652C, 23S_T766C, 23S_T78C, 23S_T868C, 23S_T884C |
| srrsbga | 16S_rrsB_G1002A, 16S_rrsB_G100A, 16S_rrsB_G1041A, 16S_rrsB_G1043A, 16S_rrsB_G1134A, 16S_rrsB_G122A, 16S_rrsB_G1244A, 16S_rrsB_G1260A, 16S_rrsB_G1272A, 16S_rrsB_G1279A, 16S_rrsB_G1355A, 16S_rrsB_G1356A, 16S_rrsB_G1422A, 16S_rrsB_G1426A, 16S_rrsB_G1438A, 16S_rrsB_G1497A, 16S_rrsB_G165A, 16S_rrsB_G211A, 16S_rrsB_G213A, 16S_rrsB_G220A, 16S_rrsB_G226A, 16S_rrsB_G258A, 16S_rrsB_G278A, 16S_rrsB_G305A, 16S_rrsB_G39A, 16S_rrsB_G41A, 16S_rrsB_G444A, 16S_rrsB_G474A, 16S_rrsB_G491A, 16S_rrsB_G544A, 16S_rrsB_G650A, 16S_rrsB_G668A, 16S_rrsB_G745A, 16S_rrsB_G76A, 16S_rrsB_G79A, 16S_rrsB_G832A, 16S_rrsB_G874A, 16S_rrsB_G933A |
| srrscga | 16S_rrsC_G1002A, 16S_rrsC_G100A, 16S_rrsC_G1041A, 16S_rrsC_G1043A, 16S_rrsC_G1134A, 16S_rrsC_G122A, 16S_rrsC_G1244A, 16S_rrsC_G1260A, 16S_rrsC_G1272A, 16S_rrsC_G1279A, 16S_rrsC_G1355A, 16S_rrsC_G1356A, 16S_rrsC_G1422A, 16S_rrsC_G1426A, 16S_rrsC_G1438A, 16S_rrsC_G1497A, 16S_rrsC_G165A, 16S_rrsC_G211A, 16S_rrsC_G213A, 16S_rrsC_G220A, 16S_rrsC_G258A, 16S_rrsC_G278A, 16S_rrsC_G305A, 16S_rrsC_G39A, 16S_rrsC_G444A, 16S_rrsC_G474A, 16S_rrsC_G491A, 16S_rrsC_G544A, 16S_rrsC_G650A, 16S_rrsC_G668A, 16S_rrsC_G745A, 16S_rrsC_G76A, 16S_rrsC_G832A, 16S_rrsC_G874A, 16S_rrsC_G933A |
| scy | 23S_C1053Y, 23S_C1161Y, 23S_C1178Y, 23S_C1376Y, 23S_C1437Y, 23S_C1488Y, 23S_C1489Y, 23S_C1531Y, 23S_C1595Y, 23S_C1895Y, 23S_C192Y, 23S_C2175Y, 23S_C2207Y, 23S_C2636Y, 23S_C2712Y, 23S_C274Y, 23S_C2796Y, 23S_C281Y, 23S_C2896Y, 23S_C302Y, 23S_C316Y, 23S_C353Y, 23S_C357Y, 23S_C486Y, 23S_C487Y, 23S_C523Y, 23S_C634Y, 23S_C680Y, 23S_C692Y, 23S_C816Y, 23S_C837Y, 23S_C846Y, 23S_C893Y, 23S_C935Y, 23S_C985Y |
| sgr | 23S_G1171R, 23S_G1435R, 23S_G1473R, 23S_G1483R, 23S_G1988R, 23S_G2024R, 23S_G2251R, 23S_G2282R, 23S_G2363R, 23S_G2375R, 23S_G2444R, 23S_G2553R, 23S_G2607R, 23S_G263R, 23S_G2799R, 23S_G2802R, 23S_G2844R, 23S_G285R, 23S_G2895R, 23S_G356R, 23S_G379R, 23S_G488R, 23S_G489R, 23S_G524R, 23S_G625R, 23S_G707R, 23S_G774R, 23S_G797R, 23S_G855R, 23S_G85R, 23S_G879R, 23S_G914R, 23S_G938R |
| sggn | 23S_G1283GN, 23S_G1339GN, 23S_G1424GN, 23S_G1432GN, 23S_G1435GN, 23S_G1501GN, 23S_G1715GN, 23S_G1753GN, 23S_G1807GN, 23S_G1863GN, 23S_G2057GN, 23S_G2083GN, 23S_G2128GN, 23S_G2186GN, 23S_G2201GN, 23S_G2588GN, 23S_G2618GN, 23S_G2633GN, 23S_G2664GN, 23S_G2763GN, 23S_G2867GN, 23S_G312GN, 23S_G326GN, 23S_G476GN, 23S_G539GN, 23S_G664GN, 23S_G682GN, 23S_G712GN, 23S_G748GN, 23S_G801GN, 23S_G953GN, 23S_GG495N |
| sgn | 23S_G1038N, 23S_G1136N, 23S_G1139N, 23S_G1190N, 23S_G1193N, 23S_G1339N, 23S_G1380N, 23S_G1421N, 23S_G1426N, 23S_G1697N, 23S_G185N, 23S_G1897N, 23S_G189N, 23S_G2209N, 23S_G258N, 23S_G261N, 23S_G2640N, 23S_G2645N, 23S_G2718N, 23S_G406N, 23S_G411N, 23S_G548N, 23S_G774N, 23S_G778N, 23S_G797N, 23S_G855N, 23S_G859N, 23S_G879N, 23S_G880N, 23S_G883N, 23S_G976N |
| srrsbct | 16S_rrsB_C1038T, 16S_rrsB_C1120T, 16S_rrsB_C1136T, 16S_rrsB_C1140T, 16S_rrsB_C1172T, 16S_rrsB_C1243T, 16S_rrsB_C1262T, 16S_rrsB_C1273T, 16S_rrsB_C1325T, 16S_rrsB_C1342T, 16S_rrsB_C1367T, 16S_rrsB_C183T, 16S_rrsB_C207T, 16S_rrsB_C210T, 16S_rrsB_C225T, 16S_rrsB_C248T, 16S_rrsB_C264T, 16S_rrsB_C285T, 16S_rrsB_C307T, 16S_rrsB_C443T, 16S_rrsB_C489T, 16S_rrsB_C490T, 16S_rrsB_C492T, 16S_rrsB_C54T, 16S_rrsB_C660T, 16S_rrsB_C726T, 16S_rrsB_C826T, 16S_rrsB_C841T, 16S_rrsB_C868T, 16S_rrsB_C90T |
| sccn | 23S_C1045CN, 23S_C1114CN, 23S_C116CN, 23S_C1278CN, 23S_C1305CN, 23S_C1362CN, 23S_C1437CN, 23S_C1480CN, 23S_C1550CN, 23S_C1607CN, 23S_C1658CN, 23S_C1675CN, 23S_C1706CN, 23S_C1800CN, 23S_C1879CN, 23S_C1958CN, 23S_C2066CN, 23S_C2222CN, 23S_C2347CN, 23S_C2395CN, 23S_C2771CN, 23S_C2774CN, 23S_C2793CN, 23S_C2896CN, 23S_C417CN, 23S_C455CN, 23S_C601CN, 23S_C634CN, 23S_C791CN, 23S_C898CN |
| sgt | 23S_G1024T, 23S_G1190T, 23S_G1299T, 23S_G1309T, 23S_G1388T, 23S_G1422T, 23S_G1448T, 23S_G1478T, 23S_G1555T, 23S_G1949T, 23S_G2363T, 23S_G2399T, 23S_G2524T, 23S_G2729T, 23S_G2782T, 23S_G2799T, 23S_G2816T, 23S_G2825T, 23S_G301T, 23S_G408T, 23S_G548T, 23S_G625T, 23S_G649T, 23S_G690T, 23S_G695T, 23S_G726T, 23S_G760T, 23S_G953T, 23S_G976T, 23S_G989T |
| srrscct | 16S_rrsC_C1038T, 16S_rrsC_C1120T, 16S_rrsC_C1136T, 16S_rrsC_C1140T, 16S_rrsC_C1172T, 16S_rrsC_C1243T, 16S_rrsC_C1262T, 16S_rrsC_C1273T, 16S_rrsC_C1325T, 16S_rrsC_C1342T, 16S_rrsC_C1367T, 16S_rrsC_C183T, 16S_rrsC_C207T, 16S_rrsC_C210T, 16S_rrsC_C248T, 16S_rrsC_C264T, 16S_rrsC_C285T, 16S_rrsC_C307T, 16S_rrsC_C443T, 16S_rrsC_C489T, 16S_rrsC_C490T, 16S_rrsC_C492T, 16S_rrsC_C660T, 16S_rrsC_C726T, 16S_rrsC_C826T, 16S_rrsC_C841T, 16S_rrsC_C868T, 16S_rrsC_C93T |
| sty | 23S_T1097Y, 23S_T1184Y, 23S_T1199Y, 23S_T1209Y, 23S_T1211Y, 23S_T1229Y, 23S_T1263Y, 23S_T1506Y, 23S_T1513Y, 23S_T1714Y, 23S_T1730Y, 23S_T1865Y, 23S_T1898Y, 23S_T18Y, 23S_T206Y, 23S_T2213Y, 23S_T2302Y, 23S_T2457Y, 23S_T2522Y, 23S_T2533Y, 23S_T2584Y, 23S_T2617Y, 23S_T2794Y, 23S_T2797Y, 23S_T34Y, 23S_T688Y, sty4826 |
| srrsbtc | 16S_rrsB_T1010C, 16S_rrsB_T1025C, 16S_rrsB_T1085C, 16S_rrsB_T1202C, 16S_rrsB_T137C, 16S_rrsB_T1537C, 16S_rrsB_T208C, 16S_rrsB_T323C, 16S_rrsB_T333C, 16S_rrsB_T358C, 16S_rrsB_T390C, 16S_rrsB_T405C, 16S_rrsB_T407C, 16S_rrsB_T434C, 16S_rrsB_T463C, 16S_rrsB_T464C, 16S_rrsB_T471C, 16S_rrsB_T473C, 16S_rrsB_T590C, 16S_rrsB_T594C, 16S_rrsB_T625C, 16S_rrsB_T801C, 16S_rrsB_T85C, 16S_rrsB_T89C, 16S_rrsB_T93C |
| sag | 23S_A1220G, 23S_A1347G, 23S_A1403G, 23S_A1502G, 23S_A1503G, 23S_A1548G, 23S_A1566G, 23S_A1596G, 23S_A1723G, 23S_A1746G, 23S_A1877G, 23S_A2051G, 23S_A2088G, 23S_A2154G, 23S_A2163G, 23S_A2191G, 23S_A2205G, 23S_A2211G, 23S_A2705G, 23S_A2887G, 23S_A626G, 23S_A654G, 23S_A756G, 23S_A83G, 23S_A892G |
| srrsbggn | 16S_rrsB_G1077GN, 16S_rrsB_G1104GN, 16S_rrsB_G1153GN, 16S_rrsB_G128GN, 16S_rrsB_G1454GN, 16S_rrsB_G1457GN, 16S_rrsB_G1486GN, 16S_rrsB_G1494GN, 16S_rrsB_G159GN, 16S_rrsB_G297GN, 16S_rrsB_G324GN, 16S_rrsB_G348GN, 16S_rrsB_G447GN, 16S_rrsB_G588GN, 16S_rrsB_G601GN, 16S_rrsB_G682GN, 16S_rrsB_G683GN, 16S_rrsB_G710GN, 16S_rrsB_G760GN, 16S_rrsB_G786GN, 16S_rrsB_G887GN, 16S_rrsB_G895GN, 16S_rrsB_G973GN, 16S_rrsB_G988GN |
| srrscggn | 16S_rrsC_G1077GN, 16S_rrsC_G1104GN, 16S_rrsC_G1153GN, 16S_rrsC_G128GN, 16S_rrsC_G1454GN, 16S_rrsC_G1457GN, 16S_rrsC_G1486GN, 16S_rrsC_G1494GN, 16S_rrsC_G159GN, 16S_rrsC_G297GN, 16S_rrsC_G324GN, 16S_rrsC_G348GN, 16S_rrsC_G447GN, 16S_rrsC_G588GN, 16S_rrsC_G601GN, 16S_rrsC_G682GN, 16S_rrsC_G683GN, 16S_rrsC_G710GN, 16S_rrsC_G760GN, 16S_rrsC_G786GN, 16S_rrsC_G887GN, 16S_rrsC_G895GN, 16S_rrsC_G973GN, 16S_rrsC_G988GN |
| srrsbgn | 16S_rrsB_G1309N, 16S_rrsB_G1310N, 16S_rrsB_G1385N, 16S_rrsB_G1387N, 16S_rrsB_G144N, 16S_rrsB_G148N, 16S_rrsB_G1514N, 16S_rrsB_G1517N, 16S_rrsB_G1530N, 16S_rrsB_G346N, 16S_rrsB_G615N, 16S_rrsB_G616N, 16S_rrsB_G628N, 16S_rrsB_G666N, 16S_rrsB_G671N, 16S_rrsB_G682N, 16S_rrsB_G858N, 16S_rrsB_G885N, 16S_rrsB_G887N, 16S_rrsB_G888N, 16S_rrsB_G925N, 16S_rrsB_G929N, 16S_rrsB_G953N |
| srrsbttn | 16S_rrsB_T1023TN, 16S_rrsB_T1065TN, 16S_rrsB_T1212TN, 16S_rrsB_T1286TN, 16S_rrsB_T1298TN, 16S_rrsB_T1414TN, 16S_rrsB_T1420TN, 16S_rrsB_T1464TN, 16S_rrsB_T1485TN, 16S_rrsB_T1537TN, 16S_rrsB_T185TN, 16S_rrsB_T209TN, 16S_rrsB_T239TN, 16S_rrsB_T296TN, 16S_rrsB_T323TN, 16S_rrsB_T427TN, 16S_rrsB_T458TN, 16S_rrsB_T610TN, 16S_rrsB_T638TN, 16S_rrsB_T662TN, 16S_rrsB_T677TN, 16S_rrsB_T772TN, 16S_rrsB_T905TN |
| srrscgn | 16S_rrsC_G1309N, 16S_rrsC_G1310N, 16S_rrsC_G1385N, 16S_rrsC_G1387N, 16S_rrsC_G144N, 16S_rrsC_G148N, 16S_rrsC_G1514N, 16S_rrsC_G1517N, 16S_rrsC_G1530N, 16S_rrsC_G346N, 16S_rrsC_G615N, 16S_rrsC_G616N, 16S_rrsC_G628N, 16S_rrsC_G666N, 16S_rrsC_G671N, 16S_rrsC_G682N, 16S_rrsC_G858N, 16S_rrsC_G885N, 16S_rrsC_G887N, 16S_rrsC_G888N, 16S_rrsC_G925N, 16S_rrsC_G929N, 16S_rrsC_G953N |
| srrscttn | 16S_rrsC_T1023TN, 16S_rrsC_T1065TN, 16S_rrsC_T1212TN, 16S_rrsC_T1286TN, 16S_rrsC_T1298TN, 16S_rrsC_T1414TN, 16S_rrsC_T1420TN, 16S_rrsC_T1464TN, 16S_rrsC_T1485TN, 16S_rrsC_T1537TN, 16S_rrsC_T185TN, 16S_rrsC_T209TN, 16S_rrsC_T239TN, 16S_rrsC_T296TN, 16S_rrsC_T323TN, 16S_rrsC_T427TN, 16S_rrsC_T458TN, 16S_rrsC_T610TN, 16S_rrsC_T638TN, 16S_rrsC_T662TN, 16S_rrsC_T677TN, 16S_rrsC_T772TN, 16S_rrsC_T905TN |
| srrsctc | 16S_rrsC_T1010C, 16S_rrsC_T1025C, 16S_rrsC_T1085C, 16S_rrsC_T1202C, 16S_rrsC_T137C, 16S_rrsC_T1537C, 16S_rrsC_T208C, 16S_rrsC_T323C, 16S_rrsC_T333C, 16S_rrsC_T390C, 16S_rrsC_T407C, 16S_rrsC_T434C, 16S_rrsC_T463C, 16S_rrsC_T464C, 16S_rrsC_T471C, 16S_rrsC_T473C, 16S_rrsC_T590C, 16S_rrsC_T594C, 16S_rrsC_T625C, 16S_rrsC_T801C, 16S_rrsC_T85C, 16S_rrsC_T90C |
| sca | 23S_C1044A, 23S_C1399A, 23S_C1558A, 23S_C1607A, 23S_C1612A, 23S_C2065A, 23S_C210A, 23S_C2164A, 23S_C2264A, 23S_C2354A, 23S_C240A, 23S_C2417A, 23S_C2452A, 23S_C257A, 23S_C2678A, 23S_C2762A, 23S_C2806A, 23S_C305A, 23S_C544A, 23S_C550A, 23S_C772A, 23S_C873A |
| stk | 23S_T1004K, 23S_T1012K, 23S_T1023K, 23S_T1035K, 23S_T1174K, 23S_T1209K, 23S_T1229K, 23S_T1683K, 23S_T2132K, 23S_T2203K, 23S_T2320K, 23S_T2324K, 23S_T2568K, 23S_T2571K, 23S_T2596K, 23S_T2622K, 23S_T2687K, 23S_T2798K, 23S_T328K, 23S_T552K, 23S_T87K, 23S_T955K |
| srrscag | 16S_rrsC_A1036G, 16S_rrsC_A1046G, 16S_rrsC_A1111G, 16S_rrsC_A129G, 16S_rrsC_A131G, 16S_rrsC_A139G, 16S_rrsC_A143G, 16S_rrsC_A1441G, 16S_rrsC_A1447G, 16S_rrsC_A1500G, 16S_rrsC_A167G, 16S_rrsC_A226G, 16S_rrsC_A238G, 16S_rrsC_A363G, 16S_rrsC_A408G, 16S_rrsC_A461G, 16S_rrsC_A600G, 16S_rrsC_A649G, 16S_rrsC_A72G, 16S_rrsC_A77G, 16S_rrsC_A79G |
| sttn | 23S_T1035TN, 23S_T1141TN, 23S_T120TN, 23S_T1282TN, 23S_T12TN, 23S_T1397TN, 23S_T1712TN, 23S_T1782TN, 23S_T2180TN, 23S_T2245TN, 23S_T235TN, 23S_T2431TN, 23S_T2832TN, 23S_T2849TN, 23S_T373TN, 23S_T546TN, 23S_T591TN, 23S_T720TN, 23S_T868TN, 23S_T894TN, 23S_TT545N |
| srrsbag | 16S_rrsB_A1036G, 16S_rrsB_A1046G, 16S_rrsB_A1111G, 16S_rrsB_A129G, 16S_rrsB_A131G, 16S_rrsB_A139G, 16S_rrsB_A143G, 16S_rrsB_A1441G, 16S_rrsB_A1447G, 16S_rrsB_A1500G, 16S_rrsB_A167G, 16S_rrsB_A238G, 16S_rrsB_A363G, 16S_rrsB_A408G, 16S_rrsB_A461G, 16S_rrsB_A600G, 16S_rrsB_A649G, 16S_rrsB_A72G, 16S_rrsB_A77G, 16S_rrsB_A80G |
| srrsbgt | 16S_rrsB_G1002T, 16S_rrsB_G1006T, 16S_rrsB_G1104T, 16S_rrsB_G1185T, 16S_rrsB_G1260T, 16S_rrsB_G1323T, 16S_rrsB_G1356T, 16S_rrsB_G1454T, 16S_rrsB_G204T, 16S_rrsB_G211T, 16S_rrsB_G369T, 16S_rrsB_G423T, 16S_rrsB_G444T, 16S_rrsB_G453T, 16S_rrsB_G474T, 16S_rrsB_G515T, 16S_rrsB_G537T, 16S_rrsB_G557T, 16S_rrsB_G800T, 16S_rrsB_G824T |
| srrscgt | 16S_rrsC_G1002T, 16S_rrsC_G1006T, 16S_rrsC_G1104T, 16S_rrsC_G1185T, 16S_rrsC_G1260T, 16S_rrsC_G1323T, 16S_rrsC_G1356T, 16S_rrsC_G1454T, 16S_rrsC_G204T, 16S_rrsC_G211T, 16S_rrsC_G423T, 16S_rrsC_G444T, 16S_rrsC_G453T, 16S_rrsC_G474T, 16S_rrsC_G515T, 16S_rrsC_G537T, 16S_rrsC_G557T, 16S_rrsC_G800T, 16S_rrsC_G824T, 16S_rrsC_G89T |
| sar | 23S_A1054R, 23S_A1220R, 23S_A1490R, 23S_A1548R, 23S_A1566R, 23S_A1569R, 23S_A1723R, 23S_A1987R, 23S_A2163R, 23S_A2205R, 23S_A2211R, 23S_A2560R, 23S_A2761R, 23S_A2887R, 23S_A324R, 23S_A348R, 23S_A412R, 23S_A563R, 23S_A599R, 23S_A83R |
| srrsbty | 16S_rrsB_T1010Y, 16S_rrsB_T1025Y, 16S_rrsB_T1118Y, 16S_rrsB_T1121Y, 16S_rrsB_T1315Y, 16S_rrsB_T1345Y, 16S_rrsB_T1376Y, 16S_rrsB_T137Y, 16S_rrsB_T1506Y, 16S_rrsB_T208Y, 16S_rrsB_T287Y, 16S_rrsB_T458Y, 16S_rrsB_T471Y, 16S_rrsB_T56Y, 16S_rrsB_T625Y, 16S_rrsB_T798Y, 16S_rrsB_T801Y, 16S_rrsB_T93Y, 16S_rrsB_T986Y |
| srrscty | 16S_rrsC_T1010Y, 16S_rrsC_T1025Y, 16S_rrsC_T1118Y, 16S_rrsC_T1121Y, 16S_rrsC_T1315Y, 16S_rrsC_T1345Y, 16S_rrsC_T1376Y, 16S_rrsC_T137Y, 16S_rrsC_T1506Y, 16S_rrsC_T208Y, 16S_rrsC_T287Y, 16S_rrsC_T458Y, 16S_rrsC_T471Y, 16S_rrsC_T56Y, 16S_rrsC_T625Y, 16S_rrsC_T798Y, 16S_rrsC_T801Y, 16S_rrsC_T90Y, 16S_rrsC_T986Y |
| scn | 23S_C1351N, 23S_C1446N, 23S_C1447N, 23S_C1489N, 23S_C1895N, 23S_C208N, 23S_C2179N, 23S_C236N, 23S_C240N, 23S_C2651N, 23S_C2787N, 23S_C2789N, 23S_C2840N, 23S_C2841N, 23S_C435N, 23S_C740N, 23S_C817N, 23S_C848N, 23S_C888N |
| srrsbccn | 16S_rrsB_C1045CN, 16S_rrsB_C1218CN, 16S_rrsB_C1336CN, 16S_rrsB_C1427CN, 16S_rrsB_C186CN, 16S_rrsB_C194CN, 16S_rrsB_C330CN, 16S_rrsB_C418CN, 16S_rrsB_C419CN, 16S_rrsB_C470CN, 16S_rrsB_C488CN, 16S_rrsB_C536CN, 16S_rrsB_C556CN, 16S_rrsB_C796CN, 16S_rrsB_C899CN, 16S_rrsB_C90CN, 16S_rrsB_C912CN, 16S_rrsB_CC738N |
| srrscar | 16S_rrsC_A1036R, 16S_rrsC_A1219R, 16S_rrsC_A1299R, 16S_rrsC_A131R, 16S_rrsC_A1346R, 16S_rrsC_A1483R, 16S_rrsC_A226R, 16S_rrsC_A28R, 16S_rrsC_A300R, 16S_rrsC_A371R, 16S_rrsC_A435R, 16S_rrsC_A456R, 16S_rrsC_A461R, 16S_rrsC_A629R, 16S_rrsC_A673R, 16S_rrsC_A681R, 16S_rrsC_A78R, 16S_rrsC_A79R |
| sgdel | 23S_G1139DEL, 23S_G1193DEL, 23S_G124DEL, 23S_G1426DEL, 23S_G189DEL, 23S_G2280DEL, 23S_G2375DEL, 23S_G2526DEL, 23S_G2550DEL, 23S_G2645DEL, 23S_G2799DEL, 23S_G411DEL, 23S_G496DEL, 23S_G543DEL, 23S_G620DEL, 23S_G630DEL, 23S_G778DEL, 23S_G859DEL |
| sggg | 23S_G1339GG, 23S_G1426GG, 23S_G1568GG, 23S_G1667GG, 23S_G1674GG, 23S_G1869GG, 23S_G1873GG, 23S_G1884GG, 23S_G189GG, 23S_G2125GG, 23S_G2405GG, 23S_G2536GG, 23S_G2597GG, 23S_G2625GG, 23S_G2645GG, 23S_G411GG, 23S_G537GG, 23S_G883GG |
| srrsbca | 16S_rrsB_C1262A, 16S_rrsB_C1322A, 16S_rrsB_C1536A, 16S_rrsB_C188A, 16S_rrsB_C210A, 16S_rrsB_C264A, 16S_rrsB_C386A, 16S_rrsB_C422A, 16S_rrsB_C469A, 16S_rrsB_C47A, 16S_rrsB_C507A, 16S_rrsB_C54A, 16S_rrsB_C569A, 16S_rrsB_C58A, 16S_rrsB_C876A, 16S_rrsB_C90A, 16S_rrsB_C99A |
| srrscccn | 16S_rrsC_C1045CN, 16S_rrsC_C1218CN, 16S_rrsC_C1336CN, 16S_rrsC_C1427CN, 16S_rrsC_C186CN, 16S_rrsC_C194CN, 16S_rrsC_C330CN, 16S_rrsC_C418CN, 16S_rrsC_C419CN, 16S_rrsC_C470CN, 16S_rrsC_C488CN, 16S_rrsC_C536CN, 16S_rrsC_C556CN, 16S_rrsC_C796CN, 16S_rrsC_C899CN, 16S_rrsC_C912CN, 16S_rrsC_CC738N |
*(+771 more — see worksheet)*

**Anagram collisions** (same letters, different order — classic VFDB alias typos like `csgG` vs `cgsG`; these SHOULD be normalised before becoming chips):

| Group | Gene → prevalence % |
|---|---|
| aaacey | cyaA_A349E (0.05%), cyaA_A363E (0.05%), cyaA_E818A (0.05%) |
| aaaciv | aac(3)-IVa (0.27%), aac(3)-VIa (1.13%) |
| aaacst | 23S_AAA1503CT (0.05%), 23S_AT541ACA (0.05%) |
| aaacsy | cyaA_A220S (0.05%), cyaA_A366S (0.05%), cyaA_A731S (0.05%), cyaA_S615A (0.05%) |
| aaacty | cyaA_A366T (0.05%), cyaA_A564T (0.05%), cyaA_T7A (0.05%), cyaA_T840A (0.05%) |
| aaacvy | cyaA_A459V (0.05%), cyaA_A537V (0.05%), cyaA_V454A (0.05%), cyaA_V556A (0.05%), cyaA_V766A (0.05%) |
| aaagst | 23S_AA877ATG (0.05%), 23S_AG547AAT (0.05%) |
| aabcelmt | blaTEM_A1096C (0.05%), blaTEM_A407C (0.05%), blaTEM_A42C (0.05%), blaTEM_C1005A (0.05%), blaTEM_C104A (0.05%), blaTEM_C1097A (0.05%), blaTEM_C327A (0.05%), blaTEM_C32A (0.05%), blaTEM_C954A (0.05%) |
| aabcgrrss | 16S_rrsB_A460AGC (0.05%), 16S_rrsB_A71AGC (0.05%), 16S_rrsB_AA1502CG (0.05%), 16S_rrsB_GA1018AC (0.05%), 16S_rrsB_GA79AC (0.05%) |
| aabcrs | acrB_A794S (0.05%), acrB_S875A (0.05%) |
| aabcrt | acrB_A165T (0.05%), acrB_A209T (0.05%), acrB_A304T (0.05%), acrB_A421T (0.05%), acrB_A753T (0.05%), acrB_A794T (0.05%), acrB_T853A (0.05%) |
| aabcrv | acrB_A311V (0.05%), acrB_A706V (0.05%), acrB_A793V (0.05%), acrB_V345A (0.05%), acrB_V382A (0.05%), acrB_V543A (0.05%), acrB_V576A (0.05%) |
| aabeglmt | blaTEM_A1022G (0.05%), blaTEM_A169G (0.05%), blaTEM_A175G (0.05%), blaTEM_A313G (0.05%), blaTEM_A346G (0.05%), blaTEM_A359G (0.05%), blaTEM_G101A (0.05%), blaTEM_G253A (0.05%), blaTEM_G299A (0.05%), blaTEM_G452A (0.05%), blaTEM_G477A (0.05%), blaTEM_G50A (0.05%), blaTEM_G925A (0.05%) |
| aabelmtt | blaTEM_A1029T (0.05%), blaTEM_A109T (0.05%), blaTEM_A175T (0.05%), blaTEM_A608T (0.05%), blaTEM_T100A (0.05%), blaTEM_T36A (0.05%), blaTEM_T676A (0.05%) |
| aaberv | baeR_A217V (0.05%), baeR_A36V (0.05%), baeR_V240A (0.05%) |
| aabest | baeS_A138T (0.05%), baeS_A283T (0.05%), baeS_A394T (0.05%), baeS_T213A (0.05%), baeS_T412A (0.05%) |
| aabesv | baeS_A138V (0.05%), baeS_A322V (0.05%), baeS_A63V (0.05%), baeS_V467A (0.05%) |
| aabfgg | fabG_A228G (0.05%), fabG_A8G (0.05%), fabG_G146A (0.05%) |
| aabfgi | fabI_A186G (0.05%), fabI_G79A (0.05%), fabI_G97A (0.05%) |
| aabfis | fabI_A130S (0.05%), fabI_A149S (0.05%), fabI_A52S (0.05%), fabI_S121A (0.05%), fabI_S133A (0.05%), fabI_S139A (0.05%) |
| aabfit | fabI_A208T (0.05%), fabI_A230T (0.05%), fabI_A69T (0.05%), fabI_A76T (0.05%), fabI_T73A (0.05%) |
| aabfiv | fabI_A255V (0.05%), fabI_V81A (0.05%) |
| aabrst | basR_A204T (0.05%), basR_A26T (0.05%), basR_A33T (0.05%), basR_A42T (0.05%), basR_A64T (0.05%), basR_A89T (0.05%), basR_T85A (0.05%) |
| aaccgrrss | 16S_rrsC_A460AGC (0.05%), 16S_rrsC_A71AGC (0.05%), 16S_rrsC_AA1502CG (0.05%), 16S_rrsC_AC79GA (0.05%), 16S_rrsC_GA1018AC (0.05%) |
| aaccsy | cyaA_C661S (0.05%), cyaA_S138C (0.05%), cyaA_S775C (0.05%) |
| aacdey | cyaA_D837E (0.05%), cyaA_D87E (0.05%), cyaA_E317D (0.05%), cyaA_E362D (0.05%), cyaA_E638D (0.05%), cyaA_E778D (0.05%) |
| aacdgy | cyaA_D54G (0.05%), cyaA_G171D (0.05%) |
| aacdir | cirA_A606D (0.05%), cirA_D121A (0.05%) |
| aacegy | cyaA_E76G (0.05%), cyaA_G359E (0.05%) |
| aacepr | parC_A402E (0.05%), parC_A533E (0.05%), parC_A639E (0.05%), parC_A687E (0.05%), parC_E441A (0.05%), parC_E84A (0.11%), parE_A224C (0.05%) |
| aacf | aafC (0.49%), afaC (4.58%) |
| aacfly | cyaA_F319L (0.05%), cyaA_F31L (0.05%), cyaA_F566L (0.05%), cyaA_L63F (0.05%) |
| aacfyy | cyaA_F297Y (0.05%), cyaA_Y259F (0.05%), cyaA_Y453F (0.05%), cyaA_Y508F (0.05%), cyaA_Y64F (0.05%) |
| aacgmp | ampC_A134G (0.05%), ampC_A163G (0.05%), ampC_A231G (0.05%), ampC_A65G (0.05%), ampC_G100A (0.05%), ampC_G167A (0.05%), ampC_G214A (0.05%), ampC_G26A (0.05%), ampC_G36A (0.05%), ampC_G52A (0.05%), ampC_G85A (0.05%), ampC_G87A (0.05%) |
| aacgpr | parC_A471G (0.05%), parC_G449A (0.05%), parC_G473A (0.05%) |
| aacgsy | cyaA_G222S (0.05%), cyaA_G754S (0.05%), cyaA_S127G (0.05%), cyaA_S247G (0.05%) |
| aachqy | cyaA_H726Q (0.05%), cyaA_Q671H (0.05%), cyaA_Q750H (0.05%) |
| aachry | cyaA_H210R (0.05%), cyaA_H838R (0.05%), cyaA_R279H (0.05%), cyaA_R308H (0.05%), cyaA_R506H (0.05%), cyaA_R680H (0.05%) |
| aacimy | cyaA_I821M (0.05%), cyaA_M616I (0.05%) |
| aacirs | cirA_A377S (0.05%), cirA_A420S (0.05%), cirA_A631S (0.05%), cirA_S110A (0.05%) |
| aacirt | cirA_A398T (0.05%), cirA_A438T (0.05%), cirA_A619T (0.05%), cirA_T190A (0.05%), cirA_T316A (0.05%), cirA_T389A (0.05%) |
| aacirv | cirA_A203V (0.05%), cirA_A20V (0.05%), cirA_A404V (0.05%), cirA_A496V (0.05%), cirA_V299A (0.05%), cirA_V408A (0.05%), cirA_V557A (0.05%) |
| aacivy | cyaA_I15V (0.05%), cyaA_I514V (0.05%), cyaA_V591I (0.05%), cyaA_V594I (0.05%), cyaA_V695I (0.05%), cyaA_V98I (0.05%) |
| aackny | cyaA_K813N (0.05%), cyaA_N753K (0.05%) |
| aackqy | cyaA_K59Q (0.05%), cyaA_Q569K (0.05%) |
| aacksy | cyaA_K59S (0.05%), cyaA_S356K (0.05%) |
| aacmpt | ampC_A205T (0.05%), ampC_T-32A (0.32%), ampC_T116A (0.05%), ampC_T208A (0.05%), ampC_T217A (0.05%) |
| aacnqy | cyaA_N586Q (0.05%), cyaA_N753Q (0.05%), cyaA_Q750N (0.05%) |
| aacnsy | cyaA_N142S (0.05%), cyaA_N201S (0.05%), cyaA_N56S (0.05%), cyaA_S127N (0.05%), cyaA_S478N (0.05%) |
| aacprs | parC_A141S (0.05%), parC_A256S (0.05%), parC_A272S (0.05%), parC_A527S (0.05%), parC_A533S (0.05%), parC_A613S (0.05%), parC_S129A (0.05%), parC_S589A (0.05%), parC_S676A (0.05%) |
| aacprt | parC_A108T (0.22%), parC_A194T (0.05%), parC_A56T (0.75%), parC_T718A (0.05%) |
| aacprv | parC_A108V (0.16%), parC_A141V (0.05%), parC_A192V (0.05%), parC_A264V (0.05%), parC_A533V (0.05%), parC_A620V (0.05%), parC_A649V (0.05%), parC_A745V (0.05%), parC_A90V (0.05%), parC_V352A (0.05%), parC_V544A (0.05%), parC_V691A (0.05%) |
| aacpsy | cyaA_P29S (0.05%), cyaA_P438S (0.05%), cyaA_P822S (0.05%), cyaA_P833S (0.05%), cyaA_P88S (0.05%), cyaA_S503P (0.05%) |
| aacrrs | acrR_A124S (0.05%), acrR_S99A (0.05%) |
| aacrrt | acrR_A124T (0.05%), acrR_A196T (0.05%), acrR_A212T (0.05%), acrR_T144A (0.05%), acrR_T213A (0.05%) |
| aacst | 23S_AA1504CT (0.05%), 23S_TA1219AC (0.05%) |
| aacsty | cyaA_S352T (13.10%), cyaA_S462T (0.05%), cyaA_S763T (0.05%), cyaA_T100S (0.05%), cyaA_T217S (0.05%) |
| aadfns | nfsA_A93D (0.05%), nfsA_D214A (0.05%) |
| aadgry | gyrA_A699D (0.05%), gyrA_D483A (0.05%) |
| aaeepr | parE_A243E (0.05%), parE_E210A (0.05%), parE_E545A (0.05%) |

### AMRFinderPlus `scope` majority (from amr_all.tsv)

- `core` (mostly intrinsic/chromosomal): **5,895** genes
- `plus` (acquired/mobile): **248** genes

Top `core` genes (intrinsic — do NOT waste chips on these):

| Gene | Genomes | Prevalence % |
|---|---|---|
| sul2 | 891 | 48.03 |
| aph(3'')-Ib | 871 | 46.95 |
| aph(6)-Id | 857 | 46.2 |
| gyrA_S83L | 796 | 42.91 |
| blaTEM-1 | 795 | 42.86 |
| parC_S80I | 673 | 36.28 |
| gyrA_D87N | 664 | 35.8 |
| tet(A) | 641 | 34.56 |
| mrx(A) | 636 | 34.29 |
| mph(A) | 628 | 33.85 |
| qacEdelta1 | 611 | 32.94 |
| blaCTX-M-15 | 608 | 32.78 |
| sul1 | 599 | 32.29 |
| tet(B) | 499 | 26.9 |
| dfrA17 | 391 | 21.08 |

### Clinical marker cross-check (AMR)

| Marker class | Observed in data (top hits) | Note |
|---|---|---|
| ESBL — CTX-M | blaCTX-M-15 (32.78%), blaCTX-M-27 (2.26%), blaCTX-M-55 (1.24%), blaCTX-M (0.92%), blaCTX-M-14 (0.49%), blaCTX-M-3 (0.11%) | the dominant ESBL family |
| ESBL — SHV | blaSHV-12 (0.27%), blaSHV-11 (0.22%), blaSHV-1 (0.11%) | SHV-1 is intrinsic; check which variants are ESBL |
| ESBL/intrinsic — TEM | blaTEM-1 (42.86%), blaTEMp_C32T (6.63%), blaTEM (4.64%), blaTEMp_G162T (2.48%), blaTEM-190 (1.56%), blaTEM-57 (1.08%) | TEM-1 intrinsic; separate promoter variants (blaTEMp_*) |
| Intrinsic — blaEC | blaEC (94.77%), blaEC-5 (1.99%) | chromosomal E. coli ampC-type — NOT a chip candidate |
| Intrinsic — chromosomal ampC | ampC_T-32A (0.32%), ampC_A134G (0.05%), ampC_A134NG (0.05%), ampC_A163G (0.05%), ampC_A182AA (0.05%), ampC_A205AN (0.05%) | chromosomal — NOT a chip candidate |
| Carbapenemase — KPC | blaKPC-2 (0.22%), blaKPC (0.05%) |  |
| Carbapenemase — NDM | blaNDM-5 (11.11%), blaNDM (0.59%), blaNDM-1 (0.11%), blaNDM-19 (0.05%) |  |
| Carbapenemase — OXA-48-like | blaOXA-1 (16.28%), blaOXA (1.35%), blaOXA-181 (0.43%), blaOXA-10 (0.22%), blaOXA-9 (0.11%), blaOXA-1181 (0.05%) | check alleles: OXA-48/181/232/244 are carbapenemases, OXA-1 is not |
| Carbapenemase — VIM | — ABSENT from data — |  |
| Carbapenemase — IMP | — ABSENT from data — |  |
| AmpC — acquired | blaCMY-2 (3.45%), blaCMY-42 (0.43%), blaCMY (0.32%), blaDHA-1 (0.27%), blaACT (0.16%), blaACT-90 (0.11%) | acquired AmpC — separate from chromosomal |
| Colistin — mcr | mcr-1.1 (0.11%), mcr-9.1 (0.11%), mcr-1 (0.05%), mcr-10.1 (0.05%) |  |
| Quinolone — qnr | qnrS1 (8.25%), qnrB1 (0.54%), qnrS (0.43%), qnrB19 (0.38%), qnrB4 (0.27%), qnrE (0.22%) |  |
| Quinolone — aac(6')-Ib-cr | — ABSENT from data — | letters-only form of aac(6')-Ib-cr |
| Quinolone resistance — point mutations | gyrA_S83L (42.91%), parC_S80I (36.28%), gyrA_D87N (35.80%), parE_S458A (16.44%), parC_E84G (7.92%), parE_I529L (6.68%) | gene_type=POINT; letters form of gyrA_S83L is 'gyra' |
| Aminoglycoside — AAC | aac(3)-IId (18.38%), aac(6')-Ib-cr5 (16.06%), aac(3)-IIe (8.14%), aac(3)-VIa (1.13%), aac(3)-IVa (0.27%), aac(3)-IIg (0.11%) | aac(3)/aac(6') families |
| Aminoglycoside — 16S methyltransferases | rmtB1 (3.29%), rmtB (0.81%) | pan-aminoglycoside resistance — always newsworthy |
| Aminoglycoside — ANT/APH/AAD | aph(3'')-Ib (46.95%), aph(6)-Id (46.20%), aadA5 (18.33%), aadA1 (17.25%), aadA2 (10.62%), aph(3')-Ia (3.77%) |  |
| Tetracycline — efflux/ribosomal | tet(A) (34.56%), tet(B) (26.90%), tet(D) (0.92%), tet(C) (0.70%), tet(G) (0.22%), tet(M) (0.16%) | tet(A)-(E) acquired; watch for environmental tet genes |
| Sulfonamide — sul | sul2 (48.03%), sul1 (32.29%), sul3 (2.70%) |  |
| Trimethoprim — dfr | dfrA17 (21.08%), dfrA14 (12.24%), dfrA1 (11.21%), dfrA12 (8.30%), dfrA8 (3.07%), dfrA7 (2.91%) |  |
| Phenicol — cat/floR/cml | catB3 (15.90%), catA1 (8.84%), catA2 (2.59%), cmlA1 (2.53%), floR (1.73%), cmlA5 (0.27%) |  |
| Fosfomycin — fos | fosA (0.54%), fosA3 (0.27%), fosA7.5 (0.22%), fosA4 (0.05%) | fosA is intrinsic in E. coli — flag acquired variants |
| Macrolide — mph/ere/erm/msr | mph(A) (33.85%), erm(B) (5.07%), ere(A) (0.22%), mph(B) (0.11%), erm(42) (0.05%), mef(B) (0.05%) |  |
| Rifampicin — arr | arr (0.22%), arr-2 (0.22%), arr-3 (0.16%) |  |
| Nitroimidazole — nim | — ABSENT from data — |  |

---
## VFDB — 541 unique genes

Approx. genome universe (max genomes per gene): 1,791

### Prevalence distribution

| Prevalence band | Genes |
|---|---|
| ≥ 95%  (universal — chip-bloat risk) | 24 |
| 90–95% | 4 |
| 50–90%  (common) | 34 |
| 10–50%  (discriminative) | 70 |
| 1–10%  (discriminative) | 104 |
| 0.1–1%  (rare but real) | 272 |
| < 0.1%  (singletons/oddballs) | 33 |
| 0%  (freq row but no genomes) | 0 |

### Breakdown by vfc class

| Vfc class | Genes | Max prevalence % | Top gene |
|---|---|---|---|
| Nutritional/Metabolic factor | 52 | 98.07 | entA |
| Adherence | 103 | 97.91 | csgC |
| Effector delivery system | 250 | 83.43 | gspM |
| Invasion | 19 | 97.8 | ompA |
| Exotoxin | 43 | 15.03 | east1 |
| Immune modulation | 17 | 22.19 | galF |
| Regulation | 13 | 98.62 | rpoS |
| Others | 6 | 5.12 | aap |
| Biofilm | 10 | 1.05 | mrkA |
| Motility | 21 | 0.28 | flgH |
| Exoenzyme | 4 | 1.16 | sigA |
| Antimicrobial activity/Competitive advantage | 3 | 0.17 | acrA |

### Breakdown by vf category

| Vf category | Genes | Max prevalence % | Top gene |
|---|---|---|---|
| Enterobactin | 14 | 98.07 | entA |
| T2SS | 11 | 83.43 | gspM |
| T6SS | 22 | 60.13 | hcp1/tssD1 |
| Curli fibers | 7 | 97.91 | csgC |
| Type 1 fimbriae | 12 | 78.8 | fimH |
| ECP | 6 | 91.02 | yagZ/ecpA |
| TTSS secreted effectors | 53 | 80.95 | espL1 |
| Yersiniabactin | 10 | 43.56 | ybtX |
| Chu | 8 | 33.81 | chuS |
| K1 capsule | 13 | 28.36 | kpsU |
| Ibes | 2 | 96.7 | ibeC |
| Aerobactin | 5 | 34.42 | iucB |
| Adhesive fimbriae | 4 | 37.89 | cfaC |
| P fimbriae | 12 | 19.38 | papX |
| Capsule | 7 | 22.19 | galF |
| RpoS | 1 | 98.62 | rpoS |
| OmpA | 1 | 97.8 | ompA |
| FdeC | 1 | 86.23 | fdeC |
| AslA | 1 | 64.26 | aslA |
| Colibactin | 18 | 3.74 | clbS |
| Salmochelin siderophore | 5 | 9.91 | iroE |
| Ybt | 1 | 43.17 | ybtP |
| TTSS | 33 | 1.43 | escF |
| Alpha-Hemolysin/HlyA | 4 | 8.87 | hlyC |
| Shu | 6 | 15.91 | shuV |

### Possible alias / sibling groups (NORMALISATION candidates)

**Same-stem families** (expected allele variation — pick which alleles deserve chips, e.g. `blaCTX-M-15/14/27`):

| Stem | Distinct gene names |
|---|---|
| stm | STM0266, STM0267, STM0268, STM0269, STM0270, STM0271, STM0272, STM0273, STM0274, STM0275, STM0276, STM0278, STM0279, STM0282, STM0283, STM0284, STM0285, STM0286, STM0287, STM0290 |
| nleg | nleG-1, nleG-3, nleG2-4, nleG5-1, nleG6-1, nleG6-2, nleG6-3, nleG7, nleG8-2 |
| kprs | KP1_RS17220, KP1_RS17225, KP1_RS17230, KP1_RS17240, KP1_RS17280, KP1_RS17305, KP1_RS17355 |
| espx | espX1, espX2, espX4, espX5, espX6 |
| espy | espY1, espY2, espY3, espY4, espY5 |
| espl | espL1, espL2, espL4 |
| hcptssd | hcp/tssD, hcp1/tssD1, hcp2/tssD2 |
| espr | espR1, espR3, espR4 |
| stxa | stx1A, stx2A, stxA |
| nleb | nleB1, nleB2, nleB2-2 |
| tssb | tssB, tssB1 |
| tssc | tssC, tssC1 |
| tssl | tssL, tssL1 |
| irp | irp1, irp2 |
| cesd | cesD, cesD2 |
| drae | draE, draE2 |
| stxb | stx1B, stx2B |
| nleh | nleH1, nleH2 |
| espm | espM1, espM2 |
| espo | espO1-1, espO1-2 |
| pipb | pipB, pipB2 |
| sopd | sopD, sopD2 |
| ssek | sseK1, sseK2 |
| ssph | sspH1, sspH2 |

**Anagram collisions** (same letters, different order — classic VFDB alias typos like `csgG` vs `cgsG`; these SHOULD be normalised before becoming chips):

| Group | Gene → prevalence % |
|---|---|
| aacf | aafC (0.50%), cfaA (33.81%) |
| aap | aap (5.12%), paa (0.66%) |
| acss | ssaC (0.17%), sscA (0.17%) |
| aess | ssaE (0.17%), sseA (0.17%) |
| aest | east1 (15.03%), steA (0.17%) |
| apss | spaS (0.17%), ssaP (0.17%) |
| arss | ssaR (0.22%), ssrA (0.17%) |
| asst | ssaT (0.17%), tssA (59.25%) |
| befp | bfpE (0.22%), fepB (97.69%) |
| cdes | cesD (1.32%), cesD2 (1.32%), escD (1.32%) |
| cdgs | cgsD (96.04%), csgD (0.22%) |
| cdhpsst | hcp/tssD (0.22%), hcp1/tssD1 (60.13%), hcp2/tssD2 (50.50%), tssD1/hcp1 (0.22%) |
| cefs | cesF (0.66%), escF (1.43%) |
| cegs | cgsE (97.08%), csgE (0.17%), escG (1.21%) |
| cels | cesL (1.38%), escL (1.05%) |
| ceps | escP (0.88%), espC (0.11%) |
| cess | escS (1.32%), sseC (0.17%) |
| cest | cesT (1.27%), escT (1.10%), stcE (0.11%), steC (0.17%) |
| cfgs | cgsF (96.97%), csgF (0.17%) |
| cggs | cgsG (97.63%), csgG (0.17%) |
| deps | espD (0.72%), sepD (1.32%) |
| egps | espG (1.10%), gspE (74.06%) |
| ekps | espK (0.66%), kpsE (28.08%) |
| elps | espL1 (80.95%), espL2 (0.55%), espL4 (39.04%), sepL (1.27%) |
| eops | espO1-1 (0.17%), espO1-2 (0.28%), sopE2 (0.17%) |
| ggirsstv | tssI/vgrG1 (0.06%), vgrG/tssI (47.74%) |

### Call quality (lowest identity per gene, from raw TSV)

| Gene | Min identity % |
|---|---|
| east1 | 80.0 |
| galF | 80.0 |
| etpB | 80.0 |
| cheZ | 80.0 |
| motB | 80.0 |
| espJ | 80.0 |
| tae4 | 80.0 |
| gtrB | 80.0 |
| flgI | 80.0 |
| fliH | 80.0 |
*3,758,231 raw rows scanned.*

### Clinical marker cross-check (VFDB)

| Marker class | Observed in data (top hits) | Note |
|---|---|---|
| STEC/EHEC — Shiga toxin | stx2A (1.10%), stxA (1.05%), stx1B (0.99%), stx2B (0.77%), stx1A (0.06%) | stx1/stx2 + subtypes |
| STEC/EHEC — LEE (eae/tir/esp) | espL1 (80.95%), espX4 (75.94%), espX5 (75.39%), espX1 (72.25%), espL4 (39.04%), espR1 (16.85%) | esp includes non-LEE espX/espL effectors — verify |
| STEC/EHEC — ehxA (EHEC-hly) | hlyD (8.37%) |  |
| STEC/EHEC — tccP | — ABSENT from data — |  |
| EPEC — bundle-forming pilus | bfpC (0.28%), bfpF (0.28%), bfpI (0.28%), bfpJ (0.28%), bfpK (0.28%), bfpL (0.28%) | typical EPEC marker |
| ETEC — heat-labile (LT) | eltA (0.28%), eltB (0.28%) |  |
| ETEC — heat-stable (ST) | estIa (0.55%) |  |
| ETEC — eatA | — ABSENT from data — |  |
| EAEC — aggR regulon | aap (5.12%), aatA (3.80%), aafA (0.55%), aafD (0.55%), aafB (0.50%), aafC (0.50%) |  |
| EAEC — AAI (aai) | — ABSENT from data — |  |
| EAEC — pic/pet | pic (4.02%), pet (0.61%) |  |
| ExPEC — P fimbriae | papX (19.38%), papB (17.46%), papI (17.40%), papF (10.35%), papD (10.24%), papJ (10.24%) |  |
| ExPEC — S/F1C fimbriae | sfaX (1.65%), sfaC (1.54%), sfaE (1.49%), sfaY (1.32%), focG (1.21%), sfaD (1.10%) |  |
| ExPEC — Afa/Dr fimbriae | draP (4.85%), draA (4.74%), draD (4.68%), draB (4.63%), draC (4.41%), draE2 (1.21%) |  |
| ExPEC — aerobactin | iucB (34.42%), iucA (34.36%), iutA (34.31%), iucD (34.09%), iucC (33.54%) |  |
| ExPEC — yersiniabactin | ybtX (43.56%), ybtA (43.45%), ybtT (43.39%), ybtU (43.39%), ybtQ (43.34%), ybtE (43.23%) |  |
| ExPEC — salmochelin | iroE (9.91%), iroD (9.64%), iroB (8.54%), iroC (8.26%), iroN (8.15%) |  |
| ExPEC — group 2 capsule | kpsS (28.25%), kpsE (28.08%), kpsM (26.27%), neuC (3.30%), neuA (3.25%), neuB (3.25%) |  |
| ExPEC — alpha-haemolysin | hlyC (8.87%), hlyA (8.59%), hlyD (8.37%) |  |
| ExPEC — CNF1 / Sat / Vat | sat (14.37%), vat (5.23%), cnf1 (4.35%) |  |
| ExPEC — traT / ompT | — ABSENT from data — |  |
| NMEC — ibe invasion | ibeC (96.70%), ibeB (96.15%) |  |
| UPEC/other — type 1 fimbriae | fimH (78.80%), fimG (76.32%), fimF (76.16%), fimI (73.62%), fimC (73.40%), fimE (73.24%) | fimH is near-universal — chip-bloat risk |
| Adherence — curli | csgC (97.91%), csgA (97.85%), cgsG (97.63%), csgB (97.25%), cgsE (97.08%), cgsF (96.97%) | near-universal — chip-bloat risk; cgs* = csg* alias spelling in VFDB |
| Siderophore — enterobactin | entA (98.07%), entS (97.80%), entB (97.74%), entC (97.58%), entE (96.81%), entF (96.04%) | near-universal — chip-bloat risk |
| T3SS effectors — nle family | nleB2 (0.77%), nleF (0.77%), nleH2 (0.77%), nleG8-2 (0.66%), nleH1 (0.66%), nleB1 (0.55%) |  |
| AstA (EAST-1) | — ABSENT from data — |  |

---
## PLASMID — 81 unique genes

Approx. genome universe (max genomes per gene): 993

### Prevalence distribution

| Prevalence band | Genes |
|---|---|
| ≥ 95%  (universal — chip-bloat risk) | 0 |
| 90–95% | 0 |
| 50–90%  (common) | 1 |
| 10–50%  (discriminative) | 10 |
| 1–10%  (discriminative) | 26 |
| 0.1–1%  (rare but real) | 33 |
| < 0.1%  (singletons/oddballs) | 11 |
| 0%  (freq row but no genomes) | 0 |

### Possible alias / sibling groups (NORMALISATION candidates)

**Same-stem families** (expected allele variation — pick which alleles deserve chips, e.g. `blaCTX-M-15/14/27`):

| Stem | Distinct gene names |
|---|---|
| incx | IncX10_1, IncX1_1, IncX1_4, IncX2_1, IncX3_1, IncX4_1, IncX4_2, IncX9_1 |
| incbokz | IncB/O/K/Z_1, IncB/O/K/Z_2, IncB/O/K/Z_3, IncB/O/K/Z_4 |
| incn | IncN2_1, IncN4_1, IncN_1 |
| col | Col156_1, Col8282_1 |
| inchia | IncHI1A_1, IncHI2A_1 |
| incac | IncA/C2_1, IncA/C_1 |

### Clinical marker cross-check (PLASMID)

| Marker class | Observed in data (top hits) | Note |
|---|---|---|
| Carbapenemase-associated vectors | IncFII(pRSB107)_1_pRSB107 (13.80%), IncFII_1 (12.19%), IncFII(pAMA1167-NDM-5)_1_pAMA1167-NDM-5 (3.94%), IncFII(pCoo)_1_pCoo (3.11%), IncFII(29)_1_pUTI89 (2.75%), IncFII(pHN7A8)_1_pHN7A8 (2.03%) | IncX3 = blaNDM/blaOXA vector; check which ARGs co-occur |
| Colistin-resistance (mcr) vectors | IncHI2_1 (1.85%), IncHI2A_1 (1.79%), IncHI1A_1 (0.90%), IncHI1B(R27)_1_R27 (0.78%), IncHI1B(CIT)_1_pNDM-CIT (0.36%), IncP1_3 (0.06%) | IncI2/IncHI2/IncX4 commonly carry mcr |
| ESBL-associated F-complex | IncFIB(AP001918)_1 (59.32%), IncFIA_1 (35.90%), IncFII(pRSB107)_1_pRSB107 (13.80%), IncFIC(FII)_1 (12.43%), IncFII_1 (12.19%), IncB/O/K/Z_2 (4.54%) | IncFIA/FIB/FII + IncB/O/K/Z carry blaCTX-M |
| Broad-host-range vectors | IncN4_1 (2.03%), IncHI2_1 (1.85%), IncHI2A_1 (1.79%), IncHI1A_1 (0.90%), IncHI1B(R27)_1_R27 (0.78%), IncN_1 (0.66%) | IncP/N/A-C/H/U — promiscuous, AMR dissemination |
| Virulence-associated | Col(BS512)_1 (15.41%) | ColV/pKpQIL-like = avian/ExPEC virulence plasmids |
| ColE-type | — ABSENT from data — | small mobilisable colicin plasmids |

---
## Current HEADLINE_GENES audit (generate_gene_page.py)

- Chips OK: **88** · zero-hit chips: **29** · over-matching chips: **19**

### Over-matching chips (pattern hits >1 gene — may merge distinct alleles into one chip):

| DB | Chip | Genes matched | Status |
|---|---|---|---|
| amr | blaTEM-1 | blaTEM-1 (42.86%), blaTEM-116 (0.05%), blaTEM-169 (0.49%), blaTEM-190 (1.56%) | OK OVER-MATCHES >1 gene |
| amr | blaNDM-1 | blaNDM-1 (0.11%), blaNDM-19 (0.05%) | OK OVER-MATCHES >1 gene |
| amr | qnrS1 | qnrS1 (8.25%), qnrS13 (0.05%) | OK OVER-MATCHES >1 gene |
| amr | qnrB1 | qnrB1 (0.54%), qnrB19 (0.38%) | OK OVER-MATCHES >1 gene |
| amr | aac(6')-Ib-cr | aac(6')-Ib-cr (0.05%), aac(6')-Ib-cr5 (16.06%) | OK OVER-MATCHES >1 gene |
| amr | rmtB | rmtB (0.81%), rmtB1 (3.29%) | OK OVER-MATCHES >1 gene |
| amr | aadA2 | aadA2 (10.62%), aadA21 (0.05%) | OK OVER-MATCHES >1 gene |
| amr | dfrA1 | dfrA1 (11.21%), dfrA12 (8.30%), dfrA14 (12.24%), dfrA15 (0.27%), dfrA16 (0.11%), dfrA17 (21.08%), dfrA19 (0.05%) | OK OVER-MATCHES >1 gene |
| amr | floR | floR (1.73%), floR2 (0.22%) | OK OVER-MATCHES >1 gene |
| vfdb | nleB | nleB1 (0.55%), nleB2 (0.77%), nleB2-2 (0.17%) | OK OVER-MATCHES >1 gene |
| plasmid | IncFIA | IncFIA(HI1)_1_HI1 (3.11%), IncFIA_1 (35.90%) | OK OVER-MATCHES >1 gene |
| plasmid | IncFIB | IncFIB(AP001918)_1 (59.32%), IncFIB(H89-PhagePlasmid)_1 (4.00%), IncFIB(K)(pCAV1099-114)_1 (0.06%), IncFIB(K)_1_Kpn3 (3.70%), IncFIB(Mar)_1_pNDM-Mar (0.60%), IncFIB(pB171)_1_pB171 (3.17%), IncFIB(pECLA)_1_pECLA (0.12%), IncFIB(pKPHS1)_1_pKPHS1 (0.24%) | OK OVER-MATCHES >1 gene |
| plasmid | IncFII | IncFII(29)_1_pUTI89 (2.75%), IncFII(S)_1 (0.06%), IncFII(SARC14)_1_SARC14 (0.06%), IncFII(p14)_1_p14 (0.12%), IncFII(pAMA1167-NDM-5)_1_pAMA1167-NDM-5 (3.94%), IncFII(pCRY)_1_pCRY (0.12%), IncFII(pCoo)_1_pCoo (3.11%), IncFII(pECLA)_1_pECLA (0.12%), IncFII(pEH01)_1 (0.54%), IncFII(pHN7A8)_1_pHN7A8 (2.03%), IncFII(pRSB107)_1_pRSB107 (13.80%), IncFII(pSE11)_1_pSE11 (1.08%), IncFII_1 (12.19%), IncFII_1_pSFO (0.66%) | OK OVER-MATCHES >1 gene |
| plasmid | IncX1 | IncX10_1 (0.78%), IncX1_1 (5.14%), IncX1_4 (0.54%) | OK OVER-MATCHES >1 gene |
| plasmid | IncX4 | IncX4_1 (1.25%), IncX4_2 (0.60%) | OK OVER-MATCHES >1 gene |
| plasmid | IncI2 | IncI2_1 (0.60%), IncI2_1_Delta (1.67%) | OK OVER-MATCHES >1 gene |
| plasmid | IncN | IncN2_1 (0.24%), IncN4_1 (2.03%), IncN_1 (0.66%) | OK OVER-MATCHES >1 gene |
| plasmid | IncA/C | IncA/C2_1 (0.60%), IncA/C_1 (0.12%) | OK OVER-MATCHES >1 gene |
| plasmid | IncB/O/K/Z | IncB/O/K/Z_1 (0.96%), IncB/O/K/Z_2 (4.54%), IncB/O/K/Z_3 (0.36%), IncB/O/K/Z_4 (1.67%) | OK OVER-MATCHES >1 gene |

### Zero-hit chips (wasted chips — fix the pattern or drop):

| DB | Chip | Status | Nearest gene in data |
|---|---|---|---|
| amr | blaKPC-3 | ZERO HITS | nearest: blaKPC-2, blaKPC |
| amr | blaNDM-7 | ZERO HITS | nearest: blaNDM-5, blaNDM, blaNDM-1, blaNDM-19 |
| amr | blaOXA-232 | ZERO HITS | nearest: blaOXA-1, blaOXA, blaOXA-181, blaOXA-10 |
| amr | blaVIM-1 | ZERO HITS | no gene with this stem in data |
| amr | blaIMP-1 | ZERO HITS | no gene with this stem in data |
| amr | mcr-3 | ZERO HITS | nearest: mcr-1.1, mcr-9.1, mcr-1, mcr-10.1 |
| amr | mcr-5 | ZERO HITS | nearest: mcr-1.1, mcr-9.1, mcr-1, mcr-10.1 |
| amr | mcr-9 | ZERO HITS | nearest: mcr-1.1, mcr-9.1, mcr-1, mcr-10.1 |
| amr | aac(3)-IIa | ZERO HITS | no gene with this stem in data |
| amr | armA | ZERO HITS | no gene with this stem in data |
| vfdb | stx1 | ZERO HITS | no gene with this stem in data |
| vfdb | stx2 | ZERO HITS | no gene with this stem in data |
| vfdb | ehxA | ZERO HITS | no gene with this stem in data |
| vfdb | tccP | ZERO HITS | no gene with this stem in data |
| vfdb | estA (ST) | ZERO HITS | no gene with this stem in data |
| vfdb | aggR | ZERO HITS | no gene with this stem in data |
| vfdb | aaiC | ZERO HITS | no gene with this stem in data |
| vfdb | fyuA | ZERO HITS | no gene with this stem in data |
| vfdb | ompT | ZERO HITS | no gene with this stem in data |
| vfdb | traT | ZERO HITS | no gene with this stem in data |
| vfdb | ibeA | ZERO HITS | no gene with this stem in data |
| vfdb | espF | ZERO HITS | no gene with this stem in data |
| vfdb | nleA | ZERO HITS | no gene with this stem in data |
| plasmid | IncN3 | ZERO HITS | nearest: IncN4_1, IncN_1, IncN2_1 |
| plasmid | IncH | ZERO HITS | no gene with this stem in data |
| plasmid | ColE1 | ZERO HITS | no gene with this stem in data |
| plasmid | ColE7 | ZERO HITS | no gene with this stem in data |
| plasmid | ColE9 | ZERO HITS | no gene with this stem in data |
| plasmid | pUTI89 | ZERO HITS | no gene with this stem in data |

---
## Curation heuristics used here

1. **Chips should be discriminative**: 0.1–50% prevalence is the sweet spot; ≥95% universals (curli, enterobactin, ompA, rpoS, blaEC, mdtM) belong in the searchable table, not the chips.
2. **AMR**: exclude `gene_type=STRESS` from chips; keep acquired ARGs (ESBL/carbapenemase/mcr/16S-methyltransferase families) and key point mutations (gyrA_S83L, parC_S80I).
3. **VFDB**: chips = pathotype markers (STEC/ETEC/EAEC/EPEC/ExPEC/NMEC lists above), not 'housekeeping virulence'.
4. **Normalise aliases first**: cgs*→csg* (curli), merge promoter variants under their parent gene with a suffix, and make sure each chip pattern matches exactly the intended gene(s).
5. Sort `gene_curation_worksheet.tsv` by the `flags` column to build the final chip list.
