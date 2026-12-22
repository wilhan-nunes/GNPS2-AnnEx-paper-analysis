# Change log, run 2

App code, rules and thresholds: **no changes**. One round: 16 scenarios and one weight search, as approved.

| Entry | Type | Note |
|---|---|---|
| 1 | protocol | Written and approved by the user before running |
| 2 | check | S0 reproduced the app in 578/578 cases |
| 3 | result | Pass: B6c "supported" (rejected: more wrong annotations); A2, A5, B6e candidates |
| 4 | result | Fail: A1, A3, A4, B1c, B1e, B2c, B2e, B3c, B3e, B4c, B4e, B5 |
| 5 | rule gap | Decision rule had no guard on annotation accuracy |
| 6 | addition | After results: m/z penalty check (posthoc.py) |
| 7 | correction | Pilot, run 1 and run 2 scored QTOF lipid queries with the 5 ppm Orbitrap tolerance |
| 8 | cleanup | Simplified one expression in roc() and reran; same function |
