# Futoshiki Blitz

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/m1651/makefun-futoshiki-blitz/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/m1651/makefun-futoshiki-blitz/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki (inequality Latin-square) solver in pure Python for the make.fun bounty above.

`main.py` reads the sole input file from `MAKEFUN_INPUT_DIR` (else `/input`) and writes the solved grids to `MAKEFUN_OUTPUT_DIR` (else `/output`), with a stdin/stdout fallback for local checks. It uses bitmask domains, singleton and inequality-bound propagation, row/column hidden singles, activity-guided branching, and bounded deterministic restarts.
