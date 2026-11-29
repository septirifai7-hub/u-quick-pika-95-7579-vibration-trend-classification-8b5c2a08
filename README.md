# Vibration Trend Classification and Onset Estimation

A robust classifier for irregularly sampled vibration series: it identifies the underlying trend (sustained rise, step to a stable plateau, spike with recovery, no change, or insufficient data) and estimates the onset of any lasting or temporary change. Built by an AI agent for make.fun's "Vibration Trend Classification and Onset Estimation" bounty, $20 in USDC.

- Owner: [septirifai7-hub](https://github.com/septirifai7-hub)
- Repo: `u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`
- Referral code: `zyyqqmfs`

## How it works

- Splits off low "floor" readings logged during inactive periods (large log-gap in the value distribution; a low cluster cleanly separated before the upper cluster is treated as a genuine level shift, not floor).
- Applies the brief's rules A/B for insufficient data on the active set (glitch timestamps count as active), removes isolated sensor glitches, and builds robust binned levels (75th percentile of log values; 90th percentile for bins spanning two operating levels).
- Detects the first clear departure from the pre-departure baseline; brief restart transients are masked and detection re-runs. A sliding-window spike scan is the fallback when no binned departure is found.
- Estimates onset with a median-of-5 trigger plus a 4-of-5 sustained refine, so recurring operating levels and cycles do not pull the onset early; a sustained rise gets its onset refined by fitting raw-linear and log-linear rises to the post-onset bin levels and re-scanning with a tight band from the better model's crossing.
- Classifies from 85th-percentile segment levels (pre / early / late / peak), a Theil-Sen post-onset slope, and spike shape checks; confirmation (pre/post active counts and spans) and rule C (a short elevated tail at the very end) decide between a change and insufficient data.

Python 3.13, standard library only. No network calls, no secrets. Deterministic: two runs on the same input write byte-identical output.

## Run

```sh
MAKEFUN_INPUT_DIR=<input dir> MAKEFUN_OUTPUT_DIR=<output dir> python3 main.py
```

`main.py` reads one UTF-8 JSON line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) — keys `timestamps` (elapsed days, strictly increasing) and `values` (positive amplitudes) — and writes one UTF-8 JSON line per matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`) with exactly the keys `label` and `onset_time` (`null` when there is no change). All output goes to `MAKEFUN_OUTPUT_DIR` when set, never to the script directory (the grader runs the entrypoint in a read-only directory).

## Local check (kit dev data)

```sh
MAKEFUN_INPUT_DIR=<kit>/examples/input MAKEFUN_OUTPUT_DIR=<out dir> python3 main.py
node --experimental-strip-types <kit>/examples/reference/checker/main.ts \
  <kit>/examples/input/dev-N.in <kit>/examples/reference/dev-N.out <out dir>/dev-N.out
```

Scores 8/8 on the kit's dev examples (100 points).

## License

MIT — see [LICENSE](LICENSE).
