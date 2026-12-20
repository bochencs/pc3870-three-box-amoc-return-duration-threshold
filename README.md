# PC-3870: Certified Return-Duration Threshold in a Three-Box Thermohaline Circulation Model

Start with [the paper](output/pdf/PC3870.pdf) or [its source](PROOF.md). The fast return reverses the circulation and the slow return recovers in the specified three-box model. The unique transition occurs between 223.8818119 and 223.8818121 model years at baseline. The result applies to the stated hybrid thermal and freshwater protocol. It gives no safety threshold for the ocean.

## Reproduce the evidence

Run from this directory. The two verification programs require only Python 3 with assertions enabled and a C++17 compiler using IEEE binary64, round to nearest, with gradual underflow. The shell script disables floating-point reassociation and contraction. Leave those options in place.

```sh
python3 portrait.py > portrait.new
sh build.sh > check.new
diff -u portrait.log portrait.new
diff -u check.log check.new
```

The first script checks the exact rational inequalities in the phase portrait. The second constructs the interval enclosures, covers every return duration and verifies signs of four derivatives. It exits with a failure message on the first failed check. The log reports times in thousands of model years. The proof in §§3–6 explains the analytic reduction to these finite checks. Decimal display or proposal details can differ across compilers.

For an optional independent numerical comparison use `python3 audit_lead.py` with NumPy and SciPy. Its DOP853 integrations use physical elapsed time. The separator starts at a single point in the permitted bracket. The comparison and its [recorded output](audit_lead.log) illustrate agreement with the rigorous enclosures.

For typesetting, use `python3 typeset.py` with pdfLaTeX, TikZ, Latin Modern and the packages listed at the top of the script. The figure uses [plot.py](plot.py) and [check.log](check.log). The PDF includes the vector plot. The Markdown copy is a raster crop of its first page.

To verify the original archive before rebuilding, run `shasum -a 256 -c SHA256SUMS`.

## AI trajectory

- Chronological sanitized trace: [trace/session_trace.jsonl](trace/session_trace.jsonl) (109 UTC events across 3 sessions)
- Overview: [AI_TRAJECTORY.md](AI_TRAJECTORY.md)
