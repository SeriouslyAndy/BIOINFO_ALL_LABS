<!--
@author: SeriouslyAndy(JavaKet)
@date: 27-11-2026
-->

# Lab 8 - PWM genome scanner

## Exercise 1

Build a position weight matrix (PWM) from a set of example motifs of the same length W, then
slide a window of W bases over a genome one base at a time and score every window with it.

For each position j and base b:

```text
Count(b, j) = how many motifs have b at j (1e-6 instead of 0, so the logarithm exists)
Freq(b, j)  = Count(b, j) / N
Score(b, j) = ln(Freq(b, j) / 0.25)
```

A window scores the sum of `Score(base, j)` over its positions.

```bash
pip install -r requirements.txt
python scan_motifs.py
python scan_motifs.py my_genome.fasta --threshold 6
python scan_motifs.py --motifs GGTAAG GGTGAG AGTAAG
python scan_motifs.py --random
python scan_motifs.py --show
```

The script prints the three matrices, the A, C, G and T counts of the target, the 20 best windows
and the hits. A hit is a run of neighbouring windows that score at least the threshold (4 by
default). The chart, `motif_scan.png`, shows the score signal with the threshold and the hits
over a coloured DNA track. Below it, a logo of the motif set sits next to the background of the
target. With `--show`, the window's toolbar zooms and pans along the genome.

| File | What it holds |
|---|---|
| `pwm.py` | The matrices, the scan, the hits and FASTA reading |
| `scan_motifs.py` | Exercise 1, on the command line, and the chart |
