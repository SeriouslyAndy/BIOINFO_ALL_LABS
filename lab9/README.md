<!--
@author: SeriouslyAndy(JavaKet)
@date: 04-12-2026
-->

# Lab 9 - Markov chain log-likelihood

## Exercise 1

Two sequences, one for each model:

```text
S1 = ATCGATTCGATATCATACACGTAT     (M1, the "+" model)
S2 = CTCGACTAGTATGAAGTCCACGCTTG   (M2, the "-" model)
```

For each model, compute the transition matrix, with rows for the base the chain comes from and
columns for the base it goes to:

```text
Tr(XY) = count(XY) / count(X)       for example Tr(AC) = count(AC) / count(A)
```

Then combine the two into one log-likelihood matrix:

```text
LLM = log2(M1 / M2)
```

A cell is 0 when either model never makes that step.

```bash
pip install -r requirements.txt
python scan_markov.py
python scan_markov.py my_genome.fasta --window 20 --threshold 8
python scan_markov.py --plus CGCGGCGC --minus ATTATAAT
python scan_markov.py --show
```

The script prints the dinucleotide counts and the transition matrix of each model, the LLM, and
the scores of the windows of a target, which is the lab 3 genome by default. A window of w bases
holds w - 1 steps and scores the sum of their LLM values. Above 0 it looks more like M1, and below
0 more like M2. Short targets list every window and long ones the 30 best. The chart,
`markov_scan.png`, shows the three matrices as heat maps above the score signal.

| File | What it holds |
|---|---|
| `markov.py` | The models, the LLM, the scan, the hits and FASTA reading |
| `scan_markov.py` | Exercise 1, on the command line, and the chart |
