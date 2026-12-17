<!--
@author: SeriouslyAndy(JavaKet)
@date: 20-11-2026
-->

# Lab 7 - Needleman-Wunsch alignment

## Exercise 1

Align two DNA sequences with the Needleman-Wunsch algorithm.

```text
S1 = ACCGTGAAGCCAATAC
S2 = AGCGTGCAGCCAATAC
```

```bash
pip install -r requirements.txt
python align.py
python align.py GAATTCAGTTA GGATCGA --match 2 --mismatch -1 --gap -2
python align.py --show
```

Scoring is linear: match +1, mismatch -1 and gap -1 by default. The script prints the score
matrix F with the traceback path marked by `*`, the alignment with `|` under matches and `.`
under mismatches, and its length, identity, mismatches, gaps and score. It also saves F as a heat
map with the path outlined, `alignment.png`.

When moves tie during the traceback, diagonal wins over up and up wins over left. Another tie
break can give a different alignment with the same score.

| File | What it holds |
|---|---|
| `needleman_wunsch.py` | The score matrix, the traceback and the text output |
| `align.py` | Exercise 1, on the command line, and the heat map |
