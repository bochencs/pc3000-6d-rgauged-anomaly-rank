# A sharp bulk anomaly bound for ordinary R gauging in six dimensions

Bo Chen · University of Hong Kong · 2026  
PC-003000 · String Universality for consistent quantum gravity effective field theories · `pc3000-6d-rgauged-anomaly-rank` · `bochencs`

For one tensor and ordinary gauged $U(1)_R$, the bulk anomaly equations imply a sharp Sugawara-form budget of **25**. Becker–You models I, III and IV saturate it. The semisimple rank is at most **45**, or **25** for integral heights; add one for the total rank. For $SU(2)^p\times SU(3)^q$, only twelve exponent triples remain as candidates. See [the theorem and proof](THEOREM_AND_PROOF.md) for the precise lattice hypotheses, finiteness argument and comparison with string probes.

## Reproduce

Run from this directory with Python 3.13 and a C++17 compiler. Keep the environment and build products outside the publication directory. The checks run offline after dependency installation.

```sh
set -eu
out=$(mktemp -d)
python3 -m venv "$out/venv"
. "$out/venv/bin/activate"
python3 -m pip install -r requirements.txt
python3 certify_string_univ.py
c++ -std=c++17 -O3 rank_bound.cpp -o "$out/rank_bound"
"$out/rank_bound" > "$out/cpp.rows"
python3 certify_string_univ.py --rows > "$out/python.rows"
cmp "$out/cpp.rows" "$out/python.rows"
shasum -a 256 -c SHA256SUMS
```

The default run rebuilds `results/certificate.json` using exact integers and rationals, with no network or clock inputs. Keep Python assertions enabled. Expect 11 spectrum checks, 195 types, 2,247 character checks and no surviving ranks 46–49. The character test limit is independent of the rank proof.

`--rows` runs only the integer search. Each line gives $K$, semisimple rank and minimum sum of individually floored prices in millionths at dimension $12K-5$. Both implementations print 152 rows followed by `upper bound: 45`. A row passes a relaxation; it does not establish existence of a spectrum.
