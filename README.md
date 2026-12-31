# Denominators of Rational Collatz Cycles Near the Largest Minimum

Michael M. Ross  
December 31, 2026

## Manuscript

Open `main.tex` in Overleaf or compile it locally. All proofs and the bibliography are in that file. The project includes `rossmeta.sty` for the first-page metadata. The source also has a fallback for compiling it by itself.

The PDF supplied separately was built with Tectonic 0.17.0. From the project directory run

```sh
tectonic -r 2 main.tex
```

The paper uses the article class, AMS packages, geometry and hyperref. No plots, external data or Python runs are needed for compilation.

## Guide to the paper

- Read Section 2 first. Sections 3, 4 and 5 then stand independently for arbitrary D. Section 4 assumes least period L and proves the two integer-cycle bounds in Theorem 2.
- Sections 6 through 12 assume coprime L and S. The comparison in Section 6 leads to the uniform bound in Section 7, the translation arguments in Sections 8 and 9 and the countable-limit theorem in Section 10.
- Section 11 gives a separate rate for powers of two. Section 12 uses the congruence at the start of Section 11 to study the frequency of cancellation at 5.
- Section 13 covers repeated slopes, first for fixed D and then for a growing number of copies. Section 14 gives the computations and explains why even one exceptional placement remains an open problem.

Conjecture 1 concerns all coprime totals and a sublinear number of deficient prefixes.

## Running the checks

Use Python 3.10 or later, with assertions enabled. The reference runs used Python 3.14.3, SymPy 1.14.0 and gmpy2 2.3.0. SymPy is needed for the determinant checks. The powers-of-two sweep uses gmpy2 when available and otherwise uses Python integers.

```sh
python -m pip install -r requirements.txt
python run_checks.py
```

The runner prints each program's output and compares it with its file in `results/`. It stops on a failed assertion or program error. A difference in printed output is reported separately so that rounding, formatting or random sample differences can be inspected. The runner leaves the reference logs intact.

### Individual programs

The commands below assume the current directory is `checks/`. Each row identifies its matching reference log.

| Paper | Command | Reference log | What is checked |
| --- | --- | --- | --- |
| §§2–4, 14 | `python check_collatz_denominators.py 13` | `minima.log` | The two largest minima, rotations, single-deficiency congruences and finite margins |
| §§4, 12, 14 | `python check_collatz_refinements.py five_adic_witnesses.csv` | `refinements.log` | Continued fractions, the 53-point grid, count inequalities, local roots and all 74 witness rows |
| §§6, 11, 13 | `python check_collatz_determinant.py` | `determinant.log` | Rotation norms, the simultaneous approximation obstruction and the polynomial common factors |
| §§6–8 | `python check_collatz_logarithmic.py --limit 12` | `logbound.log` | Comparisons with and without a crossing at the end of the rank interval |
| §§8, 14 | `python check_exceptional_translations.py` | `exception.log` | Small reduced slopes, admissible translations and the five prescribed patterns |
| §9 | `python check_single_placement.py` | `single.log` | Signed lifts, block coefficients and monomial elimination |
| §§11–12, 14 | `python check_dyadic_collatz.py --all 2000 --critical 32768` | `dyadic.log` | All coprime pairs in the slope range through 2,000 and the nearest totals through 32,768 |

For a short first run use 10 in place of 13 for the minima and `--all 200 --critical 1000` for the powers-of-two family. Word enumeration grows exponentially with the length.

## Reading the results

The numerator and gcd checks use integer or exact rational arithmetic. The continued fractions use integer enclosures for the logarithms. The margin checks use high-precision decimals. Printed logarithmic ratios are approximate.

- The finite bounds in Section 4 use the same estimate for H/P in every row. The 53-point grid gives an upper bound of 0.727637 after rounding upward. The two programs use 0.728. In the logs, B_0 denotes the upper bound in Section 4.2, and z is the variable weighting the run counts. The margin columns in the paper round the computed values down.
- `minima.log` records 6,884,328 compositions across 31 pairs. The program checks 159 single-deficiency offsets, 13 of which give nontrivial cancellation. Its variable z is the inverse of the reduced-slope generator in Section 3.
- `exception.log` lists the actual ranks for the five rows of the prescribed-pattern table. The code uses a fixed seed for each length. The 32 cells in the table serve as a finite diagnostic.
- `five_adic_witnesses.csv` lists all coprime nearest-total pairs in the full powers-of-two family with 32 ≤ L < 65,536 and 25 dividing G. The fields are L, S, k, the exact valuation of G at 5 and the residue of x modulo 5. Each witness is checked against the original cycle numerator modulo one higher power of 5. The density in Theorem 11 counts distinct dyadic interval indices, so several witnesses may contribute only one index.
- The finite tests check the stated identities and examples. The uniform estimates and limit theorems use separate proofs. In particular the powers-of-two sweep lies below the parameter range used in the proof of Theorem 10.
