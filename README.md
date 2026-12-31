# Denominators of Rational Collatz Cycles Near the Largest Minimum

**Michael M. Ross** · Research preprint · December 31, 2026

[Paper](https://doi.org/10.5281/zenodo.25839149) · [Run checks](#run-all-seven-checks) 

This repository contains the seven Python programs, reference outputs and witness data for the paper.

The paper considers rational Collatz cycles with $L$ odd steps and $S$ divisions by two in the range $3^L < 2^S < 4^L$. The denominator before reduction is $2^S-3^L$. How much can cancel when the smallest member of the cycle is close to the largest possible minimum for those counts?

The paper determines the second-largest minimum and proves that its reduced denominator has asymptotically as many digits as $2^S-3^L$. It also proves that the minimum of every nontrivial positive integer cycle is less than 99.2% of the largest rational minimum for the same counts.

## Run all seven checks

Use Python 3.10 or later with assertions enabled. From the repository root, run

```sh
python -m pip install -r requirements.txt
python run_checks.py
```

The runner compares each program’s output with its [reference log](results/). It stops on a failed assertion or program error. If the printed output differs, it reports the difference and continues. The reference logs stay unchanged.

The reference runs used Python 3.14.3, SymPy 1.14.0 and gmpy2 2.3.0. The determinant checks require SymPy. The powers-of-two sweep uses gmpy2 for speed and falls back to Python integers if it is unavailable.

## Run individual checks

Run the commands in the table from the [checks](checks/) directory. For a quick test, start with smaller limits.

```sh
cd checks
python check_collatz_denominators.py 10
python check_dyadic_collatz.py --all 200 --critical 1000
```

The following commands reproduce the full reference runs. The time needed to enumerate exponent words grows exponentially with their length.

| Paper sections | Command | What it checks | Reference log |
| --- | --- | --- | --- |
| 2–4, 14 | `python check_collatz_denominators.py 13` | The two largest minima, rotations, single-deficiency congruences and numerical margins | [minima.log](results/minima.log) |
| 4, 12, 14 | `python check_collatz_refinements.py five_adic_witnesses.csv` | Continued fractions, the 53-point grid, count inequalities, local roots and all 74 witnesses | [refinements.log](results/refinements.log) |
| 6, 11, 13 | `python check_collatz_determinant.py` | Rotation norms, the obstruction to simultaneous approximation and common polynomial factors | [determinant.log](results/determinant.log) |
| 6–8 | `python check_collatz_logarithmic.py --limit 12` | Comparisons with and without a crossing at the end of the rank interval | [logbound.log](results/logbound.log) |
| 8, 14 | `python check_exceptional_translations.py` | Small reduced slopes, admissible translations and the five prescribed patterns | [exception.log](results/exception.log) |
| 9 | `python check_single_placement.py` | Signed lifts, block coefficients and monomial elimination | [single.log](results/single.log) |
| 11–12, 14 | `python check_dyadic_collatz.py --all 2000 --critical 32768` | All coprime pairs in the slope range through $L=2000$ and the nearest totals through $L=32768$ | [dyadic.log](results/dyadic.log) |

## Reading the results

- **Cycle minima.** The enumeration covers 6,884,328 compositions across 31 pairs $(L,S)$. Of the 159 single-deficiency offsets, 13 give nontrivial cancellation.
- **Numerical bounds.** The 53-point grid in Section 4 gives an upper bound of 0.727637 for $H/P$ after rounding upward. Both programs use 0.728. The paper rounds the margins down. In the logs, `B_0` denotes the upper bound in Section 4.2 and `z` weights the run counts. In the single-deficiency congruence code, `z` denotes the inverse of the generator in Section 3.
- **Prescribed patterns.** The translation log lists the ranks for each of the five rows in Section 14.2. The program uses a fixed seed for each length. The 32 cells in the table serve as a finite diagnostic.
- **Cancellation at 5.** [five_adic_witnesses.csv](checks/five_adic_witnesses.csv) lists all 74 coprime pairs in the full powers-of-two family with $32 \le L < 65536$, $S=\lceil L\log_2 3\rceil$ and a canceled factor $G$ divisible by 25. Each row records $L$, $S$, $k$, the exact exponent of 5 in $G$ and the residue of $x$ modulo 5. The program checks each witness against the original cycle numerator modulo one higher power of 5. Theorem 11 counts each qualifying dyadic interval once, even if it contains several witnesses.

The numerator and greatest common divisor checks use integers or exact rational arithmetic. The continued-fraction checks use integer bounds for logarithms. The margin checks use high-precision decimals. Printed logarithmic ratios are approximate.

The programs verify finite counts, identities and examples. The uniform estimates and limit theorems have separate proofs in the paper. In particular, the powers-of-two sweep lies below the parameter range used in the proof of Theorem 10.

## Guide to the paper

- **Sections 2–5.** Section 2 sets up the notation. Sections 3, 4 and 5 can then be read independently for arbitrary $D=\gcd(L,S)$. Section 4 assumes least period $L$ and proves the two integer-cycle bounds in Theorem 2.
- **Sections 6–12.** These sections assume $D=1$. The comparison in Section 6 leads to the uniform bound in Section 7, the translation arguments in Sections 8 and 9 and the countable-limit theorem in Section 10. Section 11 gives a rate for ranks that are powers of two. Section 12 studies how often large powers of 5 cancel.
- **Sections 13–14.** Section 13 covers repeated slopes, first for fixed $D$ and then for a growing number of copies. Section 14 gives the computations and explains why even one exceptional placement remains an open problem.

Conjecture 1 asks whether, for coprime $L,S$ and a sublinear number of deficient prefixes, the reduced denominator always has asymptotically as many digits as $2^S-3^L$.
