"""Run the finite checks for Denominators of Rational Collatz Cycles Near the Largest Minimum."""
from pathlib import Path
import subprocess
import sys

RUNS = [
    ('refinements','check_collatz_refinements.py','five_adic_witnesses.csv'),
    ('logbound','check_collatz_logarithmic.py','--limit','12'),
    ('exception','check_exceptional_translations.py'),
    ('single','check_single_placement.py'),
    ('determinant','check_collatz_determinant.py'),
    ('minima','check_collatz_denominators.py','13'),
    ('dyadic','check_dyadic_collatz.py','--all','2000','--critical','32768'),
]

def main():
    if not __debug__ or sys.flags.optimize:
        raise SystemExit("Run without -O and without PYTHONOPTIMIZE.")
    base = Path(__file__).resolve().parent
    for log, script, *args in RUNS:
        print('Running', script, *args, flush=True)
        run = subprocess.run([sys.executable,'-B',script,*args],
                             cwd=base/'checks',check=True,stdout=subprocess.PIPE,
                             text=True)
        print(run.stdout, end='',flush=True)
        expected = (base/'results'/(log+'.log')).read_text(encoding='utf-8-sig')
        if run.stdout.rstrip() != expected.rstrip():
            print('Output differs from',log+'.log. Compare the integer counts and witnesses.')
        else:
            print('Matches',log+'.log.')
    print('All seven programs finished.')

if __name__ == '__main__':
    main()

