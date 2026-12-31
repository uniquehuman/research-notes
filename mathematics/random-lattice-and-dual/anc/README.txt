Shortest vectors of a random lattice and its dual in dimension three
Reproducibility supplement for Version 3, 30 December 2026

From this directory use Python 3.10 or later, standard library only.

    python3 verify.py

The script checks the formulas in Table 8.1 and Section 10, including
the size of the jump in two integration orders. It reads the saved
integer counts and upper-tail integrals, then prints the numbers for
Tables 11.1, 11.2 and 11.3 with extra diagnostics. To regenerate all
of the counts and the numerical integration, run

    python3 verify.py --rerun

The second command requires a C11 compiler supporting signed __int128
and -ftrapv. It compiles audit.c and integrate.c in a temporary directory.
It compares the eight sets of integer results exactly. The comparison
of floating-point integration results allows a tolerance of 1e-12
plus 1e-8 times the magnitude of the reference value to accommodate
small differences in mathematical libraries. Tested with Apple clang 21 and Python 3.12.14. Leave
assertions enabled. The stand-alone build and two example runs are

    cc -std=c11 -O3 -ftrapv audit.c -o audit
    ./audit 2003
    ./audit 1000000007 20000000 12345

The first run lists the complete orbit for the prime 2003. The second
reproduces the pseudorandom sample, including the seed. The code only
targets the prime and sample ranges used here. If the iteration or box
guard fails, the program aborts. The coefficient check of Section 11 is
applied to each lattice and its dual. No floating point decision is made
in finding the lengths or comparing the thresholds.

Each primeP.txt contains a header, followed by rows with the zero-based
event index, exact count, and denominator. large.txt has the same layout.
Kmax is the largest certified coefficient bound used in the run.

0, 1   rho < 1/2 and rho < 1
2      X <= 1 and Y <= 1
3      r <= 0.9 and s <= 0.75
4      r >= 1 and s >= 1
5      r > 0.9 and s <= 0.75
6--11  r, s at most 0.5, 0.8, 1 respectively, in alternating order
12--15 1 < X < 4/3 and Y < 3/4, grouped by floor(12*(X-1))
16--19 quarters of the square in order low/low, low/high, high/low,
       high/high, with a value of 1/2 assigned to the lower half
20     X <= 1 and Y <= 1 given rho < 0.1. Only this row uses the
       conditional denominator marked "small" in the header.

For p=2003, the shell rows give counts by squared integer length D
for event 5. The script tests the perturbed cutoff 0.902 = 451/500
against these rows using integer comparisons.

After the event and optional shell rows the line "equal_pair" counts
kernels at rho=1 for which the selected minimisers have nonzero
pairing. In a tie this refers only to the representative returned by
the search. Each "tail k orth skew ties edge" row gives counts above
rho=k/1000 for unique shortest lines with zero pairing, unique shortest
lines with absolute pairing one, and cases with a tie in either lattice.
The last field counts equality and is excluded from all three groups.
The total above a threshold is orth + skew + ties.

The integration uses a different set of variables and a separate
SplitMix64 stream. The standalone commands are

    cc -std=c11 -O3 integrate.c -o integrate -lm
    ./integrate

The program averages 2^24 draws with seed 88712240419. The file
integral.txt gives the threshold times 1000 and the probabilities
for the two terms and their sum. Each is followed by its estimated
standard error in probability units. The sum uses paired draws.
Table 11.3 multiplies probability units by one million. The uniform
angle in the code runs over a half-turn because both signs of every
test vector are checked. The symbols a and b in plane_term represent
eta and v of Section 9, respectively.

The sample standard errors describe draws from one finite orbit. They
are not error bounds on the Haar probabilities. The full orbit files
have no random sampling uncertainty.

