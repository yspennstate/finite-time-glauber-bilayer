# Sharpness in the initial density for finite-time Glauber percolation on a bilayer

After one unit of Glauber dynamics on two coupled square lattices, how sharply does the chance of an infinite plus cluster change with the initial density?

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Table of notation](main.pdf#page=17) · [Zenodo record](https://doi.org/10.5281/zenodo.25399135)

## Abstract

Consider rate-one Glauber dynamics on two copies of the square lattice joined by vertical edges. The initial spins are independent with plus density p. At a ring the probability of plus is 1/(1+exp(-s/2)), where s is the sum of the five neighboring spins. At time one the critical initial density for plus percolation lies between 0.075 and 0.994. Below it the probability of reaching distance n from the origin decays exponentially in n. Above it the probability of an infinite connection grows at least linearly in the excess density. The two qualitative bounds follow from a decision tree argument for increasing updates on graphs with finitely many vertex orbits. A ring may request spins arbitrarily far away, provided the expected numbers of requests made and received are uniformly bounded. For the bilayer we prove the numerical bounds by finite integer calculations. One compares the law of nine occupied columns with independent percolation. The other joins components across the faces of adjacent tiles.

## Reading the paper

Section 1 introduces the two-layer process and states the bounds. Sections 2–4 prove the general graph theorem. The proof averages over spheres centered at the root. A request may travel far, so the relevant distance is measured from the site that started the evaluation.

Sections 5–7 give the finite comparisons. The lower bound on the threshold uses an upper law on the nine occupied columns of a 3 by 3 tile. The upper bound uses a lower law in a 4 by 3 tile. A face with exactly half its sites occupied can use the sites in the middle to decide a tie. The same rule on opposite faces makes the joining edge possible.

The [slab question of Alves, Amir, Baldasso and Teixeira](https://arxiv.org/pdf/2105.13314v2#page=39) also motivates questions about crossings. Section 8 gives five open problems, including critical crossings and the behavior at the threshold.

## Reproducing the calculations

Use a 64-bit Unix system with Python 3.10 or later and an optimizing C++17 compiler supporting the GCC or Clang bit-count intrinsics. The programs use the standard libraries. Run the commands from this directory with assertions enabled and no network access. The checks read no external data. The three commands at the end compare your output with the recorded runs.

```sh
set -eu
export LC_ALL=C
for program in columns middle middle_bfs simple simple_bfs simulate
do
    c++ -O3 -std=c++17 "$program.cpp" -o "$program"
done
python3 -I verify.py > local-tiles.txt
python3 -I square.py > local-square.txt
./simulate > local-simulation.txt
diff -u verified.txt local-tiles.txt
diff -u square.txt local-square.txt
diff -u simulation.txt local-simulation.txt
```

### Integer checks

[verify.py](verify.py) checks the rounding of every transition probability with rational bounds on the exponential function. It calls the five deterministic C++ programs, compares two complete arrays for each face rule and evaluates the final inequalities with exact fractions. The programs enumerate 262,144 states on the small tile and 16,777,216 on the large tile. The two large-tile implementations use different bit orders and component searches.

| Quantity | Recorded check |
|---|---|
| Discarded probability before reassignment in the nine-column calculation | Less than 0.000000217 |
| Balance equations for transport to density 0.555 | All 512 verified |
| Qualifying configurations for the middle rule | 904,310 |
| Qualifying configurations for the simple rule | 923,045 |
| Lower bound at density 0.994, middle rule | 0.647025424796 rounded down |
| Lower bound at density 0.994, simple rule | 0.644262860023 rounded down |

[verified.txt](verified.txt) includes the output hashes, grouped column probabilities and values at all six initial densities. The integer data for a specified density can be recomputed from the programs. The digits shown for lower bounds are truncated toward zero.

[square.py](square.py) independently repeats the two finite comparisons in [Niedbala Giraudin, Section 3](https://hexagonmath.org/2611.00065v1) that give the site threshold upper bound of 0.6463. The first two lines of [square.txt](square.txt) are control calculations on a smaller tile. One leaves a positive deficit and the other sends the full mass. The two comparisons used in the paper both have zero deficit.

### Independent simulation

[simulate.cpp](simulate.cpp) samples waiting times and updates directly. It uses one million trials per setting, with SplitMix64 seed 20261218 for the column experiment and 20270000 plus the initial density in thousandths for each large-tile experiment. The two face rules are evaluated on the same simulated configuration.

At density 0.994 the middle rule succeeds in 646,620 trials and the simple rule in 643,817. The difference equals the 6,685 middle-only successes minus the 3,882 simple-only successes. [simulation.txt](simulation.txt) gives the raw counts. [columns.csv](columns.csv) and [faces.csv](faces.csv) pair the counts in Figures 11 and 12 with the integer results from [verified.txt](verified.txt). Divide columns ending in `floor_1e12` by 10¹². The nine-column law in Figure 11 is an upper comparison in the order on sets. Individual bars need not exceed the observed frequencies. Floating-point library differences can affect a simulated trajectory. All proof computations above use integer or rational arithmetic.

## Typesetting

The release PDF was built from [main.tex](main.tex) with Tectonic 0.17.0 using `tectonic --only-cached --untrusted main.tex` and an available local bundle. The figures are drawn in TikZ inside that file. The notation table links each entry to its section and its definition. The [destination map](main.notation.json) belongs to the supplied PDF.

## Further reading

[Math Brain research atlas](https://yspennstate.github.io/math-brain/) · [Personal website](https://yspennstate.github.io/)
