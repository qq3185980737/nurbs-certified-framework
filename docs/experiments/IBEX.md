# Rebuilding the Ibex comparison (Table 10)

The comparison in Table 10 of the manuscript and in `ibex_compare.txt` was produced with
**Ibex 2.9.1.0** (`github.com/ibex-team/ibex-lib`, master branch) on GCC 11.4 under WSL Ubuntu 22.04.
Ibex is **not** vendored in this repository; the recipe below is what the reported run used.

## 1. Build Ibex without an LP solver

```sh
git clone https://github.com/ibex-team/ibex-lib.git
cd ibex-lib
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_LP=OFF
cmake --build build -j
cmake --install build --prefix /tmp/ibex_install
```

No LP solver is configured on purpose: this build is used only for the contractor chain
(HC4 + interval Newton), not for Ibex's linear relaxation.

**Do not use `ibex::DefaultSolver` with this build.** `DefaultSolver` calls the linear-relaxation
step, and without an LP backend it aborts at run time. The harness therefore builds its own
`ibex::Solver` from `CtcHC4(sys, 0.01)` composed with `CtcNewton`, a `RoundRobin` bisector and a
`CellStack` — see `cpp/tests/ibex_compare.cpp`.

## 2. Build and run the harness

```sh
g++ -O2 -std=c++17 cpp/tests/ibex_compare.cpp \
    -I/tmp/ibex_install/include -L/tmp/ibex_install/lib \
    -libex -lgaol -lultim -lpthread -o /tmp/ibex_compare
/tmp/ibex_compare
```

The program runs the same Bézier pairs as `bench_mult5.cpp`, written in power basis over `[0,1]²`.
For each pair it reports `status`, the number of certified (`validated`) boxes, the number of boxes
left `unknown` (multiplicity not decided), the pending count, cells and wall-clock time.

Expected output (transversal and order-two pairs finish in about 0.01 s; the order-five interior
fixture spends 0.55 s and returns a box cloud):

| Pair | This framework | Ibex 2.9.1 |
|---|---|---|
| Transversal | one root, Krawczyk certificate | 1 validated, 0 unknown |
| Order-two tangency | order-two certificate (deflation; det J changes sign) | 0 validated, 1 unknown, width 6.9e-7 |
| Order five, parameter corner | contact order at least three, no certificate; 369,660 boxes undecided | 1 unknown, width 5e-324 |
| Order five, interior | contact at radius 1e-3, order at least three, no certificate; 240,186 boxes undecided | 14,076 unknown at width 1e-6, 893 at width 1e-4 |

No timing comparison is implied: the two programs count different objects, and Ibex reports
uncertified boxes rather than multiplicities. The raw log is `ibex_compare.txt`.
