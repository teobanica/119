# Equivalence and isolation of McNulty-Weigert matrices

The three programs are independent. None reads external data or needs a network connection. The paper proves the general results without relying on the computations. These tests are useful for comparing conventions and for reproducing the examples.

From the extracted folder, use Python 3.10 or later with assertions enabled. Only tangent.py requires NumPy. The last check uses a C++17 compiler.

```sh
python3 classes.py > classes.out
diff -u classes.txt classes.out
python3 tangent.py > tangent.out
diff -u tangent.txt tangent.out
g++ -std=c++17 -O3 directions.cpp -o directions
./directions > directions.out
diff -u directions.txt directions.out
```

* classes.py computes the two compressed determinants over finite fields and enumerates projective orbits with the permitted position permutations for N = 2 and 3 through q = 31. It also distinguishes representatives up to ordinary Hadamard equivalence at small orders by exact dephasing at each possible target pivot and row and column refinement. The last four class counts for N = 5, 7 use the formula only. The final six checks concern increasing even and odd labels, and the same labels with the first two targets exchanged.
* tangent.py works directly with all ordered pairs of rows of the full Hadamard matrix after dephasing. It constructs unnormalized overlaps of the bases. Their row and column scale factors cancel from the rank calculation. For each of seven examples it finds a full rank minor at a split prime. A smaller rank in one reduction is inconclusive, so another prime is tried.
* directions.cpp exhausts the normalized 9 by 9 directional tests for odd primes from 5 through 79. The source labels are 0, 1, a and q denotes infinity. Target labels are taken in increasing order. The proof of coverage is in the final section of the paper. Each nonzero minor modulo a split prime gives a lower bound on rank in characteristic zero. The output counts tests, with repetitions up to symmetry. The program fails explicitly if the tested primes cannot certify a rank.

The three .txt files contain the expected output. The scripts use only integer arithmetic in all rank and counting tests. The program names match the manuscript.
