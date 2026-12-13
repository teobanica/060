# The liberation problem for the orthogonal group

The program eight.py reproduces the exact calculation in Lemma 4.2. The remaining arguments in the paper require no computer calculation.

Run the following command from this directory with Python 3 and SymPy installed.

    python3 eight.py

The code was tested with Python 3.12 and SymPy 1.14.0. It uses no input files and makes no network requests. Keep assertions enabled.

The program generates all 105 pairings of the cyclically ordered points 0 through 7. It places the 74 pairings with at least one adjacent pair first. Matrices act on columns.

* At N = 3 and N = 4 it solves the cap equations, computes the Gram ranks 17 and 31, and verifies all signs and zeros of the coefficients of det(x I + J).
* For the variable t it forms the matrix M in Section 4. It checks that the eight rational symmetry blocks give a basis and that each restriction intertwines with M. The block determinants are computed over the integer polynomial ring. After substituting t = 4 + x every coefficient must be strictly positive.

The determinant degrees are 30, 1, 10, 21, 28, 28, 32, 32, in the order of the second table of Lemma 4.2. A successful run ends with “All checks passed.”
