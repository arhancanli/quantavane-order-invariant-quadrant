Programs for "A short proof that a Poisson sprinkling of the quadrant carries no order-invariant measure"
(Arhan Canli, Quantavane), version 1.0
https://github.com/arhancanli/quantavane-order-invariant-quadrant

Python 3.9 or newer; check_barrier.py needs numpy (python3 -m pip install numpy). Run them inside this folder.
The last line is RESULT ALL CHECKS PASSED, or the number of failed checks and an exit code different from zero.
./run_and_check.sh COMMAND runs a program and fails unless this line is in the output and no check failed.
Each program contains three controls: wrong statements that it has to reject.

1. python3 check_mono.py
   Exact arithmetic, 160 random posets with 7 elements, half of them two-dimensional.
   Lemma 5(a) and (b) for the first element, equation (2) for r/T = 1/3, and the monotonicity of s_n in the proof of Theorem 1.
   Controls: Lemma 5(a) without the factors |A|, |A'|; Lemma 5(b) for subsets that are not up-sets; equation (2) for nu.

2. python3 check_barrier.py
   Floating point arithmetic, sample points only; this is a test and not a proof.
   The identity for div(1/L_a, 1/L_b) in Lemma 9 for a test function; N(q) < 0 and mu <= 1/2 for the barrier with the constants of
   the proof (C_0 = 100, delta = 0.9, 0.5, 0.1, three regions D); the estimates (ii) and (iv).
   Controls: a wrong coefficient in the identity; the constant 6 instead of 7 in P; the barrier without the term psi.

The proof does not depend on the programs.
