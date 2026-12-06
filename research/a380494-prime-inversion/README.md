# A prime inversion in OEIS A380494

**64,153 occurs before 64,151.** This is a computer-assisted counterexample submitted for review against [the prime-order hypothesis H2](https://lefttosolve.com/p/oeis-a380494.R1.H2). The permutation question is separate.

[Read the 12-page proof](A380494-prime-inversion.pdf) · [Download the complete package](A380494-counterexample.zip) · [Reproduce both checks](RUN.txt)

The proof uses the number consisting of 7,128 nines. Its digit sum is 64,152. The argument bounds every progression that could reach a term of digit sum 64,150 earlier, including the advantage of skipping multiples that another progression has already used. A separate argument establishes that 64,151 eventually occurs.

The [primary verifier](a380494-64151.py) and [C++ library](a380494-64151.cpp) use an integer recurrence. The [second implementation](a380494-64151-audit.cpp) uses digit convolutions, a different grid and a different update order. They share the mathematical proof. Both identify 32,059 as the closest competitor. See the [primary log](primary.log) and [audit log](audit.log).

The paper and computations are offered for independent review. There is no claim of a Lean verification, exact sequence indices or the earliest inversion.

Prepared for **Kiyan1929** with OpenAI Codex. The [original conjecture](https://oeis.org/A380494) and [Lean reduction](https://github.com/lefttosolve2/open-math-agents/blob/35ffa820a8754b612930832c1ec4e080186f2e85/reductions/oeis-a380494.R1.lean#L11-L13) give the problem and its formal scope.
