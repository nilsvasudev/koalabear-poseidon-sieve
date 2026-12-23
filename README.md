# KoalaBear Frobenius Root-Sieve for Poseidon2 Cryptanalysis

**Zero-memory algebraic polynomial GCD root-finding over the 31-bit KoalaBear prime field ($p = 2^{31} - 2^{24} + 1$) for testing reduced-round Poseidon2 CICO challenges.**

## Overview

Modern Zero-Knowledge (ZK) proof systems rely on algebraic hash functions like **Poseidon2** over 31-bit sparse primes (**KoalaBear** and **BabyBear**) to minimize prover energy and latency. Evaluating their algebraic security requires solving Constrained-Input Constrained-Output (CICO) polynomial systems $F(x) \equiv 0 \pmod{p}$.

Instead of memory-heavy polynomial factorization, this tool intersects the symbolic round polynomial $F(x)$ directly with the Frobenius field polynomial $x^p - x \pmod{p}$ via Euclidean GCD (`gcd(F(x), x^p - x)`), isolating valid prime-field preimages in milliseconds.

## Quick Start

```bash
python3 poseidon_sieve.py
```

## Author
* **Wesley Nielsen** (`nilswes.dev@proton.me`) — Independent Cryptography & Algorithm Researcher
