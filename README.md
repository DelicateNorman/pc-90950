# PC-90950 · A phase bound for odd Clifford stabilizers

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Exact test output](check_output.txt) · [Selected AI activity](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers.

Suppose a cyclic Weyl–Heisenberg SIC fiducial exists in dimension $d=AQ$, where $Q$ is the full power of the largest prime $q\ge5$. Set $c=3$ if $3\mid A$, and $c=1$ otherwise. We prove odd-order cyclicity and the corresponding torus order bound for $A\ge1024$ and $A/Q\le12c/5$, also for $3\mid A$ and $6\le A\le6Q-5$. The asymptotic sufficient ratio is $c\pi^2/4$ with an arbitrary fixed positive margin. Both parities are allowed. This partial result does not settle all dimensions or assert SIC existence.

The proof is analytic. The scripts check constants, explicit examples and the phase identities independently. Run in this directory with Python 3.10 or later.

```sh
python3 -B submission/verify.py
python3 -B submission/test.py
```

Only the Python standard library is needed. There is no designated platform checker. See the log for the scope of the finite checks.

OpenAI Codex (gpt-6.3-astra high) assisted research, proof development, writing, testing and independent review.
