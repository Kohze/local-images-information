# What do local image lattices reveal beyond the determinant?

Robin Gounder and Samuel Schmidt · 15 December 2026 · Research preprint

[Read the paper](Gounder-Schmidt-Local-Images.pdf) · [LaTeX source](information.tex) · [Version 1.0.0](https://github.com/Kohze/local-images-information/releases/tag/v1.0.0)

We compare a random integer matrix with independent Haar matrices over the p-adic integers. At each prime the order of the determinant gives the index of the column image. The embedding of this image contains more information. How much does that help in distinguishing the two laws?

For fixed size $n$ and sampling scale $Y$, write $W=Y^n$. Theorem 5 proves a sharp upper bound of order $1/\log W$ on the extra testing distance from observing the embeddings at any predetermined set of primes, when the reduced record consists of exactly their determinant valuations. In the Gaussian case, the cost of filling in the missing images while preserving the record exceeds the ordinary Le Cam deficiency by an unbounded factor for a concrete list.

Section 12 computes the Gaussian leading constant for testing and conditional mutual information on the list of all primes up to the square of $W$. It also gives a variational formula for ordinary deficiency.

Theorems 1–4 explore the effect of an extra bit and of adaptive queries. Those protocols can ask questions that combine determinant data from many primes. Their lower bounds use this freedom. The paper does not settle the same adaptive question if every valuation inspected must be disclosed.

## Reproduction

Run these commands from the directory containing the paper.

```text
python -B verify_files.py
python -B verify.py
```

The first verifies [SHA256SUMS](SHA256SUMS) in the distributed package. The second uses Python 3.10 or later with the standard library and assertions enabled. [Recorded output](checks.txt) covers Hermite lattices, projection fibers, an adaptive decision tree, and the final example with 152 matrices of determinant six. These exact finite checks do not prove the asymptotic statements. The mathematical proofs are in the paper. No Lean formalization is included.

To rebuild, run XeLaTeX twice on `information.tex` with Times New Roman, newtxmath, fontspec and the standard packages in the preamble. Rebuilt PDFs may differ in metadata and font embedding.

OpenAI models assisted with research, writing and checks. This preprint has not undergone independent peer review.
