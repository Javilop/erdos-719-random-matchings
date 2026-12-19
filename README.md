# A matching distribution with local codegree bounds

Javi Lopez · 19 December 2026

[Article](paper.pdf) · [LaTeX source](paper.tex) · [Verification](checks/README.md) · [Exact record](checks/counts.txt) · [Workflow](.github/workflows/verify.yml)

Start with a fractional matching in any finite hypergraph of bounded rank. We construct a distribution on ordinary matchings. Theorem 1 bounds the probability of selecting each edge using local weighted codegrees. Theorem 2 bounds the expected profit using a sum of squares. Both statements hold for the same law, without a lower bound on the degrees.

The process keeps the probability of removing a live vertex constant, even on irregular inputs. The proof analyses it under two changes of probability measure. Following one edge gives the first estimate. Following one vertex turns all incident weights into martingales and gives the second.

## Application to Erdős–Sauer

For a family of distinct four-sets, let $N$ be the number of triples appearing in them. A fractional packing assigns nonnegative weights $y$ to the four-sets with total weight at most one through each triple. Write $Y=\sum y$, $\eta=\max y$, and $\rho=\sum y^2/Y$ for $Y>0$.

Corollary 3 proves that three times the maximum number of four-sets with no shared triple suffices to cover the family by triples under either of the following hypotheses.

- Some fractional packing has $Y=N/4$ and either $\eta\le 1/221$ or $\rho\le 1/370$.
- Some maximum fractional packing has either $\eta\le 1/502000$ or $\rho\le 1/760000$.

Applied to all tetrahedra of a three-uniform hypergraph these conditions imply the partition bound of [Erdős Problem 719](https://www.erdosproblems.com/719). This is a partial result. The paper also includes criteria for families of triples, a connected example separating the two kinds of hypotheses, and a fractional edge-colouring bound.

## Verification

Run the following from the repository root with Python 3.11 or later. No third-party packages are required.

```sh
python3 -B checks/verify.py
```

The general proofs are written mathematics. The numerical comparisons in Section 13 use integer arithmetic. The additional exact tests of short histories illustrate the proof. They do not prove statements about arbitrary input sizes. The [hash list](SHA256SUMS) covers all other tracked files.

## Attribution and licences

Javi Lopez directed the research with extensive assistance from OpenAI Codex (GPT-6) in discovery, mathematics, programming, verification, writing and revision. See the [source notes](THIRD-PARTY-NOTICES.md) and Section 14 for related results.

[Code under MIT](LICENSE) · [Article, documentation and data under CC BY 4.0](LICENSE-DATA)
