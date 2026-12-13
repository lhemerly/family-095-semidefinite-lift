# A smaller exact semidefinite lift for OpenAI Math Family 095

[Read the proof](PROOF.md) · [Original preprint](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/An-Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone-October-5-2026/Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone.pdf) · [Reduced pencil](reduced.json)

This research note gives a **36 × 36 real symmetric pencil with 24 auxiliary variables** for the entire 23-dimensional cone in OpenAI's *An Exact Semidefinite Lift of a Nonspectrahedral Hyperbolicity Cone* (October 5, 2026). The proof includes points where the input matrix $X$ is singular.

| Construction | Matrix order | Auxiliary variables | Total coordinates |
|---|---:|---:|---:|
| OpenAI, Theorem 1.1 | 100 | 307 | 330 |
| Restricted test space in this note | 36 | 24 | 47 |

The matching witness in OpenAI's proof has two complex columns with opposite one-sided Fourier supports. Keeping only the test vectors needed by that witness reduces the number of directions while preserving both implications of the theorem. The comparison is with the paper's explicit construction. No claim of minimality, priority or measured speedup is made.

## Reproduce the calculation

From this directory run the following command with Python 3.11 or later. No external packages or network access are required.

```sh
python3 -B validate.py
```

The validator checks file integrity, regenerates all three JSON files in a temporary directory and compares their bytes. It also checks exact polynomial identities, the projection of all 330 coefficients, singular examples and rejection of three altered inputs. The final line should read `PASS byte-for-byte reproduction and independent checks`.

## Where to look

- [PROOF.md](PROOF.md) gives the argument, including the degenerate matching case, the singular boundary and an alternative derivation of the matching identity.
- [algebra95.py](algebra95.py) expands identities over Gaussian integers with two formal Laurent variables. [pencil.py](pencil.py) builds both pencils and the change of test space.
- [check95.py](check95.py) checks the construction using a separate rational interpolation calculation. [boundary.py](boundary.py) supplies regression examples.
- [original.json](original.json), [projection.json](projection.json) and [reduced.json](reduced.json) are exact integer data. Section 6 of the proof explains the scaling and indexing.
- [SOURCE_BLOBS](SOURCE_BLOBS) pins the manuscript text against [openai/math at 0a7d702ba7](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/An-Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone-October-5-2026).

## Provenance and scope

OpenAI supplied the cone, angular factorization, matching rotation and original lift. This project adapts that proof to a restricted test space and supplies explicit matrices. The work was prepared with OpenAI Codex assistance. Transcendence v30 was used for exact algebra and span extraction. For reproducibility this repository uses separate standard-library arithmetic in [exact.py](exact.py) and has no dependency on the private optimizer.

This is a computer-assisted mathematical argument submitted for scrutiny. The spectral, continuity and order arguments are written mathematics. The repository does not claim Lean verification. The [Family 095 Lean scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/095.md) concerns the companion result on nonspectrahedrality in the original coordinates.
